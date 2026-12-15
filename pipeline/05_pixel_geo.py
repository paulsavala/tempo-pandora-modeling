"""Geographic covariates for every TEMPO-Pandora match, at the scale of the actual TEMPO pixel.

Run from the project folder (needs internet; ~20-40 min the first time, cached after):

    pip install rasterio pyarrow requests
    python pipeline/05_pixel_geo.py
    python pipeline/05_pixel_geo.py --no-roads      # skip the (slow, public) road lookups; uses roads already cached

Writes to data/geo/ (downloads and per-site intermediates are cached in raw/geo_cache/):

  pixel_geo.parquet   (and .csv) one row per matched TEMPO pixel (site, granule, mirror_step, xtrack), i.e. per
                      scan. The site pixel's centre moves a little from scan to scan, so these vary within
                      a site. Join onto pairs_all / model_* by site + granule + mirror_step + xtrack.
  site_geo.csv        one row per site: the same quantities in fixed circles around the site
                      (1 km = Pandora's surroundings, 3 km ~ a TEMPO pixel, 25 km ~ the resolution of
                      the model profile TEMPO's retrieval assumes), plus distances and emissions.

Data (all free, no account needed):
  ESA WorldCover 2021 v200, 10 m land cover          built-up (class 50) and permanent water (80) fractions
  Copernicus DEM GLO-30, 30 m                        elevation; terrain roughness (SD of elevation)
  OpenStreetMap via the Overpass API                 motorway / trunk / primary road length
  EPA 2020 NEI facility summary (US only)            NOx point-source emissions (tons/yr) near the site

Pixel footprints: TEMPO pixels are parallelograms. The two edge vectors are estimated per site from the
spacing between neighbouring pixels in tempo_pixels (one xtrack step ~2 km N-S, one mirror step ~5 km E-W,
slightly tilted away from the centre of TEMPO's field of regard). Each footprint is sampled on a 30 x 60
grid of points (~80 m apart).

Emissions: the NEI covers US facilities only, so nox_* undercounts for sites in or near Canada and Mexico
(e.g. Toronto, Egbert, Windsor, Mexico City).
"""
from __future__ import annotations

import json
import math
import os
import sys
import time
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
import requests

os.environ.setdefault("GDAL_DISABLE_READDIR_ON_OPEN", "EMPTY_DIR")   # fast remote COG reads
os.environ.setdefault("CPL_VSIL_CURL_ALLOWED_EXTENSIONS", ".tif")
os.environ.setdefault("GDAL_HTTP_MAX_RETRY", "5")
os.environ.setdefault("GDAL_HTTP_RETRY_DELAY", "2")
import rasterio                                   # noqa: E402
from rasterio.errors import RasterioIOError       # noqa: E402
from rasterio.merge import merge                  # noqa: E402

ROOT = Path("raw")                                  # run from the repository root
PIXELS = ROOT / "interim" / "tempo_pixels.parquet"
OUT = Path("data/geo")
CACHE = ROOT / "geo_cache"

WORLDCOVER = os.environ.get(
    "WORLDCOVER_URL", "https://esa-worldcover.s3.eu-central-1.amazonaws.com/v200/2021/map/"
                      "ESA_WorldCover_10m_2021_v200_{tile}_Map.tif")
COPDEM = os.environ.get(
    "COPDEM_URL", "https://copernicus-dem-30m.s3.amazonaws.com/{name}/{name}.tif")
OVERPASS = ["https://overpass-api.de/api/interpreter",               # public servers, tried in turn
            "https://overpass.private.coffee/api/interpreter",
            "https://maps.mail.ru/osm/tools/overpass/api/interpreter",
            "https://overpass.kumi.systems/api/interpreter"]
ROAD_KM = 6.0                       # pixels containing the site reach at most ~5.5 km from it
NEI_URL = "https://gaftp.epa.gov/air/nei/nei_facility_summaries/2020_nei_facility_summary.zip"

BUILT, WATER = 50, 80
NEAR_KM, FAR_KM = 8.0, 26.0         # full-resolution window (pixels, 1 & 3 km); coarse window (25 km)
NA, NB = 30, 60                     # sample points along the xtrack (~2 km) and mirror (~5 km) edges (~80 m apart)
KY = 110.574                        # km per degree latitude


def kx(lat):
    return 111.320 * math.cos(math.radians(lat))


def bounds(lat, lon, km):
    dlat, dlon = km / KY, km / kx(lat)
    return lon - dlon, lat - dlat, lon + dlon, lat + dlat


# ---------- rasters ----------
def wc_tiles(b):
    W, S, E, N = b
    return [f"{'N' if la >= 0 else 'S'}{abs(la):02d}{'E' if lo >= 0 else 'W'}{abs(lo):03d}"
            for la in range(int(math.floor(S / 3) * 3), int(math.floor(N / 3) * 3) + 1, 3)
            for lo in range(int(math.floor(W / 3) * 3), int(math.floor(E / 3) * 3) + 1, 3)]


def dem_tiles(b):
    W, S, E, N = b
    out = []
    for la in range(math.floor(S), math.floor(N) + 1):
        for lo in range(math.floor(W), math.floor(E) + 1):
            out.append(f"Copernicus_DSM_COG_10_{'N' if la >= 0 else 'S'}{abs(la):02d}_00_"
                       f"{'E' if lo >= 0 else 'W'}{abs(lo):03d}_00_DEM")
    return out


def read_mosaic(urls, b, fill, res=None):
    """Mosaic the tiles covering bounds b -> (array, transform). Missing tiles (open ocean) -> fill."""
    srcs = []
    for u in urls:
        try:
            srcs.append(rasterio.open(u))
        except RasterioIOError:
            pass
    if not srcs:
        return None, None
    try:
        arr, tr = merge(srcs, bounds=b, res=res, nodata=fill)
    finally:
        for s in srcs:
            s.close()
    return arr[0], tr


def sampler(arr, tr):
    """Return f(lat, lon) -> raster values (nearest cell; outside the window -> NaN)."""
    inv = ~tr
    H, W = arr.shape

    def f(lat, lon):
        c, r = inv * (np.asarray(lon), np.asarray(lat))
        r, c = np.floor(r).astype(int), np.floor(c).astype(int)
        ok = (r >= 0) & (r < H) & (c >= 0) & (c < W)
        out = np.full(r.shape, np.nan)
        out[ok] = arr[r[ok], c[ok]]
        return out
    return f


def disk_stats(arr, tr, lat0, lon0, radii):
    """Per radius: (fraction built, fraction water) or (mean, sd) -- returns cell values inside each disk."""
    H, W = arr.shape
    lons = tr.c + tr.a * (np.arange(W) + 0.5)
    lats = tr.f + tr.e * (np.arange(H) + 0.5)
    dx2 = ((lons - lon0) * kx(lat0)) ** 2
    dy2 = ((lats - lat0) * KY) ** 2
    d2 = dy2[:, None] + dx2[None, :]
    return {r: arr[d2 <= r * r] for r in radii}


# ---------- pixel footprints ----------
def footprint_vectors(px, lat0):
    """Median edge vectors (km): u = one xtrack step, v = one mirror step."""
    k = kx(lat0)

    def step(order, by, idx):
        a = px.sort_values(order)
        g = a.groupby(by)
        ok = g[idx].diff() == 1
        return np.array([(g["lon"].diff() * k)[ok].median(), (g["lat"].diff() * KY)[ok].median()])

    u = step(["granule", "mirror_step", "xtrack"], ["granule", "mirror_step"], "xtrack")
    v = step(["granule", "xtrack", "mirror_step"], ["granule", "xtrack"], "mirror_step")
    if np.isnan(u).any() or np.isnan(v).any():       # fall back to TEMPO's nominal 2 x 4.75 km
        u, v = np.array([0.0, 2.0]), np.array([4.75, 0.0])
    return u, v


def footprint_points(px, lat0, u, v):
    """(n_pixels, NA*NB) arrays of lat, lon sample points inside each parallelogram footprint."""
    a = (np.arange(NA) + 0.5) / NA - 0.5
    b = (np.arange(NB) + 0.5) / NB - 0.5
    A, B = [m.ravel() for m in np.meshgrid(a, b, indexing="ij")]
    ox = A * u[0] + B * v[0]                         # km offsets from the centre
    oy = A * u[1] + B * v[1]
    lat = px["lat"].to_numpy()[:, None] + oy[None, :] / KY
    lon = px["lon"].to_numpy()[:, None] + ox[None, :] / kx(lat0)
    return lat, lon


# ---------- roads ----------
HEADERS = {"User-Agent": "tempo-pandora-gam research script (python-requests)"}


def overpass_roads(lat, lon, radius_m):
    """Motorway/trunk/primary road geometry within radius_m. Raises with the server's reply on failure."""
    q = (f'[out:json][timeout:180];way["highway"~"^(motorway|trunk|primary)(_link)?$"]'
         f"(around:{radius_m},{lat},{lon});out geom;")
    errors = []
    for attempt in range(8):                         # two passes over the servers
        url = OVERPASS[attempt % len(OVERPASS)]
        try:
            r = requests.post(url, data={"data": q}, headers=HEADERS, timeout=240)
            if r.status_code == 200:
                return r.json()["elements"]
            first = r.text.strip().splitlines()[0][:80] if r.text.strip() else ""
            errors.append(f"{url.split('/')[2]}: HTTP {r.status_code} {first!r}")
        except (requests.RequestException, ValueError) as e:
            errors.append(f"{url.split('/')[2]}: {e!r}"[:200])
        if attempt % len(OVERPASS) == len(OVERPASS) - 1:
            time.sleep(30)                           # all servers busy: wait before the second pass
    raise RuntimeError("Overpass failed: " + " | ".join(errors))


def road_cache(site, lat0, lon0, fetch=True):
    """Cached road segments for a site; fetched from Overpass if missing and fetch=True."""
    f = CACHE / f"{site}_roads.parquet"
    if f.exists():
        return pd.read_parquet(f)
    if not fetch:
        raise LookupError("roads not fetched yet (--no-roads)")
    mx, my, ln = road_segments(overpass_roads(lat0, lon0, int(ROAD_KM * 1000)), lat0, lon0)
    seg = pd.DataFrame({"mx": mx, "my": my, "ln": ln})
    seg.to_parquet(f)
    return seg


def road_segments(elements, lat0, lon0):
    """Segment midpoints (km, relative to site) and lengths (km)."""
    k = kx(lat0)
    mx, my, ln = [], [], []
    for el in elements:
        g = el.get("geometry") or []
        if len(g) < 2:
            continue
        x = (np.array([p["lon"] for p in g]) - lon0) * k
        y = (np.array([p["lat"] for p in g]) - lat0) * KY
        mx.append((x[1:] + x[:-1]) / 2)
        my.append((y[1:] + y[:-1]) / 2)
        ln.append(np.hypot(np.diff(x), np.diff(y)))
    if not ln:
        return np.zeros(0), np.zeros(0), np.zeros(0)
    return np.concatenate(mx), np.concatenate(my), np.concatenate(ln)


def roads_in_footprints(px, lat0, lon0, u, v, mx, my, ln):
    """Road length (km) inside each pixel footprint."""
    if len(ln) == 0:
        return np.zeros(len(px))
    k = kx(lat0)
    cx = ((px["lon"].to_numpy() - lon0) * k)[:, None]
    cy = ((px["lat"].to_numpy() - lat0) * KY)[:, None]
    Minv = np.linalg.inv(np.column_stack([u, v]))
    out = np.empty(len(px))
    for i in range(0, len(px), 500):                 # chunks keep memory small
        dx, dy = mx[None, :] - cx[i:i + 500], my[None, :] - cy[i:i + 500]
        a = Minv[0, 0] * dx + Minv[0, 1] * dy
        b = Minv[1, 0] * dx + Minv[1, 1] * dy
        out[i:i + 500] = ((np.abs(a) <= 0.5) & (np.abs(b) <= 0.5)) @ ln
    return out


# ---------- NEI point sources ----------
def load_nei():
    f = CACHE / "nei_nox_facilities.csv"
    if f.exists():
        return pd.read_csv(f)
    zf = CACHE / "2020_nei_facility_summary.zip"
    if not zf.exists():
        print("Downloading EPA 2020 NEI facility summary (25 MB) ...")
        r = requests.get(NEI_URL, timeout=600, headers=HEADERS)
        r.raise_for_status()
        zf.write_bytes(r.content)
    z = zipfile.ZipFile(zf)
    name = max((n for n in z.namelist() if n.lower().endswith(".csv")), key=lambda n: z.getinfo(n).file_size)
    d = pd.read_csv(z.open(name), low_memory=False)
    cols = {c.lower().strip(): c for c in d.columns}

    def find(*keys, exclude=()):
        for lc, c in cols.items():
            if all(k in lc for k in keys) and not any(e in lc for e in exclude):
                return c
        return None

    lat_c, lon_c = find("latitude"), find("longitude")
    pol_c = find("pollutant", "code") or find("pollutant")
    val_c = find("total", "emissions") or find("emissions", exclude=("uom", "unit", "type", "id"))
    uom_c = find("uom") or find("unit")
    nox_wide = find("nox") or find("nitrogen oxides")            # wide layout: one column per pollutant
    if pol_c and val_c:
        code = d[pol_c].astype(str).str.upper().str.replace(r"[^A-Z0-9]", "", regex=True)
        d = d[code.isin(["NOX", "NITROGENOXIDES", "NITROGENOXIDESNOX"])]
        tons = pd.to_numeric(d[val_c], errors="coerce")
        if uom_c:
            tons = tons.where(~d[uom_c].astype(str).str.upper().str.startswith("LB"), tons / 2000)
    elif nox_wide:
        tons = pd.to_numeric(d[nox_wide], errors="coerce")
    else:
        tons = pd.Series(np.nan, index=d.index)
    out = pd.DataFrame({"lat": pd.to_numeric(d[lat_c], errors="coerce") if lat_c else np.nan,
                        "lon": pd.to_numeric(d[lon_c], errors="coerce") if lon_c else np.nan,
                        "nox_tpy": tons}).dropna()
    out = out[out.nox_tpy > 0]
    if out.empty:
        sample = d[pol_c].astype(str).value_counts().head(15).to_dict() if pol_c else {}
        raise ValueError(f"no NOx rows found in {name}. Columns: {list(cols)}. "
                         f"Detected lat={lat_c} lon={lon_c} pollutant={pol_c} value={val_c} uom={uom_c}. "
                         f"Most common pollutant values: {sample}")
    out.to_csv(f, index=False)
    print(f"  {len(out):,} facilities with NOx emissions")
    return out


def nei_stats(nei, lat0, lon0):
    d = np.hypot((nei.lon.to_numpy() - lon0) * kx(lat0), (nei.lat.to_numpy() - lat0) * KY)
    t = nei.nox_tpy.to_numpy()
    big = d[t >= 100]
    return {"nox_10km_tpy": t[d <= 10].sum(), "nox_25km_tpy": t[d <= 25].sum(),
            "dist_nox100_km": big.min() if big.size and big.min() <= 50 else np.nan}


# ---------- roads for one site (separate cache, so an Overpass outage doesn't block the rest) ----------
def add_roads(site, px, lat0, lon0, row, out, fetch=True):
    seg = road_cache(site, lat0, lon0, fetch)
    mx, my, ln = seg["mx"].to_numpy(), seg["my"].to_numpy(), seg["ln"].to_numpy()
    d = np.hypot(mx, my)
    row["roads_1km_km"], row["roads_3km_km"] = ln[d <= 1].sum(), ln[d <= 3].sum()
    row["road_ratio"] = (row["roads_1km_km"] / (math.pi * 1) + 0.01) / (row["roads_3km_km"] / (math.pi * 9) + 0.01)
    u, v = footprint_vectors(px, lat0)
    pix = px[px.contains_site].drop_duplicates(["granule", "mirror_step", "xtrack"])
    pix = out[["granule", "mirror_step", "xtrack"]].merge(pix, how="left")
    out["road_density_pix"] = roads_in_footprints(pix, lat0, lon0, u, v, mx, my, ln) / abs(u[0] * v[1] - u[1] * v[0])


# ---------- one site ----------
def process_site(site, px, lat0, lon0):
    """Land cover and terrain for one site (cached). Roads and emissions are added in add_roads/main."""
    fsite, fpix = CACHE / f"{site}_site.json", CACHE / f"{site}_pixels.parquet"
    if fsite.exists() and fpix.exists():
        return json.loads(fsite.read_text()), pd.read_parquet(fpix)

    u, v = footprint_vectors(px, lat0)
    pix = px[px.contains_site].drop_duplicates(["granule", "mirror_step", "xtrack"]).reset_index(drop=True)
    plat, plon = footprint_points(pix, lat0, u, v)
    row = {"site": site, "site_lat": lat0, "site_lon": lon0,
           "pix_xtrack_step_km": float(np.hypot(*u)), "pix_mirror_step_km": float(np.hypot(*v)),
           "pix_tilt_deg": float(np.degrees(np.arctan(u[0] / u[1])))}     # N-S edge, degrees from north
    out = pix[["site", "granule", "mirror_step", "xtrack"]].copy()

    # Land cover: 10 m near the site; 50 m (nearest) out to 25 km
    bn, bf = bounds(lat0, lon0, NEAR_KM), bounds(lat0, lon0, FAR_KM)
    wc, wtr = read_mosaic([WORLDCOVER.format(tile=t) for t in wc_tiles(bn)], bn, fill=WATER)
    if wc is None:                                   # no land tile at all: open water
        wc = np.full((10, 10), WATER, np.uint8)
        wtr = rasterio.transform.from_bounds(*bn, 10, 10)
    wc = np.where(wc == 0, WATER, wc)                # outside land tiles = sea
    f = sampler(wc, wtr)(plat, plon)
    out["built_frac_pix"] = np.nanmean(f == BUILT, axis=1)
    out["water_frac_pix"] = np.nanmean(f == WATER, axis=1)
    for r, vals in disk_stats(wc, wtr, lat0, lon0, [1, 3]).items():
        row[f"built_{r}km"], row[f"water_{r}km"] = (vals == BUILT).mean(), (vals == WATER).mean()
    wcf, wftr = read_mosaic([WORLDCOVER.format(tile=t) for t in wc_tiles(bf)], bf, fill=WATER,
                            res=(0.0005, 0.0005))
    if wcf is not None:
        wcf = np.where(wcf == 0, WATER, wcf)
        vals = disk_stats(wcf, wftr, lat0, lon0, [25])[25]
        row["built_25km"], row["water_25km"] = (vals == BUILT).mean(), (vals == WATER).mean()
        H, W = wcf.shape                              # distance to nearest permanent water (<= 25 km)
        rr, cc = np.nonzero(wcf == WATER)
        if rr.size:
            wl = wftr.c + wftr.a * (cc + 0.5)
            wa = wftr.f + wftr.e * (rr + 0.5)
            row["dist_water_km"] = float(min(25.0, np.hypot((wl - lon0) * kx(lat0), (wa - lat0) * KY).min()))
        else:
            row["dist_water_km"] = 25.0
    row["urban_contrast"] = (row["built_3km"] + 0.01) / (row.get("built_25km", np.nan) + 0.01)
    out["urban_contrast_pix"] = (out["built_frac_pix"] + 0.01) / (row.get("built_25km", np.nan) + 0.01)

    # Elevation (Copernicus DEM is a surface model: in cities it partly includes buildings)
    dem, dtr = read_mosaic([COPDEM.format(name=n) for n in dem_tiles(bf)], bf, fill=0.0)
    if dem is not None:
        dem = np.where(dem < -1000, 0.0, dem).astype(float)
        e = sampler(dem, dtr)(plat, plon)
        out["elev_mean_pix"] = np.nanmean(e, axis=1)
        out["elev_sd_pix"] = np.nanstd(e, axis=1)
        row["elev_site_m"] = float(sampler(dem, dtr)(np.array([lat0]), np.array([lon0]))[0])
        for r, vals in disk_stats(dem, dtr, lat0, lon0, [5, 25]).items():
            row[f"elev_mean_{r}km"], row[f"elev_sd_{r}km"] = vals.mean(), vals.std()
        row["elev_site_minus_5km"] = row["elev_site_m"] - row["elev_mean_5km"]
        out["elev_site_minus_pix"] = row["elev_site_m"] - out["elev_mean_pix"]

    fsite.write_text(json.dumps({k: (None if isinstance(v, float) and math.isnan(v) else v)
                                 for k, v in row.items()}, default=float))
    out.to_parquet(fpix)
    return row, out


def main():
    CACHE.mkdir(parents=True, exist_ok=True)
    OUT.mkdir(parents=True, exist_ok=True)
    px = pd.read_parquet(PIXELS, columns=["site", "granule", "mirror_step", "xtrack", "lat", "lon", "contains_site"])
    sites = (pd.read_parquet(ROOT / "interim" / "pairs_all.parquet", columns=["site", "site_lat", "site_lon"])
               .drop_duplicates("site").set_index("site"))
    try:
        nei = load_nei()
    except Exception as e:                           # keep going without emissions
        print("NEI emissions skipped:", str(e)[:2000])
        nei = None
    fetch_roads = "--no-roads" not in sys.argv
    only = {a for a in sys.argv[1:] if not a.startswith("--")}
    rows, pix, failed, no_roads = [], [], [], []
    todo = [s for s in sites.index if not only or s in only]
    t0 = time.time()
    for i, s in enumerate(todo, 1):
        lat0, lon0, ps = sites.at[s, "site_lat"], sites.at[s, "site_lon"], px[px.site == s]
        cached = (CACHE / f"{s}_site.json").exists() and (CACHE / f"{s}_pixels.parquet").exists()
        cached_roads = (CACHE / f"{s}_roads.parquet").exists()
        try:
            r, p = process_site(s, ps, lat0, lon0)
        except Exception as e:
            failed.append(s)
            print(f"[{i}/{len(todo)}] {s}: FAILED {repr(e)[:300]}")
            continue
        try:
            add_roads(s, ps, lat0, lon0, r, p, fetch_roads)
            roads = "roads cached" if cached_roads else "roads downloaded"
        except Exception as e:
            no_roads.append(s)
            roads = "roads MISSING"
            if fetch_roads and len(no_roads) <= 3:
                print("   ", str(e)[:600])
        if nei is not None:
            r.update(nei_stats(nei, lat0, lon0))
        rows.append(r)
        pix.append(p)
        print(f"[{i}/{len(todo)}] {s}: {'CACHED, ' if cached else ''}built {r.get('built_3km', np.nan):.2f}, "
              f"water {r.get('water_3km', np.nan):.2f} (3 km); {len(p):,} pixels; {roads}  "
              f"[{(time.time() - t0) / 60:.1f} min]")
        if fetch_roads and not cached_roads:
            time.sleep(1)                            # be polite to the Overpass API
    if rows:
        pd.DataFrame(rows).to_csv(OUT / "site_geo.csv", index=False)
        allpix = pd.concat(pix, ignore_index=True)
        allpix.to_parquet(OUT / "pixel_geo.parquet")
        allpix.to_csv(OUT / "pixel_geo.csv", index=False)           # CSV copies for R without arrow
        keys = pd.read_parquet(ROOT / "interim" / "model_total.parquet",
                               columns=["site", "tempo_time", "granule", "mirror_step", "xtrack"])
        keys["t"] = (keys.pop("tempo_time").astype("int64") / 1e9).round().astype("int64")   # UTC seconds
        keys.to_csv(OUT / "scan_keys.csv", index=False)
        print(f"\nWrote {OUT/'site_geo.csv'} ({len(rows)} sites) and {OUT/'pixel_geo.parquet'}")
    if failed:
        print("Failed completely (rerun to retry; finished sites are cached):", failed)
    if no_roads:
        print(f"Roads missing for {len(no_roads)} sites (rerun later to fill them in; nothing else is redone)")
    if nei is None:
        print("Emissions columns missing: see the NEI message at the top")


if __name__ == "__main__":
    main()
