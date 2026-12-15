"""Interim modeling tables from the months the full run has finished so far.

Same matching and filters as 01_download.ipynb (sections 5-7, copied
verbatim), applied only to months where (nearly) every site's TEMPO cache is
done. Reads the download caches in raw/ and writes the all-months tables to
raw/interim/. Run from the repository root:

    python pipeline/02_build_pairs.py
"""
from pathlib import Path
import json, re
import numpy as np
import pandas as pd
import pyarrow.dataset as ds

OUT_DIR = Path("raw")                # download caches written by 01_download.ipynb
INTERIM = OUT_DIR / "interim"
INTERIM.mkdir(exist_ok=True)

# --- settings copied from the notebook's configuration cell ---
EXCLUDE_SITES = ["Toronto-CNTower"]
PANDORA_QA_KEEP = [0, 1, 10, 11]
NEIGHBOR_KM = 5
MATCH_WINDOW_MIN = 15
FILTERS = dict(tempo_qa_flag=0, max_cloud=0.2, max_sza=70, no_snow=True, min_pandora_n=1, min_pairs_per_site=50)

sites = pd.read_parquet(sorted(OUT_DIR.glob("sites_2024-07-01_*.parquet"))[-1])
sites = sites[~sites["site"].isin(EXCLUDE_SITES)].reset_index(drop=True)
alt = pd.read_parquet(OUT_DIR / "pandora_no2.parquet", columns=["site", "site_alt_m"]).groupby("site")["site_alt_m"].first()
sites["site_alt_m"] = sites["site"].map(alt)

# --- which months are complete? ---
cache = pd.Series([p.stem for p in (OUT_DIR / "tempo_cache").glob("*.parquet")])
per = cache.str.extract(r"^(?P<site>.+)_(?P<month>\d{4}-\d{2})$").dropna()
per = per[per["site"].isin(sites["site"])]
counts = per.groupby("month").size()
complete = sorted(counts[counts >= 0.95 * len(sites)].index)
print(f"{len(sites)} sites; complete months: {complete[0]} to {complete[-1]} ({len(complete)})")
print("partial months skipped:", dict(counts[counts < 0.95 * len(sites)]))

# --- sections 4 (end) and 5, one site at a time so memory stays small ---
# Same code as notebook cells 15 and 17; only the loop order differs.
def _ns(s):
    return s.dt.tz_convert("UTC").dt.tz_localize(None).to_numpy("datetime64[ns]").astype("int64")


def window_stats(t_query, g, prefix):
    w = pd.Timedelta(minutes=MATCH_WINDOW_MIN).value
    tq = _ns(t_query)
    out = {}
    ta = _ns(g["utc_time"])
    out[f"{prefix}_n_all"] = np.searchsorted(ta, tq + w, "right") - np.searchsorted(ta, tq - w, "left")
    k = g[g["qa"].isin(PANDORA_QA_KEEP)]
    tk = _ns(k["utc_time"])
    lo, hi = np.searchsorted(tk, tq - w, "left"), np.searchsorted(tk, tq + w, "right")
    n = hi - lo
    cs = lambda v: np.concatenate([[0.0], np.cumsum(np.nan_to_num(v, nan=0.0))])
    col = k["col"].to_numpy(float)
    s1, s2 = cs(col), cs(col ** 2)
    unc = k["col_unc"].to_numpy(float) if "col_unc" in k else np.full(len(k), np.nan)
    su, nu = cs(unc), cs(~np.isnan(unc))
    sh = cs((k["qa_class"] == 0).to_numpy(float))
    with np.errstate(invalid="ignore", divide="ignore"):
        mean = (s1[hi] - s1[lo]) / n
        var = ((s2[hi] - s2[lo]) - n * mean ** 2) / (n - 1)
        out[f"{prefix}_n"] = n
        out[f"{prefix}_mean"] = np.where(n > 0, mean, np.nan)
        out[f"{prefix}_std"] = np.where(n > 1, np.sqrt(np.clip(var, 0, None)), np.nan)
        out[f"{prefix}_unc_mean"] = np.where((nu[hi] - nu[lo]) > 0, (su[hi] - su[lo]) / (nu[hi] - nu[lo]), np.nan)
        out[f"{prefix}_frac_high"] = np.where(n > 0, (sh[hi] - sh[lo]) / n, np.nan)
    if len(tk):
        j = np.clip(np.searchsorted(tk, tq), 1, len(tk) - 1)
        near = np.minimum(np.abs(tk[j] - tq), np.abs(tk[j - 1] - tq)) / 6e10
        out[f"{prefix}_dt_min"] = np.where(n > 0, near, np.nan)
    else:
        out[f"{prefix}_dt_min"] = np.full(len(tq), np.nan)
    return pd.DataFrame(out)



import pyarrow as pa
import pyarrow.parquet as pq

pan_ds = ds.dataset(OUT_DIR / "pandora_no2.parquet")
t_lo = pd.Timestamp(complete[0] + "-01", tz="UTC") - pd.Timedelta(days=1)
t_hi = (pd.Period(complete[-1], "M") + 1).to_timestamp().tz_localize("UTC") + pd.Timedelta(days=2)
key = ["site", "scan_date", "scan_id"]
blocks, nbrs, writer, schema = [], [], None, None
n_pix, granules = 0, set()
for site in sites["site"]:
    parts = [pd.read_parquet(OUT_DIR / "tempo_cache" / f"{site}_{m}.parquet")
             for m in complete if (OUT_DIR / "tempo_cache" / f"{site}_{m}.parquet").exists()]
    parts = [p for p in parts if len(p)]
    if not parts:
        continue
    tempo = pd.concat(parts, ignore_index=True)
    tempo["time"] = pd.to_datetime(tempo["time"], utc=True).astype("datetime64[ns, UTC]")
    g = tempo["granule"].str.extract(r"_(\d{8})T\d{6}Z_(S\d{3})G\d{2}$")
    tempo["scan_date"], tempo["scan_id"] = g[0], g[1]
    tempo = tempo.drop_duplicates(["site", "granule", "mirror_step", "xtrack"]).reset_index(drop=True)
    n_pix += len(tempo); granules.update(tempo["granule"].unique())
    tbl = pa.Table.from_pandas(tempo, preserve_index=False)
    if writer is None:
        schema = tbl.schema
        writer = pq.ParquetWriter(INTERIM / "tempo_pixels.parquet", schema)
    writer.write_table(tbl.cast(schema))

    o = (tempo[tempo["contains_site"]].sort_values("distance_km")
         .drop_duplicates(key).sort_values(["site", "time"]).reset_index(drop=True))
    pan = pan_ds.to_table(columns=["utc_time", "col", "col_unc", "qa", "qa_class", "mode"],
                          filter=(ds.field("site") == site) & (ds.field("utc_time") >= t_lo) & (ds.field("utc_time") < t_hi)).to_pandas()
    tq = o["time"]
    for mode in ("sky", "sun"):
        gm = pan[pan["mode"] == mode].sort_values("utc_time")
        o = pd.concat([o, window_stats(tq, gm, mode)], axis=1)
    blocks.append(o)

    nb = tempo[tempo["distance_km"] <= NEIGHBOR_KM]
    nbrs.append(nb.groupby(key)["no2_trop"].agg(nbr_n="count", nbr_trop_mean="mean", nbr_trop_std="std").join(
        nb[nb["qa_flag"] == 0].groupby(key)["no2_trop"].agg(nbr_n_flag0="count", nbr_trop_mean_flag0="mean")).reset_index())
    del tempo, pan, parts
writer.close()
print(f"{n_pix:,} TEMPO pixels, {len(granules):,} granules")

pairs = pd.concat(blocks, ignore_index=True).rename(columns={"time": "tempo_time"})
nbr = pd.concat(nbrs, ignore_index=True)
pairs = pairs.merge(nbr, on=key, how="left").merge(sites[["site", "site_lat", "site_lon", "site_alt_m"]], on="site", how="left")
pairs["tempo_trop_plus_strat"] = pairs["no2_trop"] + pairs["no2_strat"]
pairs["sun_minus_tempo_strat"] = pairs["sun_mean"] - pairs["no2_strat"]

# --- section 6 (notebook cell 19) ---
offset_h = pairs["site_lon"] / 15
pairs["local_solar_time"] = pairs["tempo_time"].dt.tz_localize(None) + pd.to_timedelta(offset_h * 3600, unit="s")
pairs["local_date"] = pairs["local_solar_time"].dt.date
pairs["local_hour"] = pairs["local_solar_time"].dt.hour
pairs["doy"] = pairs["local_solar_time"].dt.dayofyear
pairs["weekday"] = pairs["local_solar_time"].dt.dayofweek
# keep only scans whose local date falls in a complete month (the TEMPO window runs 36 h past month end)
lm = pd.to_datetime(pairs["local_date"]).dt.strftime("%Y-%m")
pairs = pairs[lm.isin(complete)].reset_index(drop=True)
pairs.to_parquet(INTERIM / "pairs_all.parquet")
print(f"{len(pairs):,} site x scan rows; direct-sun matches {(pairs['sun_n'] > 0).sum():,}; sky-scan matches {(pairs['sky_n'] > 0).sum():,}")


# --- section 7 (notebook cell 21) ---
def build(pairs, tempo_col, pan_prefix, label):
    log, d = [], pairs.copy()
    def step(name, mask):
        nonlocal d
        before = len(d)
        d = d[mask(d)]
        log.append({"comparison": label, "step": name, "rows_left": len(d), "removed": before - len(d)})
    log.append({"comparison": label, "step": "all site × scan rows", "rows_left": len(d), "removed": 0})
    step("TEMPO value present", lambda x: x[tempo_col].notna())
    step(f"TEMPO qa_flag == {FILTERS['tempo_qa_flag']}", lambda x: x["qa_flag"] == FILTERS["tempo_qa_flag"])
    step(f"cloud fraction <= {FILTERS['max_cloud']}", lambda x: x["eff_cloud_fraction"] <= FILTERS["max_cloud"])
    step(f"SZA < {FILTERS['max_sza']}", lambda x: x["sza"] < FILTERS["max_sza"])
    if FILTERS["no_snow"]:
        step("no snow/ice", lambda x: x["snow_ice_fraction"].fillna(0) == 0)
    step(f"Pandora {pan_prefix}_n >= {FILTERS['min_pandora_n']}", lambda x: x[f"{pan_prefix}_n"] >= FILTERS["min_pandora_n"])
    big = d["site"].value_counts()
    keep = big[big >= FILTERS["min_pairs_per_site"]].index
    step(f"sites with >= {FILTERS['min_pairs_per_site']} pairs", lambda x: x["site"].isin(keep))
    d = d.assign(tempo=d[tempo_col], pandora=d[f"{pan_prefix}_mean"])
    d["y_diff"] = d["tempo"] - d["pandora"]
    with np.errstate(invalid="ignore", divide="ignore"):
        d["y_logratio"] = np.where((d["tempo"] > 0) & (d["pandora"] > 0), np.log(d["tempo"] / d["pandora"]), np.nan)
    d["no2_avg"] = (d["tempo"] + d["pandora"]) / 2
    return d.reset_index(drop=True), pd.DataFrame(log)


model_total, log_total = build(pairs, "tempo_trop_plus_strat", "sun", "total (direct sun)")
model_trop, log_trop = build(pairs, "no2_trop", "sky", "tropospheric (sky scan)")
model_total.to_parquet(INTERIM / "model_total.parquet")
model_trop.to_parquet(INTERIM / "model_trop.parquet")
filter_log = pd.concat([log_total, log_trop], ignore_index=True)
filter_log.to_csv(INTERIM / "filter_log.csv", index=False)
json.dump({"months": complete, "n_sites": int(len(sites)), "built": pd.Timestamp.now().isoformat(timespec="minutes")},
          open(INTERIM / "README.json", "w"), indent=1)
print(filter_log.to_string(index=False))
print(f"model_total: {len(model_total):,} rows, {model_total['site'].nunique()} sites;  "
      f"model_trop: {len(model_trop):,} rows, {model_trop['site'].nunique()} sites")
