"""Add the derived covariates to the 12-month model files in data/full/.

Run from the repository root (after 05_pixel_geo.py):

    python pipeline/06_add_covariates.py

Columns added (same site mean used for dev and holdout rows; both inputs are retrieval/map data,
not Pandora, so there is no leakage into the holdout):
  built_frac_pix, water_frac_pix, elev_site_minus_pix   from data/geo/pixel_geo.parquet (ESA WorldCover, Copernicus DEM)
  built_dev   = built_frac_pix minus the site's average over the 12-month model rows
  log_amf     = log(amf_trop), TEMPO's tropospheric air mass factor
  amf_dev     = log_amf minus the site's average over the 12-month model rows
"""
import numpy as np
import pandas as pd
from pathlib import Path

D = Path("data/full")
g = pd.read_parquet("data/geo/pixel_geo.parquet")[["site", "granule", "mirror_step", "xtrack", "built_frac_pix",
                                                    "water_frac_pix", "elev_site_minus_pix"]]
key = ["site", "granule", "mirror_step", "xtrack"]
added = ["built_frac_pix", "water_frac_pix", "elev_site_minus_pix", "built_dev", "log_amf", "amf_dev"]

for name in ("total", "trop"):
    full = pd.read_parquet(D / f"model_{name}.parquet").drop(columns=added, errors="ignore").merge(g, on=key, how="left")
    assert full.built_frac_pix.notna().all(), "pixel land cover missing for some rows"
    site_means = pd.DataFrame({"built_site_mean": full.groupby("site").built_frac_pix.mean(),
                               "amf_site_mean": np.log(full.amf_trop).groupby(full.site).mean()})
    for suffix in ("", "_dev", "_sample"):
        f = D / f"model_{name}{suffix}.parquet"
        if not f.exists():
            continue
        d = pd.read_parquet(f).drop(columns=added, errors="ignore")
        n = len(d)
        d = d.merge(g, on=key, how="left").merge(site_means, left_on="site", right_index=True)
        d["built_dev"] = d.built_frac_pix - d.pop("built_site_mean")
        d["log_amf"] = np.log(d.amf_trop)
        d["amf_dev"] = d.log_amf - d.pop("amf_site_mean")
        assert len(d) == n and d.built_dev.notna().all() and np.isfinite(d.amf_dev).all()
        d.to_parquet(f)
        print(f"{f.name}: {n:,} rows; built_dev sd {d.built_dev.std():.3f}; amf_dev sd {d.amf_dev.std():.3f}")
