"""Small sample of data/full/ in the same layout, for a quick end-to-end run (model/run_sample.R).

Samples whole site-weeks within each site x month (every site and month stays represented and rows from the
same week stay together), from ALL rows including the holdout weeks, so the pipeline can do its holdout check.
Writes data/sample/model_total.parquet (all sampled rows) and model_total_dev.parquet (sampled rows outside
the holdout weeks in data/holdout_weeks.csv). Run from the repository root (after 06_add_covariates.py):

    python pipeline/07_make_sample.py            # FRAC = 0.25 by default
    python pipeline/07_make_sample.py 0.4
"""
import sys
import warnings
from pathlib import Path
import numpy as np
import pandas as pd

warnings.simplefilter("ignore", FutureWarning)     # pandas groupby.apply notice; behaviour is as intended
FRAC = float(sys.argv[1]) if len(sys.argv) > 1 else 0.25
SEED = 1
SRC, OUT = Path("data/full"), Path("data/sample")
OUT.mkdir(parents=True, exist_ok=True)
hold = set(pd.read_csv("data/holdout_weeks.csv")["week"])


def iso_week(dates):
    iso = pd.to_datetime(dates).dt.isocalendar()
    return iso["year"].astype(str) + "-W" + iso["week"].astype(int).map("{:02d}".format)


d = pd.read_parquet(SRC / "model_total.parquet")
wk, mo = iso_week(d["local_date"]), pd.to_datetime(d["local_date"]).dt.strftime("%Y-%m")
blocks = pd.DataFrame({"site": d["site"], "week": wk, "month": mo}).drop_duplicates()
rng = np.random.default_rng(SEED)
keep = (blocks.groupby(["site", "month"], group_keys=False)
              .apply(lambda b: b.sample(n=max(1, int(round(FRAC * len(b)))), random_state=rng.integers(1e9))))
keep = set(zip(keep["site"], keep["week"]))
s = d[[k in keep for k in zip(d["site"], wk)]].reset_index(drop=True)
s_dev = s[~iso_week(s["local_date"]).isin(hold)].reset_index(drop=True)
s.to_parquet(OUT / "model_total.parquet")
s_dev.to_parquet(OUT / "model_total_dev.parquet")
print(f"sample: {len(s):,} of {len(d):,} rows ({len(s) / len(d):.0%}), {s['site'].nunique()} sites; "
      f"dev {len(s_dev):,} rows, holdout {len(s) - len(s_dev):,} rows")
for col in ("y_logratio", "sza", "eff_cloud_fraction", "amf_dev", "built_dev"):
    print(f"  {col:20s} sample median {s[col].median():.4g} vs full {d[col].median():.4g}")
