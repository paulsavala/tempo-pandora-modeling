"""Holdout weeks and development tables (plus an exploratory sample) from raw/interim/.

1. Locks the final-test weeks for the WHOLE study period (Jul 2024 - Jul 2026) in
   data/holdout_weeks.csv (15% of ISO weeks, all sites). The file is committed, so rerunning
   never changes the holdout; it is only created if missing.
2. Removes those weeks -> interim/model_{total,trop}_dev.parquet (all remaining rows).
3. Samples whole site-weeks within each site x month (keeps every site and month, keeps
   within-week correlation intact) -> interim/model_{total,trop}_sample.parquet.

Run from the repository root:

    python pipeline/03_holdout_and_dev.py            # FRAC = 0.25 by default
    python pipeline/03_holdout_and_dev.py 0.4        # a bigger sample

The sample written here is the old exploratory one (development rows only). The sample used
by model/run_sample.R is made by 07_make_sample.py, which keeps the holdout weeks too.
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd

FRAC = float(sys.argv[1]) if len(sys.argv) > 1 else 0.25
SEED = 1
INTERIM = Path("raw/interim")
HOLDOUT = Path("data/holdout_weeks.csv")


def iso_week(dates):
    iso = pd.to_datetime(dates).dt.isocalendar()
    return iso["year"].astype(str) + "-W" + iso["week"].astype(int).map("{:02d}".format)


if not HOLDOUT.exists():
    days = pd.Series(pd.date_range("2024-07-01", "2026-07-09", freq="D"))
    weeks = sorted(iso_week(days).unique())
    rng = np.random.default_rng(20261024)
    hold = sorted(rng.choice(weeks, size=int(np.ceil(0.15 * len(weeks))), replace=False))
    HOLDOUT.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame({"week": hold}).to_csv(HOLDOUT, index=False)
    print(f"Locked {len(hold)} of {len(weeks)} weeks as the final test set -> {HOLDOUT}")
hold = set(pd.read_csv(HOLDOUT)["week"])

for name in ("total", "trop"):
    d = pd.read_parquet(INTERIM / f"model_{name}.parquet")
    d["week"] = iso_week(d["local_date"])
    d["month"] = pd.to_datetime(d["local_date"]).dt.strftime("%Y-%m")
    dev = d[~d["week"].isin(hold)].reset_index(drop=True)
    dev.to_parquet(INTERIM / f"model_{name}_dev.parquet")

    blocks = dev[["site", "week", "month"]].drop_duplicates()
    rng = np.random.default_rng(SEED)
    keep = (blocks.groupby(["site", "month"], group_keys=False)
                  .apply(lambda b: b.sample(n=max(1, int(round(FRAC * len(b)))), random_state=rng.integers(1e9))))
    s = dev.merge(keep[["site", "week"]].drop_duplicates(), on=["site", "week"]).reset_index(drop=True)
    s.to_parquet(INTERIM / f"model_{name}_sample.parquet")
    print(f"\n{name}: {len(d):,} rows -> {len(dev):,} after removing test weeks -> sample {len(s):,} rows "
          f"({len(s) / len(dev):.0%}), {s['site'].nunique()} of {dev['site'].nunique()} sites, "
          f"{s['local_date'].nunique()} days")
    print("  rows per month: ", s["month"].value_counts().sort_index().to_dict())
    q = s.groupby("site").size().describe()[["min", "25%", "50%", "75%", "max"]].round(0).astype(int).to_dict()
    print("  rows per site:  ", q)
    for col in ("y_logratio", "sza", "eff_cloud_fraction", "no2_avg"):
        print(f"  {col:20s} sample median {s[col].median():.4g} vs dev {dev[col].median():.4g}")
