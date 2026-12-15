"""One clean year (local dates 2024-07-01 .. 2025-06-30) from the 13-month interim files,
re-applying the same filter chain so the >= 50-pairs-per-site rule uses 12-month counts."""
import numpy as np, pandas as pd
from pathlib import Path
SRC, OUT = Path("raw/interim"), Path("data/full")    # run from the repository root
OUT.mkdir(parents=True, exist_ok=True)
START, END = pd.Timestamp("2024-07-01"), pd.Timestamp("2025-06-30")
def in_year(d): ld = pd.to_datetime(d["local_date"]); return d[(ld >= START) & (ld <= END)]

pairs = in_year(pd.read_parquet(SRC / "pairs_all.parquet")).reset_index(drop=True)
pairs.to_parquet(OUT / "pairs_all.parquet")
log = []
for name, label, tempo, ncol in [("total", "total (direct sun)", pairs.no2_trop + pairs.no2_strat, "sun_n"),
                                 ("trop", "tropospheric (sky scan)", pairs.no2_trop, "sky_n")]:
    steps = [("all site × scan rows", np.ones(len(pairs), bool)),
             ("TEMPO value present", np.isfinite(tempo)),
             ("TEMPO qa_flag == 0", pairs.qa_flag.eq(0).to_numpy()),
             ("cloud fraction <= 0.2", pairs.eff_cloud_fraction.le(0.2).to_numpy()),
             ("SZA < 70", pairs.sza.lt(70).to_numpy()),
             ("no snow/ice", (pairs.snow_ice_fraction.isna() | pairs.snow_ice_fraction.le(0)).to_numpy()),
             (f"Pandora {ncol} >= 1", pairs[ncol].ge(1).to_numpy())]
    keep, prev = np.ones(len(pairs), bool), len(pairs)
    for step, m in steps:
        keep &= m; log.append((label, step, int(keep.sum()), prev - int(keep.sum()))); prev = int(keep.sum())
    cnt = pd.Series(pairs.site[keep]).value_counts()
    ok_sites = set(cnt[cnt >= 50].index)
    keep &= pairs.site.isin(ok_sites).to_numpy()
    log.append((label, "sites with >= 50 pairs", int(keep.sum()), prev - int(keep.sum())))
    for suffix in ["", "_dev", "_sample"]:
        f = SRC / f"model_{name}{suffix}.parquet"
        d = in_year(pd.read_parquet(f)); d = d[d.site.isin(ok_sites)].reset_index(drop=True)
        d.to_parquet(OUT / f.name)
        print(f"{f.name}: {len(d):,} rows, {d.site.nunique()} sites, {pd.to_datetime(d.local_date).min().date()} .. {pd.to_datetime(d.local_date).max().date()}")
    print(f"  {name}: chain gives {int(keep.sum()):,} rows")
pd.DataFrame(log, columns=["comparison", "step", "rows_left", "removed"]).to_csv(OUT / "filter_log.csv", index=False)
