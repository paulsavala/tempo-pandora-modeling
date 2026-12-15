# One-year TEMPO–Pandora NO₂ data (July 2024 – June 2025)

Matched TEMPO satellite and Pandora ground NO₂ measurements over North America for one
full year: local dates **1 July 2024 – 30 June 2025**. One row = one Pandora site × one
TEMPO scan (roughly hourly, daytime). Times are UTC; `local_date` is the local solar date.

This is the dataset for the 12-month model B runs. It is built by the scripts in
`../pipeline/` (see Rebuilding below).

| Folder / file | In git? | What it is |
|---|---|---|
| `full/` | no (archive on Zenodo) | The full dataset, files described below. |
| `sample/` | yes | About a quarter of the site-weeks of `full/` (all 64 sites, holdout weeks included), same layout: `model_total.parquet` (21,405 rows) and `model_total_dev.parquet` (18,361). Used by `model/run_sample.R`. |
| `geo/` | yes (except `pixel_geo.csv`) | Pixel and site land-cover/terrain covariates (`pixel_geo.parquet`, `site_geo.csv`; `pixel_geo.csv` and `scan_keys.csv` are CSV copies). |
| `holdout_weeks.csv` | yes | The fixed holdout weeks for the whole study. |

## Files in `full/`

| File | Sites | Rows | What it is |
|---|---|---|---|
| `model_total.parquet` | 64 | 75,585 | **Main file.** TEMPO total column (tropospheric + stratospheric) vs. Pandora direct-sun total column, after quality filtering. Includes the holdout weeks. |
| `model_total_dev.parquet` | 64 | 63,397 | `model_total` without the holdout weeks. **Model B is fitted on this file.** |
| `filter_log.csv` | | | Rows removed at each filtering step, for both comparisons. |
| `pairs_all.parquet` | 87 | 373,975 | All site × scan matches *before* filtering. Needed only to rerun the filter chain or the pipeline's filter check. |
| `model_total_sample.parquet` | 64 | 18,958 | Older exploratory sample of `model_total_dev` only (no holdout rows). For the pipeline use `../sample/`. |
| `model_trop.parquet` | 67 | 66,090 | TEMPO tropospheric column vs. Pandora **sky-scan** tropospheric column. Used only for the sky-scan level check. |
| `model_trop_dev.parquet` | 67 | 55,653 | `model_trop` without the holdout weeks. |
| `model_trop_sample.parquet` | 67 | 16,641 | About 30% of `model_trop_dev`. |

If you only want to fit or explore the model, `model_total.parquet` and
`model_total_dev.parquet` (plus this README and `filter_log.csv`) are enough.

## Key columns

| Column | Meaning |
|---|---|
| `site`, `site_lat`, `site_lon`, `site_alt_m` | Pandora site and its location |
| `tempo_time`, `local_date`, `local_hour`, `local_solar_time` | Scan time (UTC) and local solar date/time |
| `tempo` | TEMPO total column, `no2_trop + no2_strat` (molecules cm⁻²) |
| `pandora` | Mean Pandora direct-sun total column within ±15 min (`sun_mean`) |
| `y_logratio` | ln(`tempo` / `pandora`): the model's response. Positive = TEMPO reads high |
| `eff_cloud_fraction`, `amf_cloud_pressure` | TEMPO cloud fraction and cloud pressure (hPa) |
| `amf_trop`, `amf_strat`, `amf_total` | TEMPO air mass factors |
| `albedo` | Surface reflectivity used by TEMPO (GLER) |
| `pbl_height` | A priori boundary-layer height used by TEMPO (km) |
| `sza`, `vza`, `raa` | Solar zenith, viewing zenith and relative azimuth angles (degrees) |
| `nbr_trop_std`, `nbr_n` | SD and count of TEMPO tropospheric NO₂ in pixels within 5 km (pixel heterogeneity) |
| `sun_n`, `sun_std`, `sun_unc_mean`, `sun_frac_high` | Pandora readings in the ±15 min window: count, SD, mean stated uncertainty, fraction flagged high quality |
| `built_frac_pix` | Fraction of the TEMPO pixel footprint that is built-up (see below) |
| `built_dev` | `built_frac_pix` minus the site's average over all its rows in `model_total` |
| `water_frac_pix` | Fraction of the pixel footprint that is open water |
| `elev_site_minus_pix` | Site elevation minus mean pixel elevation (m) |
| `log_amf` | log(`amf_trop`), TEMPO's tropospheric air mass factor |
| `amf_dev` | `log_amf` minus the site's average over all its rows in `model_total` |

## Land-cover columns

The built-up and water fractions come from **ESA WorldCover 2021 v200**, a global 10 m
land-cover map (built-up = class 50, water = class 80). For each scan, the TEMPO pixel
footprint (about 2 km N–S × 5 km E–W, slightly tilted) was reconstructed from the
neighbouring pixel centres and sampled on a 30 × 60 grid (about 80 m spacing). The
fraction of grid points in each class gives `built_frac_pix` and `water_frac_pix`.
Elevation comes from the Copernicus DEM GLO-30 (30 m) on the same footprint grid; in cities it is a
surface model and partly includes buildings. Built by `../pipeline/05_pixel_geo.py`
(output `geo/pixel_geo.parquet`).

Zanaga, D. et al. (2022). *ESA WorldCover 10 m 2021 v200.* Zenodo. doi:10.5281/zenodo.7254221

## Filtering (the `model_*` files)

Applied in this order (counts for the total-column file; see `filter_log.csv`):

| Step | Rows left | Removed |
|---|---|---|
| All site × scan rows | 373,975 | |
| TEMPO value present | 355,660 | 18,315 |
| TEMPO main quality flag = 0 | 300,470 | 55,190 |
| Effective cloud fraction ≤ 0.2 | 184,233 | 116,237 |
| Solar zenith angle < 70° | 155,653 | 28,580 |
| No snow or ice | 149,427 | 6,226 |
| At least one Pandora direct-sun reading within ±15 min (QA high or medium) | 75,601 | 73,826 |
| Sites with at least 50 pairs | 75,585 | 16 |

The 50-pair rule is applied to the 12-month counts, so the site list can differ slightly
from the 13-month files.

## Holdout weeks (`_dev` files)

The holdout is a fixed set of calendar weeks, chosen at random for the whole study and
listed in `holdout_weeks.csv`. Nine of this year's 52 weeks fall
in it. Those weeks are removed from the `_dev` files at all sites and kept for the final
check of the models.

## Rebuilding

From the repository root, after the download caches exist in `raw/` (`pipeline/01_download.ipynb`):

    python pipeline/02_build_pairs.py        # raw caches -> raw/interim/ (all months)
    python pipeline/03_holdout_and_dev.py    # holdout weeks -> development tables
    python pipeline/04_cut_year.py           # one year -> data/full/
    python pipeline/05_pixel_geo.py          # land cover and terrain per TEMPO pixel -> data/geo/
    python pipeline/06_add_covariates.py     # built_dev, log_amf, amf_dev -> data/full/
    python pipeline/07_make_sample.py        # data/full/ -> data/sample/
