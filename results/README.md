# Results

Written by the model runs; do not edit by hand.

| Folder | Written by | Contents |
|---|---|---|
| `full/total/` | `model/run_full.R` | Final model on `data/full`: `models/base_fit.rds` (base model: site, day, season, weekday) and `models/main_fit.rds` (final model), `tables/`, `figures/`, `key_results.txt` |
| `sample/total/` | `model/run_sample.R` | The same model on `data/sample`, for a quick check |
| `analysis_figures/` | `analysis/geo_residual_analysis.R` | Figures from the residual screens |
| `sensitivity/` | `analysis/sensitivity/` | Bootstrap curves for the raw-AMF comparison |

`analysis/paper_results.R` adds `paper/` inside a run folder (the paper's tables and marginal-effects figure).

Note: `models/main_fit.rds` stores the quasi-demeaned response in `$model$y`, not the log ratio.
Rebuild the log ratio as fitted value + residual from `tables/07_residuals_for_scoring.csv`
(see `analysis/sensitivity/amf_built_raw_vs_dev.R`).
