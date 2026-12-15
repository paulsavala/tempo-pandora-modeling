------------------------------------------------------------------------

editor_options: markdown: wrap: 72 ---

# TEMPO vs Pandora NO₂: GAM bias analysis, models A and B

This R analysis evaluates TEMPO NO₂ columns against Pandora direct-sun observations with generalized additive mixed models. It is run twice, with **two error models**, and the two runs are compared.

| Run | Error model for pairs at one site on one day | Fitting |
|----|----|----|
| **A** | AR1: e_t = ρ e\_{t−1} + u_t | `mgcv::bam`, fREML |
| **B** | site-day random intercept: e_t = a_site-day + u_t | `mgcv::gam`, REML, exact quasi-demeaning |

Both runs use the same mean model:

```         
log(TEMPO / Pandora) ~ site offset + day offset + s(season) + s(weekday) + selected covariates
```

They also share the same data, filters, candidate covariates, forward selection, seeds, CV folds and bootstrap resamples. The **only** difference is the error model, so differences between their results are caused by it.

**Why B:** in run A, the residuals stay correlated across 4-hour gaps (lag-1 0.15), which AR1 cannot produce. Adding a site-day random effect removed almost all of that correlation (ρ 0.218 → 0.009) and improved AIC by about 1,000 (sensitivity run (i) of the audited run).

------------------------------------------------------------------------

## Files

| File | What it does |
|----|----|
| `tempo_pandora_functions.R` | All functions, including the whole pipeline (`run_tempo_pandora()`) and the comparison (`compare_tempo_runs()`). |
| `run_A_current.R` | Runs model A, writing `output/A_current/`. |
| `run_B_siteday.R` | Runs model B, writing `output/B_siteday/`. |
| `compare_runs.R` | Compares the two output folders, writing `output/comparison_A_vs_B/`. |

The run scripts contain only paths, run settings and the one model switch (`cfg$error_model`). Every analysis step lives in the function file, so A and B cannot drift apart.

------------------------------------------------------------------------

## Requirements

R ≥ 4.1 with `mgcv`, `ggplot2` (≥ 3.4.0), `parallel`, and `arrow` or `nanoparquet`; `maps` is optional.

``` r
install.packages(c("mgcv", "ggplot2", "arrow", "maps"))
```

------------------------------------------------------------------------

## How to run

1.  Put the four R files in one folder and make it R's working directory.
2.  In `run_A_current.R` and `run_B_siteday.R`, check that `DATA_DIR` points to the folder with the parquet files. It is currently set to the `G:/.../sample` folder.
3.  Run, in this order:

``` r
source("run_A_current.R")    # about 7 h on 15 cores
source("run_B_siteday.R")    # expect 1.5-3 x run A
source("compare_runs.R")     # about 1 min
```

### First time: a quick trial of B

Model B uses a fitting path that has not yet been run on your machine. Before the full run, set in `run_B_siteday.R`:

``` r
n_boot = 20L, n_cv_repeats = 1L
```

This takes well under an hour and shows whether everything works. Then restore 500 and 5 and run it fully.

### Check that the restructuring changed nothing in A

Run A's `key_results.txt` should match the audited run (`output_1`) in every number: - R = 0.893, MBP = −11.4 %; - AR1 ρ = 0.218; - selected terms `level -> cloud -> albedo -> hetero -> hour -> sza -> pbl`; - the same holdout, CV and bootstrap figures.

The only differences are the added tables listed below and the missing sensitivity variant (i). If any number differs, stop and send me the run log.

------------------------------------------------------------------------

## Run settings vs model settings

- **Run settings** (`pipeline_settings()` in the run scripts) define where, how much, and which steps:

  | Setting | Meaning |
  |----|----|
  | `data_dir`, `out_root`, `model_label` | Input folder, output folder, and the label printed in outputs. |
  | `n_boot`, `n_cv_repeats` | Bootstrap replicates and CV repeats (500 and 5). |
  | `n_cores` | Defaults to all cores − 1. |
  | `run_cv`, `run_bootstrap`, `run_sensitivity`, `run_holdout`, `run_no_re_model`, `run_filter_check` | Switch steps on or off. |
  | `run_siteday_sensitivity` | Run A only; the old 2-hour `bam` site-day fit (FALSE, since run B replaces it). |

- **Model settings** (`cfg <- default_config()`) define the model: filters, candidates, `error_model` (`"ar1"` or `"site_day"`), retransformation, CV/bootstrap blocking, and so on. See the comments in `default_config()`.

**Pairing:** with the same `n_boot`, every bootstrap replicate and CV fold is identical in A and B. With a smaller B run, B's replicates and folds are a paired subset of A's.

------------------------------------------------------------------------

## How model B is fitted

For a site-day with n pairs, the random-intercept model has covariance Σ = σ²I + τ²J (J = all-ones). With λ = σ²/τ² and θ = 1 − √(λ/(n + λ)), subtracting θ × (site-day mean) from the response and from every column of the model matrix makes the errors independent. Then:

- an ordinary penalized fit of the transformed data is exactly the random-intercept fit;
- the smooths and penalties are unchanged, and coefficients keep their usual meaning.

This is feasible GLS (Fuller & Battese 1974), implemented in `fit_site_day_cs()` via mgcv's `gam(fit = FALSE)` → transform → `gam(G = G)`.

- **Variance estimation:** σ² and τ² come from a one-way ANOVA of the residuals by site-day. This is iterated twice (`cfg$site_day_iterations`), estimated on the base model, and then held fixed during forward selection, as ρ is in model A.
- **Exact AIC:** `model_aic()` adds the Jacobian term, so B's AIC is the exact likelihood of the untransformed data.

The transformation, the Jacobian and the GLS equivalence were verified numerically.

------------------------------------------------------------------------

## Outputs

Each run writes `<out_root>/total/` with `key_results.txt`, `logs/run_log.txt`, `tables/`, `figures/` and `models/`, the same structure as before.

Tables added in both runs:

| Table | Content |
|----|----|
| `07_error_structure.csv` | σ², ρ (A), τ² (B), site and day offset SDs. |
| `07_residual_autocorrelation.csv` | Now also intra-site-day correlation, raw and whitened. |
| `07_residuals_for_scoring.csv`, `10_holdout_residuals.csv` | Residuals used by the comparison. |
| `09_level_effect_controls.csv` | NO₂-level effect for all pairs, for the direct-sun level on the sky-scan pairs (new control), and for the sky-scan level. It separates a **sample** effect from a **level-variable** effect. |

The comparison writes `output/comparison_A_vs_B/`:

| File | Content |
|----|----|
| `comparison_report.txt` | All criteria, paired CV, and the verdict. |
| `tables/comparison_criteria.csv` | One row per criterion: A, B, which is better. |
| `tables/comparison_cv_paired.csv` | Fold-by-fold RMSE differences on identical folds. |
| `tables/comparison_effects.csv`, `comparison_effect_ranges.csv`, `comparison_selection_frequency.csv`, `comparison_level_controls.csv` | Side-by-side results. |
| `figures/effects_A_vs_B.png` | Effect curves of both models with their bootstrap bands. |

------------------------------------------------------------------------

## How "better" is decided

The rule is fixed before seeing the results:

1.  **Primary: holdout log score.** This is the joint Gaussian log density of each held-out site-day's residuals under the run's own error model. It is a proper scoring rule, and it rewards the dependence structure that is actually present.
2.  **The whitened residuals must be cleaner:** lag-1 autocorrelation and intra-site-day correlation closer to 0.
3.  **Point prediction must not be worse:** holdout log-ratio RMSE no more than 1 % higher.

B is preferred only if 1–3 all favour it; A is preferred if the log score favours A; otherwise there is no clear winner. The report also shows: - the dev conditional log-likelihood and AIC; - holdout MABP; - paired CV; - how honest each model's CIs are (bootstrap width / model width; 1 = honest).

**What to expect:** predictions for new days cannot use a site-day offset, so A and B should predict about equally well. The error model matters mainly for uncertainty, for which terms forward selection keeps, and for the weighting of pairs. The NO₂-level effect was 27 points in A and 22.5 points with a site-day effect.

------------------------------------------------------------------------

## Notes and limitations

- **B is fitted with `gam` (REML), A with `bam` (fREML).** Both are REML-type estimators; tiny numerical differences between engines are expected.
- **Log scores treat site-days as independent.** Site-days on the same day share the day offset, which both models include in the covariance only through its variance.
- **Interpretation:** effects are % changes in the geometric-mean TEMPO/Pandora ratio, not MBP. Use the bootstrap bands, not the model CIs. SZA and solar hour are concurve and cannot be interpreted separately.
