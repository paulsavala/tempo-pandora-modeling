## =============================================================================
##  run_full.R  -  Final model B on the full 12-month data (data/full -> results/full)
## -----------------------------------------------------------------------------
##  Model B: log(TEMPO/Pandora) ~ site + day random effects + s(season) + s(weekday)
##           + covariates chosen by forward selection; site-day random intercept in the errors.
##  Writes results/full/total/: models/ (base_fit.rds = base model, main_fit.rds = final model),
##  tables/, figures/, key_results.txt.
##
##  Run from the repository root (open tempo-pandora-gam.Rproj):  source("model/run_full.R")
##  Needs mgcv, nanoparquet (or arrow), dplyr, ggplot2. The data must include the AMF and built-up
##  columns added by pipeline/06_add_covariates.py.
##
##  Run time: hours. Cross-validation (5 repeats) and the bootstrap (500 replicates) dominate; for a
##  quicker run set n_cv_repeats = 1L and n_boot = 100L (what the exploratory runs used).
## =============================================================================

source("model/tempo_pandora_functions.R")

settings <- pipeline_settings(
  data_dir       = "data/full",
  out_root       = file.path("results", "full"),
  model_label    = "Model B, 12 months, all sites: + built-up + AMF",
  functions_file = "model/tempo_pandora_functions.R",
  n_boot         = 500L,
  n_cv_repeats   = 5L
)

cfg <- default_config()
cfg$error_model <- "site_day"
cfg$k_time      <- 12L
## AMF enters as the within-site deviation (amf_dev). For the raw log AMF instead, use var = "log_amf"
## (both columns are in data/full; see analysis/sensitivity/amf_built_raw_vs_dev.R for the comparison).
cfg$candidates  <- rbind(default_candidates(),
                         data.frame(name = c("built", "amf"), var = c("built_dev", "amf_dev"), k = c(4L, 4L),
                                    xlab = c("TEMPO pixel built-up fraction minus site average",
                                             "log TEMPO tropospheric AMF minus site average"),
                                    stringsAsFactors = FALSE))

run_tempo_pandora(settings, cfg)
