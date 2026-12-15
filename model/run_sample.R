## =============================================================================
##  run_sample.R  -  The same model on the small sample (data/sample -> results/sample)
## -----------------------------------------------------------------------------
##  A quick end-to-end check of the whole analysis (about a quarter of the site-weeks, all 64 sites,
##  holdout weeks included). Identical model and candidates to run_full.R; cross-validation,
##  sensitivity runs and the filter-chain check are switched off, and the bootstrap is short.
##
##  Run from the repository root:  source("model/run_sample.R")
## =============================================================================

source("model/tempo_pandora_functions.R")

settings <- pipeline_settings(
  data_dir         = "data/sample",
  out_root         = file.path("results", "sample"),
  model_label      = "Model B, 12 months, sample of site-weeks: + built-up + AMF",
  functions_file   = "model/tempo_pandora_functions.R",
  n_boot           = 20L,
  run_cv           = FALSE,
  run_sensitivity  = FALSE,
  run_no_re_model  = FALSE,
  run_filter_check = FALSE
)

cfg <- default_config()
cfg$error_model <- "site_day"
cfg$k_time      <- 12L
cfg$candidates  <- rbind(default_candidates(),
                         data.frame(name = c("built", "amf"), var = c("built_dev", "amf_dev"), k = c(4L, 4L),
                                    xlab = c("TEMPO pixel built-up fraction minus site average",
                                             "log TEMPO tropospheric AMF minus site average"),
                                    stringsAsFactors = FALSE))

run_tempo_pandora(settings, cfg)
