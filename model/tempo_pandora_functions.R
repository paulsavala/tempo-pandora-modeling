## =============================================================================
##  tempo_pandora_functions.R
## -----------------------------------------------------------------------------
##  Function library for the TEMPO vs Pandora NO2 bias analysis.
##  This file only defines functions (and loads mgcv + ggplot2).
##    run_A_current.R  -> run_tempo_pandora() with the current main model (AR1)
##    run_B_siteday.R  -> run_tempo_pandora() with the site-day error model
##    compare_runs.R   -> compare_tempo_runs() on the two output folders
##
##  FRAMEWORK (Pearce et al. 2011, Atmos. Environ. 45, 1328-1336)
##    1. A base GAM absorbs space and time structure        (Pearce model 3.2)
##    2. Candidate covariates are added by forward selection on AIC  (model 3.3)
##    3. Aggregate effect = R2(final) - R2(base)
##    4. Each effect is reported as 100 * (exp(s(x)) - 1) %, centred on the
##       data average exactly as in Pearce.
##  The response is y = log(TEMPO / Pandora), so every effect is a % change
##  in the GEOMETRIC-mean TEMPO/Pandora ratio.
##  AUDIT FIX [C1]: this is NOT the same estimand as MBP/MABP of Ghahremanloo
##  et al. (2025), which are ratios of arithmetic means. exp(E[log r]) differs
##  from E[r] by about exp(sigma^2/2), and the log ratio requires TEMPO > 0.
##  validation_metrics() therefore also reports geo_bias_pct for comparison.
##
##  MODEL
##    y = b0 + s(site, re) + s(day_f, re) + s(time_days) + s(dow, cc)
##           + selected candidate smooths + e
##    Three error models (cfg$error_model):
##      "ar1"          (model A)  e ~ AR1 within each site-day        mgcv::bam, fREML
##      "site_day"     (model B)  e = a_site-day + u, a ~ N(0, tau2)  mgcv::gam, REML,
##                     fitted exactly by quasi-demeaning (fit_site_day_cs)
##      "site_day_ar1" (model C)  e = a_site-day + u, u ~ AR1 within the site-day:
##                     Cov = sigma2 * rho^|i-j| + tau2, fitted exactly by Cholesky
##                     whitening of each site-day (fit_site_day_cs)
##    s(site, re)  : persistent site offset (altitude, siting, local gradients)
##    s(day_f, re) : offset shared by all sites on a day (a priori profiles,
##                   stratosphere, synoptic weather)
##    s(time_days) : common seasonal drift            (Pearce's s(time))
##    s(dow, cc)   : weekly cycle                      (Pearce's s(dow))
##    AR1 errors   : consecutive hourly pairs at one site on one day are
##                   correlated. Ignoring this makes every CI too narrow.
##                   rho is estimated from the base-model residuals of the
##                   data being analysed (re-estimated in every CV fold and
##                   every bootstrap replicate).
##
##  LEAKAGE RULES
##    1. No predictor of a pair uses that pair's own TEMPO or Pandora value.
##       AUDIT FIX [C2]: 'hetero' (SD of neighbouring TEMPO pixels) contained
##       the site pixel's own TEMPO value; it is now recomputed without it
##       (cfg$hetero_mode). Even then it measures scan-level TEMPO noise, so its
##       effect is partly a Jensen artefact of the log ratio (see audit).
##       The NO2-level covariate is the mean Pandora value of the OTHER pairs
##       at the same site on the same day (leave-one-out). The supplied
##       no2_avg = (TEMPO + Pandora)/2 shares noise with the response and is
##       only used in a clearly labelled sensitivity run.
##    2. Holdout rows (model_*.parquet minus model_*_dev.parquet) never enter
##       fitting, selection, grids, rho, or the covariates of dev rows.
##    3. CV folds are whole days or whole sites, so a site-day never spans two
##       folds and the leave-one-out level never crosses folds. Forward
##       selection is re-run inside every training fold.
##       AUDIT FIX [M4]: week blocks and spatial site clusters are added,
##       because neighbouring days and co-located Pandoras are not independent.
##       This is CV with in-fold selection, not nested CV (no outer/inner loop).
##    4. Random effects of unseen sites/days are set to zero at prediction.
## =============================================================================


## -----------------------------------------------------------------------------
## 0. Packages, small utilities
## -----------------------------------------------------------------------------

check_packages <- function() {
  need <- c("mgcv", "ggplot2", "parallel")
  ok <- vapply(need, requireNamespace, logical(1), quietly = TRUE)
  if (!all(ok)) stop("Please install: ", paste(need[!ok], collapse = ", "), call. = FALSE)
  if (!requireNamespace("arrow", quietly = TRUE) && !requireNamespace("nanoparquet", quietly = TRUE)) {
    stop("Please install 'arrow' (preferred) or 'nanoparquet' to read the parquet files.", call. = FALSE)
  }
  if (utils::packageVersion("ggplot2") < "3.4.0") {
    stop("ggplot2 >= 3.4.0 is required (the code uses 'linewidth').", call. = FALSE)
  }
  invisible(TRUE)
}
check_packages()
suppressPackageStartupMessages({
  library(mgcv)
  library(ggplot2)
})

`%||%` <- function(a, b) if (is.null(a)) b else a

## Logging to the console and (optionally) to a file.
.tp_log <- new.env(parent = emptyenv())
set_log_file <- function(path) {
  assign("file", path, envir = .tp_log)
  invisible(path)
}
log_msg <- function(...) {
  msg <- sprintf("[%s] %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), paste0(...))
  message(msg)
  f <- get0("file", envir = .tp_log, inherits = FALSE)
  if (!is.null(f)) cat(msg, "\n", sep = "", file = f, append = TRUE)
  invisible(msg)
}

## Runs `expr`, logs its duration, and turns errors into a logged message
## (returns NULL) unless critical = TRUE. Assignments inside `expr` happen in
## the caller's environment.
run_step <- function(name, expr, critical = FALSE) {
  log_msg(">>> ", name)
  t0 <- Sys.time()
  out <- tryCatch(expr, error = function(e) {
    log_msg("!!! ", name, " FAILED: ", conditionMessage(e))
    if (critical) stop(e)
    NULL
  })
  mem <- tryCatch(sum(gc(verbose = FALSE)[, 2]), error = function(e) NA_real_)   # MB in use after gc
  log_msg(sprintf("<<< %s (%.1f min, R memory in use %.0f MB)", name,
                  as.numeric(difftime(Sys.time(), t0, units = "mins")), mem))
  invisible(out)
}

## Evaluate `expr` with a fixed seed without disturbing the global RNG stream.
with_seed <- function(seed, expr) {
  has_old <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  old <- if (has_old) get(".Random.seed", envir = globalenv()) else NULL
  on.exit({
    if (has_old) assign(".Random.seed", old, envir = globalenv())
    else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) rm(".Random.seed", envir = globalenv())
  }, add = TRUE)
  set.seed(seed)
  expr
}

make_out_dirs <- function(root, name) {
  base <- file.path(root, name)
  dirs <- list(root = base, tab = file.path(base, "tables"), fig = file.path(base, "figures"),
               mod = file.path(base, "models"), log = file.path(base, "logs"))
  for (d in dirs) dir.create(d, recursive = TRUE, showWarnings = FALSE)
  dirs
}

write_tab <- function(x, dir, name) {
  if (is.null(x)) return(invisible(NULL))
  if (is.matrix(x)) x <- data.frame(row = rownames(x), x, check.names = FALSE, stringsAsFactors = FALSE)
  f <- file.path(dir, paste0(name, ".csv"))
  utils::write.csv(x, f, row.names = FALSE)
  invisible(f)
}

save_plot <- function(p, dir, name, width = 9, height = 6, cfg = NULL) {
  if (is.null(p)) return(invisible(NULL))
  f <- file.path(dir, paste0(name, ".png"))
  ggplot2::ggsave(f, p, width = width, height = height, dpi = cfg$dpi %||% 300, limitsize = FALSE)
  if (isTRUE(cfg$save_pdf)) {
    ggplot2::ggsave(sub("\\.png$", ".pdf", f), p, width = width, height = height, limitsize = FALSE)
  }
  invisible(f)
}

## Build and save a plot; a failure in one figure is logged and never stops
## the run.
save_plot_safe <- function(make, dir, name, width = 9, height = 6, cfg = NULL) {
  tryCatch({
    p <- make()
    save_plot(p, dir, name, width, height, cfg)
  }, error = function(e) {
    log_msg("!!! figure '", name, "' failed: ", conditionMessage(e))
    NULL
  })
}

theme_tp <- function(base_size = 11) {
  ggplot2::theme_bw(base_size = base_size) +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank(),
                   strip.background = ggplot2::element_rect(fill = "grey92", colour = "grey70"),
                   plot.title = ggplot2::element_text(face = "bold"),
                   plot.subtitle = ggplot2::element_text(colour = "grey25", size = base_size - 1),
                   legend.position = "bottom")
}

to_pct <- function(v) 100 * (exp(v) - 1)

## log() for positive values, NA otherwise (no NaN warnings).
safe_log <- function(v) {
  out <- rep(NA_real_, length(v))
  ok <- is.finite(v) & v > 0
  out[ok] <- log(v[ok])
  out
}

UNITS_LAB <- "1e15 molec/cm2"


## -----------------------------------------------------------------------------
## 1. Configuration
## -----------------------------------------------------------------------------

## Candidate covariates. `var` is the column created by prepare_pairs().
default_candidates <- function() {
  data.frame(
    name = c("sza", "cloud", "albedo", "level", "pbl", "hour", "hetero"),
    var  = c("sza", "cloud", "albedo", "level", "pbl", "hour", "hetero"),
    k    = c(6L, 5L, 5L, 6L, 5L, 6L, 5L),
    xlab = c("Solar zenith angle (deg)",
             "Effective cloud fraction",
             "Surface albedo (GLER)",
             "log NO2 level: Pandora, other pairs same site-day (log 1e15)",
             "A priori PBL height (km)",
             "Local solar hour",
             "log10 SD of neighbouring TEMPO pixels (1e15)"),
    stringsAsFactors = FALSE
  )
}

default_config <- function() {
  list(
    seed        = 20261028L,
    units       = 1e15,
    time_origin = as.Date("2024-07-01"),
    
    ## filters (identical to filter_log.csv; re-applied as a safety check)
    max_cloud      = 0.2,
    max_sza        = 70,
    max_dt_min     = 15,
    min_pairs_site = 50L,
    
    ## NO2-level covariate: "pandora_loo" (leakage-free), "no2_avg" (shares
    ## TEMPO noise), "sky_loo" (AUDIT FIX [M11]: site-day mean of the Pandora
    ## SKY-SCAN column, whose errors are largely independent of direct-sun
    ## errors; total comparison only), or "none"
    level_covariate = "pandora_loo",
    
    ## AUDIT FIX [M6] Pandora reference quality. Minimum share of the window's
    ## readings in the high-quality class (codes 0/10). 0 = original run.
    ## DATA CHECK (dev, total): 43% of pairs include medium-quality readings,
    ## but quality class is nearly unrelated to SZA/cloud (|rho| < 0.1) and the
    ## MBP is unchanged (-11.9% vs -11.6%). Kept at 0; high-only (= 1, as in
    ## Ghahremanloo et al.) is run as sensitivity (h) instead of losing 43% of pairs.
    pandora_min_frac_high = 0,
    
    ## AUDIT FIX [C2] 'hetero': "exclude_own" removes the site pixel's own TEMPO
    ## value from the neighbourhood SD (needs nbr_n and nbr_trop_mean);
    ## "original" keeps the supplied nbr_trop_std. hetero_ddof: divisor used
    ## upstream for nbr_trop_std (1 = sample SD). CONFIRM WITH THE PIPELINE.
    ## DATA CHECK: recomputed from tempo_pixels.parquet, the neighbourhood is all
    ## pixels within 5 km, ALWAYS includes the site pixel, is unfiltered, and
    ## nbr_trop_std uses ddof = 1 (max rel. diff 2.6e-15). The LOO formula below
    ## matches a direct recomputation to 2e-11.
    hetero_mode = "exclude_own",
    hetero_ddof = 1L,
    
    ## model
    random_effects = TRUE,       # FALSE drops s(site) and s(day_f) from the base model
    k_time        = 8L,          # ~ one basis function per month over 7 months
    candidates    = default_candidates(),
    allow_interaction = TRUE,    # ti(sza, cloud) once both main effects are in
    interaction_term  = "ti(sza, cloud, k = c(5, 5))",
    interaction_label = "ti(sza,cloud)",
    aic_min_gain  = 2,           # a term enters only if AIC drops by >= 2
    ## Error model for pairs at one site on one day:
    ##   "ar1"      model A: AR1 errors (mgcv::bam, fREML)
    ##   "site_day" model B: random intercept per site-day, fitted exactly by
    ##              quasi-demeaning (mgcv::gam, REML); see fit_site_day_cs()
    ##   "site_day_ar1" model C: site-day random intercept plus AR1 errors within the
    ##              site-day, fitted exactly by Cholesky whitening; see fit_site_day_cs()
    error_model   = "ar1",
    site_day_iterations = 2L,    # models B and C: variance components re-estimated this many times
    site_day_engine = "bam",     # model B: "bam" (fast, verified) or "gam" (exact, about 40x slower)
    gam_nthreads  = 1L,          # model B: threads per fit (CV and bootstrap still use all cores)
    use_ar1       = TRUE,        # model A only
    rho_max       = 0.9,
    ## AUDIT FIX [Mo2], REVISED after the data check: residual lag-1 is 0.23 at
    ## ~1 h and still 0.15 across gaps > 90 min, i.e. a persistent site-day level,
    ## not AR1 decay. Breaking series at gaps would lose that correlation, so the
    ## default is Inf (original behaviour); a site-day random effect is tested
    ## instead (sensitivity (i)).
    ar_max_gap_min = Inf,
    ## AUDIT FIX [M2], REVISED after the run: the three bias definitions differ
    ## in this data (dev: ratio of sums -11.4%, mean ratio -4.5%, geometric
    ## -8.3%). "none" (original) removes the geometric bias; "smearing" (Duan)
    ## removes the mean-ratio bias; "mbp" rescales on the training data so the
    ## corrected TEMPO has MBP = 0 there, the metric the papers report.
    retransform   = "mbp",
    discrete      = FALSE,       # exact fits; TRUE is faster on very large data
    nthreads      = 1L,
    
    ## reporting
    grid_probs     = c(0.01, 0.99),   # effect curves only inside this range
    n_grid         = 60L,
    n_bins_partial = 25L,
    n_bins_desc    = 10L,
    ci_level       = 0.95,
    outlier_logratio = log(3),        # |log ratio| > log 3 counted as outlier
    cloud_thresholds = c(0.02, 0.05, 0.08, 0.10, 0.12, 0.15, 0.20),
    
    ## AUDIT FIX [M4]/[M5] dependence-aware CV and bootstrap
    site_cluster_km     = 25,      # sites closer than this form one cluster
    boot_time_block     = "week",  # "day" reproduces the original bootstrap
    boot_resample_sites = TRUE,    # FALSE reproduces the original bootstrap
    n_sim_simultaneous  = 5000L,   # AUDIT FIX [Mo6] simultaneous bands
    
    ## Pandora self-consistency screening (Rawat et al. 2026 style)
    screen_min_n        = 30L,
    screen_min_r2       = 0.45,
    screen_max_bias_pct = 50,
    
    ## figures
    dpi = 300, save_pdf = FALSE
  )
}

active_candidates <- function(cfg) {
  cand <- cfg$candidates
  if (identical(cfg$level_covariate, "none")) cand <- cand[cand$name != "level", , drop = FALSE]
  rownames(cand) <- NULL
  cand
}

cand_term <- function(cfg, name) {
  if (identical(name, "sza:cloud")) return(cfg$interaction_term)
  cand <- active_candidates(cfg)
  i <- match(name, cand$name)
  if (is.na(i)) stop("Unknown candidate: ", name)
  sprintf("s(%s, k = %d)", cand$var[i], as.integer(cand$k[i]))
}

base_terms <- function(cfg) {
  fixed <- c(sprintf("s(time_days, k = %d)", as.integer(cfg$k_time)),
             's(dow, bs = "cc", k = 5)')
  if (isFALSE(cfg$random_effects)) return(fixed)
  c('s(site, bs = "re")', 's(day_f, bs = "re")', fixed)
}

RE_LABELS <- c(site = "s(site)", day = "s(day_f)")

## Smooths for which effect curves are reported (selected candidates plus the
## two smooth base terms).
effect_specs <- function(cfg) {
  cand <- active_candidates(cfg)
  rbind(
    data.frame(name = cand$name, var = cand$var, label = sprintf("s(%s)", cand$var),
               xlab = cand$xlab, stringsAsFactors = FALSE),
    data.frame(name = c("time", "dow"), var = c("time_days", "dow"),
               label = c("s(time_days)", "s(dow)"),
               xlab = c(sprintf("Days since %s (base term: seasonal drift)", format(cfg$time_origin)),
                        "Day of week, 1 = Monday (base term)"),
               stringsAsFactors = FALSE)
  )
}

## Which TEMPO and Pandora quantities are compared.
comparison_spec <- function(name, data_dir) {
  name <- match.arg(name, c("total", "trop"))
  if (name == "total") {
    list(name = "total",
         label = "TEMPO total column (trop + strat) vs Pandora direct-sun",
         file_full = file.path(data_dir, "model_total.parquet"),
         file_dev  = file.path(data_dir, "model_total_dev.parquet"),
         tempo_expected = function(x) x$no2_trop + x$no2_strat,
         tempo_expected_label = "no2_trop + no2_strat",
         pandora_col = "sun_mean", n_col = "sun_n", dt_col = "sun_dt_min", std_col = "sun_std",
         frac_col = "sun_frac_high",
         log_label = "total (direct sun)")
  } else {
    list(name = "trop",
         label = "TEMPO tropospheric column vs Pandora sky-scan",
         file_full = file.path(data_dir, "model_trop.parquet"),
         file_dev  = file.path(data_dir, "model_trop_dev.parquet"),
         tempo_expected = function(x) x$no2_trop,
         tempo_expected_label = "no2_trop",
         pandora_col = "sky_mean", n_col = "sky_n", dt_col = "sky_dt_min", std_col = "sky_std",
         frac_col = "sky_frac_high",
         log_label = "tropospheric (sky scan)")
  }
}

required_columns <- function(spec) {
  unique(c("site", "granule", "mirror_step", "xtrack", "tempo_time", "local_date",
           "local_solar_time", "local_hour", "doy", "weekday", "scan_date", "scan_id",
           "no2_trop", "no2_strat", "qa_flag", "eff_cloud_fraction", "albedo",
           "snow_ice_fraction", "pbl_height", "sza", "vza", "contains_site", "distance_km",
           "site_lat", "site_lon", "site_alt_m", "tempo", "pandora", "y_diff", "y_logratio",
           "no2_avg", "nbr_trop_std", "sun_mean", "sun_n", "sky_mean", "sky_n",
           "sun_minus_tempo_strat",
           spec$pandora_col, spec$n_col, spec$dt_col, spec$std_col))
}


## -----------------------------------------------------------------------------
## 2. Reading and standardising data
## -----------------------------------------------------------------------------

read_parquet_df <- function(path) {
  if (!file.exists(path)) stop("File not found: ", path, call. = FALSE)
  x <- if (requireNamespace("arrow", quietly = TRUE)) {
    arrow::read_parquet(path)
  } else {
    nanoparquet::read_parquet(path)
  }
  x <- as.data.frame(x, stringsAsFactors = FALSE)
  if ("__index_level_0__" %in% names(x)) x[["__index_level_0__"]] <- NULL
  x
}

standardize_types <- function(x) {
  x <- as.data.frame(x, stringsAsFactors = FALSE)
  for (v in intersect(c("site", "granule", "scan_date", "scan_id"), names(x))) {
    x[[v]] <- as.character(x[[v]])
  }
  if ("local_date" %in% names(x) && !inherits(x$local_date, "Date")) {
    x$local_date <- if (is.numeric(x$local_date)) as.Date(x$local_date, origin = "1970-01-01") else as.Date(x$local_date)
  }
  if ("contains_site" %in% names(x)) x$contains_site <- as.logical(x$contains_site)
  x
}

## Unique identifier of one TEMPO pixel matched to one site.
make_key <- function(x) paste(x$site, x$granule, x$mirror_step, x$xtrack, sep = "|")

## Local solar hour from the local_solar_time column. That column stores the
## local solar clock as a timestamp, so the hour is the time of day of its
## numeric value. Falls back to local_hour + 0.5 if the value is implausible.
## AUDIT NOTE [Mo1]: the plausibility window 3-21 h cannot detect a UTC
## timestamp (UTC 13-23 h passes), and local_hour may be US Central clock time
## for every site (data dictionary). audit_data() now reports, per site, the
## median of (solar hour - local_hour) and the share of fallback values.
solar_hour <- function(x, return_flag = FALSE) {
  h <- if (inherits(x$local_solar_time, "POSIXt")) {
    (as.numeric(x$local_solar_time) %% 86400) / 3600
  } else {
    rep(NA_real_, nrow(x))
  }
  bad <- !is.finite(h) | h < 3 | h > 21
  h[bad] <- x$local_hour[bad] + 0.5
  if (return_flag) return(list(hour = h, fallback = bad))
  h
}

## Monday-based week index, platform independent (1970-01-05 was a Monday).
week_id <- function(date) as.character(floor(as.numeric(as.Date(date) - as.Date("1970-01-05")) / 7))


## -----------------------------------------------------------------------------
## 3. Data audit
## -----------------------------------------------------------------------------

## Compares two columns that should be identical.
check_identity <- function(a, b, name, rel_tol = 1e-6) {
  both <- is.finite(a) & is.finite(b)
  rel <- abs(a - b) / pmax(abs(a), abs(b), 1)
  data.frame(check = name,
             n_compared = sum(both),
             n_mismatch = sum(rel[both] > rel_tol),
             max_rel_diff = if (any(both)) max(rel[both]) else NA_real_,
             n_missing_only_first  = sum(!is.finite(a) & is.finite(b)),
             n_missing_only_second = sum(is.finite(a) & !is.finite(b)),
             passed = any(both) && all(rel[both] <= rel_tol),
             stringsAsFactors = FALSE)
}

## Full audit of one model table. Returns a list of data frames.
audit_data <- function(raw, spec, cfg) {
  x <- standardize_types(raw)
  miss <- setdiff(required_columns(spec), names(x))
  if (length(miss)) stop("Missing required columns: ", paste(miss, collapse = ", "), call. = FALSE)
  key <- make_key(x)
  hf <- solar_hour(x, return_flag = TRUE)
  h <- hf$hour
  ## AUDIT FIX [M4] co-located Pandoras can sit in the same TEMPO pixel: the
  ## same TEMPO value then appears under two sites (leaks across site folds).
  pix <- paste(x$granule, x$mirror_step, x$xtrack, sep = "|")
  pix_sites <- tapply(as.character(x$site), pix, function(s) paste(sort(unique(s)), collapse = " + "))
  pix_sites <- pix_sites[grepl(" + ", pix_sites, fixed = TRUE)]
  shared_pixels <- if (length(pix_sites)) {
    as.data.frame(table(sites_sharing_pixel = unname(pix_sites)), stringsAsFactors = FALSE)
  } else data.frame(sites_sharing_pixel = character(0), Freq = integer(0))
  hour_check <- do.call(rbind, lapply(split(seq_len(nrow(x)), as.character(x$site)), function(i) {
    data.frame(site = x$site[i[1]], n = length(i),
               median_solar_minus_local_hour = stats::median(h[i] - x$local_hour[i], na.rm = TRUE),
               share_fallback_to_local_hour = mean(hf$fallback[i]), lon = x$site_lon[i[1]],
               stringsAsFactors = FALSE)
  }))
  
  overview <- data.frame(
    item = c("rows", "columns", "sites", "dates", "site-days", "first local date", "last local date",
             "duplicated pixel keys (site|granule|mirror_step|xtrack)",
             "site x scan with more than one pixel",
             "TEMPO pixels shared by more than one site",
             "solar hour: share with floor(hour) == local_hour",
             "solar hour: min", "solar hour: max"),
    value = c(nrow(x), ncol(x), length(unique(x$site)), length(unique(x$local_date)),
              length(unique(paste(x$site, x$local_date))),
              format(min(x$local_date)), format(max(x$local_date)),
              sum(duplicated(key)),
              sum(duplicated(paste(x$site, x$scan_date, x$scan_id))),
              sum(shared_pixels$Freq),
              sprintf("%.3f", mean(floor(h) == x$local_hour)),
              sprintf("%.2f", min(h)), sprintf("%.2f", max(h))),
    stringsAsFactors = FALSE)
  
  missing <- data.frame(column = names(x),
                        n_missing = vapply(x, function(v) sum(is.na(v)), numeric(1)),
                        stringsAsFactors = FALSE)
  missing$pct_missing <- round(100 * missing$n_missing / nrow(x), 3)
  missing <- missing[order(-missing$n_missing), , drop = FALSE]
  
  identities <- rbind(
    check_identity(x$tempo, spec$tempo_expected(x), paste("tempo ==", spec$tempo_expected_label)),
    check_identity(x$pandora, x[[spec$pandora_col]], paste("pandora ==", spec$pandora_col)),
    check_identity(x$y_diff, x$tempo - x$pandora, "y_diff == tempo - pandora"),
    check_identity(x$y_logratio, suppressWarnings(log(x$tempo / x$pandora)), "y_logratio == log(tempo / pandora)"),
    check_identity(x$no2_avg, (x$tempo + x$pandora) / 2,
                   "no2_avg == (tempo + pandora) / 2   [if TRUE it contains TEMPO noise]"),
    check_identity(x$weekday, as.numeric(format(x$local_date, "%u")) - 1, "weekday == ISO weekday - 1 (0 = Monday)"),
    check_identity(x$doy, as.numeric(format(x$local_date, "%j")), "doy == day of year of local_date")
  )
  if ("tempo_trop_plus_strat" %in% names(x)) {
    identities <- rbind(identities, check_identity(x$tempo_trop_plus_strat, x$no2_trop + x$no2_strat,
                                                   "tempo_trop_plus_strat == no2_trop + no2_strat"))
  }
  
  rng <- data.frame(
    variable = c("sza", "eff_cloud_fraction", "albedo", "qa_flag", "snow_ice_fraction", "distance_km",
                 spec$dt_col, spec$n_col, "pbl_height", "site_alt_m", "vza"),
    expected_min = c(0, 0, 0, 0, 0, 0, 0, 1, 0, -100, 0),
    expected_max = c(cfg$max_sza, cfg$max_cloud, 1, 0, 0, 10, cfg$max_dt_min, Inf, 6000, 5000, 90),
    stringsAsFactors = FALSE)
  stats_rng <- t(vapply(rng$variable, function(v) {
    z <- as.numeric(x[[v]])
    f <- z[is.finite(z)]
    c(min = if (length(f)) min(f) else NA_real_, max = if (length(f)) max(f) else NA_real_,
      n_missing = sum(!is.finite(z)))
  }, numeric(3)))
  rng <- cbind(rng, as.data.frame(stats_rng))
  rng$n_below <- vapply(seq_len(nrow(rng)), function(i) sum(as.numeric(x[[rng$variable[i]]]) < rng$expected_min[i], na.rm = TRUE), numeric(1))
  rng$n_above <- vapply(seq_len(nrow(rng)), function(i) sum(as.numeric(x[[rng$variable[i]]]) > rng$expected_max[i], na.rm = TRUE), numeric(1))
  rng$ok <- rng$n_below == 0 & rng$n_above == 0
  rng$contains_site_all_true <- all(x$contains_site %in% TRUE)
  
  nonpos <- data.frame(
    item = c("TEMPO <= 0", "Pandora <= 0", "either <= 0 (log ratio undefined)"),
    n = c(sum(x$tempo <= 0, na.rm = TRUE), sum(x$pandora <= 0, na.rm = TRUE),
          sum(!(x$tempo > 0 & x$pandora > 0), na.rm = TRUE)),
    stringsAsFactors = FALSE)
  nonpos$pct <- round(100 * nonpos$n / nrow(x), 3)
  
  sites <- do.call(rbind, lapply(split(x, x$site), function(s) {
    lr <- suppressWarnings(log(s$tempo / s$pandora))
    data.frame(site = s$site[1], n = nrow(s), n_days = length(unique(s$local_date)),
               first = format(min(s$local_date)), last = format(max(s$local_date)),
               lat = s$site_lat[1], lon = s$site_lon[1], alt_m = s$site_alt_m[1],
               coords_constant = length(unique(s$site_lat)) == 1L && length(unique(s$site_lon)) == 1L,
               median_tempo = stats::median(s$tempo) / cfg$units,
               median_pandora = stats::median(s$pandora) / cfg$units,
               MBP = 100 * mean(s$tempo - s$pandora) / mean(s$pandora),
               n_nonpositive = sum(!(s$tempo > 0 & s$pandora > 0)),
               n_outlier = sum(abs(lr) > cfg$outlier_logratio, na.rm = TRUE),
               median_window_cv = stats::median(s[[spec$std_col]] / abs(s[[spec$pandora_col]]), na.rm = TRUE),
               stringsAsFactors = FALSE)
  }))
  rownames(sites) <- NULL
  
  list(overview = overview, missing = missing, identities = identities, ranges = rng,
       nonpositive = nonpos, sites = sites, shared_pixels = shared_pixels, hour_check = hour_check)
}

## Splits the full table into dev and holdout and describes how the split
## was made (by site, by date, by site-day, or by row).
split_holdout <- function(full_raw, dev_raw) {
  full <- standardize_types(full_raw)
  dev  <- standardize_types(dev_raw)
  kf <- make_key(full)
  kd <- make_key(dev)
  in_dev <- kf %in% kd
  hold <- full[!in_dev, , drop = FALSE]
  sd_dev  <- unique(paste(dev$site, dev$local_date))
  sd_hold <- paste(hold$site, hold$local_date)
  site_new <- setdiff(unique(hold$site), unique(dev$site))
  date_new <- setdiff(unique(format(hold$local_date)), unique(format(dev$local_date)))
  share_sd <- if (nrow(hold)) mean(sd_hold %in% sd_dev) else NA_real_
  type <- if (!nrow(hold)) {
    "no holdout rows"
  } else if (length(site_new) == length(unique(hold$site))) {
    "site holdout (holdout sites never appear in dev)"
  } else if (length(date_new) == length(unique(format(hold$local_date)))) {
    "date holdout (holdout dates never appear in dev)"
  } else if (share_sd == 0) {
    "site-day holdout (whole site-days held out)"
  } else {
    "row-level or mixed holdout (some holdout site-days also appear in dev)"
  }
  diag <- data.frame(
    item = c("rows full", "rows dev", "rows holdout (full minus dev)", "dev rows not found in full",
             "duplicated keys in dev", "sites dev", "sites holdout", "holdout sites not in dev",
             "dates dev", "dates holdout", "holdout dates not in dev",
             "share of holdout rows whose site-day is also in dev", "split type"),
    value = c(nrow(full), nrow(dev), nrow(hold), sum(!(kd %in% kf)), sum(duplicated(kd)),
              length(unique(dev$site)), length(unique(hold$site)), length(site_new),
              length(unique(dev$local_date)), length(unique(hold$local_date)), length(date_new),
              sprintf("%.3f", share_sd), type),
    stringsAsFactors = FALSE)
  list(holdout = hold, diagnostics = diag, split_type = type)
}

## Re-creates the filter chain of filter_log.csv from pairs_all.parquet and
## compares row counts step by step with the log and with the model table.
verify_filter_chain <- function(pairs_all, filter_log, spec, cfg, n_model_rows) {
  p <- standardize_types(pairs_all)
  steps <- list(
    "all site x scan rows"  = rep(TRUE, nrow(p)),
    "TEMPO value present"   = is.finite(spec$tempo_expected(p)),
    "TEMPO qa_flag == 0"    = !is.na(p$qa_flag) & p$qa_flag == 0,
    "cloud fraction <= max" = !is.na(p$eff_cloud_fraction) & p$eff_cloud_fraction <= cfg$max_cloud,
    "SZA < max"             = !is.na(p$sza) & p$sza < cfg$max_sza,
    "no snow/ice"           = is.na(p$snow_ice_fraction) | p$snow_ice_fraction <= 0,
    "Pandora n >= 1"        = !is.na(p[[spec$n_col]]) & p[[spec$n_col]] >= 1
  )
  keep <- rep(TRUE, nrow(p))
  left <- integer(0)
  for (nm in names(steps)) {
    keep <- keep & steps[[nm]]
    left <- c(left, sum(keep))
  }
  tab <- table(p$site[keep])
  keep <- keep & p$site %in% names(tab)[tab >= cfg$min_pairs_site]
  left <- c(left, sum(keep))
  out <- data.frame(step = c(names(steps), sprintf("sites with >= %d pairs", cfg$min_pairs_site)),
                    rows_left_recomputed = left, stringsAsFactors = FALSE)
  if (!is.null(filter_log)) {
    lg <- filter_log[filter_log$comparison == spec$log_label, , drop = FALSE]
    out$rows_left_log <- if (nrow(lg) == nrow(out)) lg$rows_left else NA_integer_
    out$step_name_in_log <- if (nrow(lg) == nrow(out)) lg$step else NA_character_
    out$match <- out$rows_left_recomputed == out$rows_left_log
  } else {
    out$rows_left_log <- NA_integer_
    out$step_name_in_log <- NA_character_
    out$match <- NA
  }
  final <- data.frame(step = "rows in model table", rows_left_recomputed = n_model_rows,
                      stringsAsFactors = FALSE)
  for (v in setdiff(names(out), names(final))) final[[v]] <- NA
  final$match <- left[length(left)] == n_model_rows
  rbind(out, final)
}


## -----------------------------------------------------------------------------
## 4. Preparing the analysis data
## -----------------------------------------------------------------------------

## Mean Pandora value of the OTHER pairs in the same site-day.
## pool: data frame with key, site_day, pandora. A target row whose key is in
## the pool has its own value removed.
loo_site_day_mean <- function(key, site_day, pool) {
  s <- tapply(pool$pandora, pool$site_day, sum)
  n <- tapply(pool$pandora, pool$site_day, length)
  S <- as.numeric(s[site_day])
  N <- as.numeric(n[site_day])
  own <- pool$pandora[match(key, pool$key)]
  mine <- !is.na(own)
  S[mine] <- S[mine] - own[mine]
  N[mine] <- N[mine] - 1
  list(mean = ifelse(!is.na(N) & N >= 1, S / N, NA_real_),
       n_other = ifelse(is.na(N), 0, N))
}

## AUDIT FIX [C2] Neighbourhood SD without the site pixel's own TEMPO value.
## Exact algebra on the supplied summaries: with n pixels, mean m, SD s
## (divisor n - ddof) and own value v,  sum of squares = (n - ddof) s^2 + n m^2.
## ASSUMES that the neighbourhood includes the site pixel and uses unfiltered
## no2_trop (data dictionary: "unfiltered"). Verify against the raw pixels.
hetero_covariate <- function(x, cfg) {
  s <- x$nbr_trop_std
  if (identical(cfg$hetero_mode, "exclude_own")) {
    if (all(c("nbr_n", "nbr_trop_mean") %in% names(x))) {
      n  <- as.numeric(x$nbr_n)
      m  <- x$nbr_trop_mean
      v  <- x$no2_trop
      dd <- as.numeric(cfg$hetero_ddof %||% 1L)
      ss <- (n - dd) * s^2 + n * m^2
      n1 <- n - 1
      m1 <- (n * m - v) / n1
      var1 <- (ss - v^2 - n1 * m1^2) / (n1 - dd)
      s <- ifelse(is.finite(var1) & (n1 - dd) >= 1 & var1 > 0, sqrt(var1), NA_real_)
    } else {
      log_msg("  WARNING: nbr_n / nbr_trop_mean missing: 'hetero' still contains the site pixel's own TEMPO value")
    }
  }
  safe_log(s / cfg$units) / log(10)
}

## Filters, derives covariates and builds the leakage-free NO2 level.
## level_pool: Pandora values allowed to inform the level covariate. For dev
## data leave NULL (dev only). For holdout data pass prep_dev$pool, so holdout
## rows may use dev Pandora values but dev rows never use holdout values.
## AUDIT FIX [M1] require_positive = FALSE keeps TEMPO <= 0 (y is NA there) so
## that the difference-response sensitivity run really uses those pairs.
prepare_pairs <- function(raw, spec, cfg, level_pool = NULL, min_pairs_site = cfg$min_pairs_site,
                          require_positive = TRUE) {
  x <- standardize_types(raw)
  miss <- setdiff(required_columns(spec), names(x))
  if (length(miss)) stop("Missing columns: ", paste(miss, collapse = ", "), call. = FALSE)
  
  step_log <- new.env(parent = emptyenv())
  step_log$tab <- data.frame(step = "input rows", rows_left = nrow(x), stringsAsFactors = FALSE)
  filt <- function(x, ok, name) {
    ok[is.na(ok)] <- FALSE
    x <- x[ok, , drop = FALSE]
    step_log$tab <- rbind(step_log$tab, data.frame(step = name, rows_left = nrow(x), stringsAsFactors = FALSE))
    x
  }
  
  ## the filters of filter_log.csv, re-applied (they should remove nothing)
  x <- filt(x, is.finite(x$tempo) & is.finite(x$pandora), "TEMPO and Pandora values finite")
  x <- filt(x, x$qa_flag == 0, "TEMPO qa_flag == 0")
  x <- filt(x, x$eff_cloud_fraction <= cfg$max_cloud, sprintf("effective cloud fraction <= %.2f", cfg$max_cloud))
  x <- filt(x, x$sza < cfg$max_sza, sprintf("SZA < %g", cfg$max_sza))
  x <- filt(x, is.na(x$snow_ice_fraction) | x$snow_ice_fraction <= 0, "no snow/ice")
  x <- filt(x, x$contains_site, "TEMPO pixel contains the site")
  x <- filt(x, x[[spec$n_col]] >= 1, sprintf("Pandora %s >= 1", spec$n_col))
  x <- filt(x, x[[spec$dt_col]] <= cfg$max_dt_min, sprintf("Pandora scans within %g min", cfg$max_dt_min))
  
  ## AUDIT FIX [M6] restrict the reference to high-quality Pandora readings
  fc <- spec$frac_col
  mf <- cfg$pandora_min_frac_high %||% 0
  if (mf > 0) {
    if (!is.null(fc) && fc %in% names(x)) {
      x <- filt(x, x[[fc]] >= mf, sprintf("Pandora %s >= %g (high-quality class only)", fc, mf))
    } else {
      log_msg("  WARNING: column ", fc, " not found; Pandora medium-quality readings remain in the reference")
    }
  }
  
  ## one pixel per site and TEMPO scan (closest pixel kept)
  x <- x[order(x$site, x$scan_date, x$scan_id, x$distance_km), , drop = FALSE]
  x <- filt(x, !duplicated(paste(x$site, x$scan_date, x$scan_id)), "one pixel per site x scan (closest kept)")
  
  ## derived variables
  x$key        <- make_key(x)
  x$site_day   <- paste(x$site, format(x$local_date, "%Y-%m-%d"), sep = "_")
  x$day_f      <- format(x$local_date, "%Y-%m-%d")
  x$time_days  <- as.numeric(x$local_date - cfg$time_origin)
  x$dow        <- as.numeric(format(x$local_date, "%u"))        # 1 = Monday
  x$hour       <- solar_hour(x)
  x$month      <- format(x$local_date, "%Y-%m")
  x$cloud      <- x$eff_cloud_fraction
  x$pbl        <- x$pbl_height / 1000
  x$hetero     <- hetero_covariate(x, cfg)                      # AUDIT FIX [C2]
  x$pct_diff   <- ifelse(x$pandora > 0, 100 * (x$tempo - x$pandora) / x$pandora, NA_real_)
  x$diff_u     <- (x$tempo - x$pandora) / cfg$units
  
  ## leakage-free NO2 level (leave-one-out within site-day)
  own_pool <- x[, c("key", "site_day", "pandora")]
  pool <- if (is.null(level_pool)) own_pool else
    rbind(level_pool, own_pool[!(own_pool$key %in% level_pool$key), , drop = FALSE])
  lo <- loo_site_day_mean(x$key, x$site_day, pool)
  x$level_loo     <- lo$mean / cfg$units
  x$n_other_pairs <- lo$n_other
  if (identical(cfg$level_covariate, "sky_loo")) {        # AUDIT FIX [M11]
    if (identical(spec$name, "trop")) stop("sky_loo uses the sky-scan reference itself; use it only for 'total'", call. = FALSE)
    ok_sky <- is.finite(x$sky_mean) & x$sky_mean > 0
    sky_pool <- data.frame(key = x$key[ok_sky], site_day = x$site_day[ok_sky], pandora = x$sky_mean[ok_sky],
                           stringsAsFactors = FALSE)
    x$level_sky <- loo_site_day_mean(x$key, x$site_day, sky_pool)$mean / cfg$units
  }
  x$level <- switch(cfg$level_covariate,
                    pandora_loo = safe_log(x$level_loo),
                    sky_loo     = safe_log(x$level_sky),
                    no2_avg     = safe_log(x$no2_avg / cfg$units),
                    none        = NA_real_,
                    stop("cfg$level_covariate must be 'pandora_loo', 'sky_loo', 'no2_avg' or 'none'.", call. = FALSE))
  
  ## everything that passed the quality filters (used for descriptive work)
  filtered <- x
  
  np <- !(x$tempo > 0 & x$pandora > 0)
  nonpos <- data.frame(site = names(table(x$site)), n_pairs = as.integer(table(x$site)),
                       n_nonpositive = as.integer(tapply(np, x$site, sum)), stringsAsFactors = FALSE)
  nonpos$pct_nonpositive <- round(100 * nonpos$n_nonpositive / nonpos$n_pairs, 2)
  
  if (require_positive) {
    x <- filt(x, x$tempo > 0 & x$pandora > 0, "TEMPO > 0 and Pandora > 0 (log ratio defined)")
    x$y <- log(x$tempo / x$pandora)
  } else {
    x <- filt(x, x$pandora > 0, "Pandora > 0 (TEMPO <= 0 kept: difference response only)")
    x$y <- ifelse(x$tempo > 0, log(x$tempo / x$pandora), NA_real_)
  }
  
  cand <- active_candidates(cfg)
  ## AUDIT NOTE [M7]: requiring every candidate (incl. level, which needs a
  ## second pair in the site-day) defines the sample for ALL models, so
  ## single-pair site-days are dropped even when 'level' is never selected.
  need <- unique(c(if (require_positive) "y" else "diff_u", "time_days", "dow", cand$var))
  cc <- Reduce(`&`, lapply(need, function(v) is.finite(x[[v]])), rep(TRUE, nrow(x)))
  x <- filt(x, cc, "all model variables available (level needs another pair in the site-day)")
  
  if (min_pairs_site > 0) {
    tab <- table(x$site)
    x <- filt(x, x$site %in% names(tab)[tab >= min_pairs_site], sprintf("sites with >= %d pairs", min_pairs_site))
  }
  if (!nrow(x)) stop("prepare_pairs(): no rows left after filtering", call. = FALSE)
  
  x$site     <- factor(x$site)
  x$day_f    <- factor(x$day_f)
  x$site_day <- factor(x$site_day)
  rownames(x) <- NULL
  list(data = x, filtered = filtered, steps = step_log$tab, pool = own_pool, nonpositive = nonpos)
}

## Columns needed by the model functions (keeps the data sent to parallel workers small).
model_columns <- function(cfg) {
  unique(c("y", "diff_u", "tempo", "pandora", "no2_avg", "site", "day_f", "site_day", "tempo_time", "site_cluster",
           "local_date", "time_days", "dow", "month", "hour", "cloud", "sza",
           active_candidates(cfg)$var, "site_alt_m",
           "site_lat", "site_lon", "level_loo"))
}

## Effect grids (fixed once from the main analysis data, reused everywhere).
make_grids <- function(d, specs, cfg) {
  g <- list()
  for (i in seq_len(nrow(specs))) {
    v <- specs$var[i]
    if (specs$name[i] == "dow") {
      g[["dow"]] <- seq(1, 7, length.out = 61)
    } else {
      q <- stats::quantile(d[[v]], cfg$grid_probs, names = FALSE)
      g[[specs$name[i]]] <- seq(q[1], q[2], length.out = cfg$n_grid)
    }
  }
  g
}


## -----------------------------------------------------------------------------
## 5. Validation metrics (definitions of Ghahremanloo et al. 2025, eq. 1-5)
## -----------------------------------------------------------------------------

## AUDIT FIX [Mi3] Deming regression (errors in both axes, variance ratio
## lambda = var(err_est) / var(err_obs)), as used by Rawat et al. (2026).
deming_fit <- function(x, y, lambda = 1) {
  sxx <- stats::var(x); syy <- stats::var(y); sxy <- stats::cov(x, y)
  if (!is.finite(sxy) || sxy == 0) return(c(intercept = NA_real_, slope = NA_real_))
  b <- (syy - lambda * sxx + sqrt((syy - lambda * sxx)^2 + 4 * lambda * sxy^2)) / (2 * sxy)
  c(intercept = mean(y) - b * mean(x), slope = b)
}

validation_metrics <- function(est, obs, units = 1e15) {
  ok <- is.finite(est) & is.finite(obs)
  e <- est[ok] / units
  o <- obs[ok] / units
  n <- length(o)
  if (n < 3) {
    return(data.frame(n = n, R = NA_real_, IOA = NA_real_, MB = NA_real_, MBP = NA_real_,
                      MAB = NA_real_, MABP = NA_real_, RMSE = NA_real_, RMSEP = NA_real_,
                      slope = NA_real_, intercept = NA_real_, mean_obs = NA_real_, mean_est = NA_real_,
                      slope_deming = NA_real_, intercept_deming = NA_real_, geo_bias_pct = NA_real_,
                      n_positive = NA_integer_))
  }
  d <- e - o
  mo <- mean(o)
  denom <- sum((abs(e - mo) + abs(o - mo))^2)
  cf <- if (stats::sd(o) > 0) stats::coef(stats::lm(e ~ o)) else c(NA_real_, NA_real_)
  dm <- deming_fit(o, e)
  pos <- e > 0 & o > 0     # geometric bias: the estimand of the log-ratio GAM
  data.frame(n = n,
             R = if (stats::sd(e) > 0 && stats::sd(o) > 0) stats::cor(e, o) else NA_real_,
             IOA = if (denom > 0) 1 - sum(d^2) / denom else NA_real_,
             MB = mean(d), MBP = 100 * mean(d) / mo,
             MAB = mean(abs(d)), MABP = 100 * mean(abs(d)) / mo,
             RMSE = sqrt(mean(d^2)), RMSEP = 100 * sqrt(mean(d^2)) / mo,
             slope = unname(cf[2]), intercept = unname(cf[1]),
             mean_obs = mo, mean_est = mean(e),
             slope_deming = unname(dm["slope"]), intercept_deming = unname(dm["intercept"]),
             geo_bias_pct = if (any(pos)) 100 * (exp(mean(log(e[pos] / o[pos]))) - 1) else NA_real_,
             n_positive = sum(pos))
}

metrics_by <- function(x, group = NULL, units = 1e15, est = "tempo", obs = "pandora") {
  if (is.null(group)) return(cbind(group = "all", validation_metrics(x[[est]], x[[obs]], units)))
  g <- as.character(x[[group]])
  parts <- split(seq_len(nrow(x)), g)
  out <- do.call(rbind, lapply(parts, function(i) validation_metrics(x[[est]][i], x[[obs]][i], units)))
  out <- cbind(stats::setNames(data.frame(names(parts), stringsAsFactors = FALSE), group), out)
  rownames(out) <- NULL
  out
}

## Cumulative cloud thresholds, as in Ghahremanloo et al. (2025) Figure 2.
metrics_cloud_thresholds <- function(x, thresholds, units = 1e15) {
  do.call(rbind, lapply(thresholds, function(t) {
    i <- x$cloud <= t
    cbind(cloud_max = t, validation_metrics(x$tempo[i], x$pandora[i], units))
  }))
}

site_meta <- function(x) {
  s <- split(x, as.character(x$site))
  out <- do.call(rbind, lapply(s, function(z) {
    data.frame(site = as.character(z$site[1]), lat = z$site_lat[1], lon = z$site_lon[1],
               alt_m = z$site_alt_m[1],
               ## AUDIT FIX [M3] site_alt_m is height above SEA LEVEL. ASL minus
               ## TEMPO terrain is reported for information only: in this data it
               ## ranges from -120 m (ChapelHillNC) to +148 m (WrightwoodCA), i.e.
               ## terrain error, so it is NOT used as instrument height.
               alt_agl_approx_m = if ("terrain_height" %in% names(z))
                 z$site_alt_m[1] - stats::median(z$terrain_height, na.rm = TRUE) else NA_real_,
               n_pairs = nrow(z), n_days = length(unique(z$local_date)),
               median_pandora = stats::median(z$pandora) / 1e15, stringsAsFactors = FALSE)
  }))
  rownames(out) <- NULL
  out
}

## Pandora self-consistency, adapted from Rawat et al. (2026): at a well
## calibrated site, the direct-sun tropospheric column (direct-sun total minus
## TEMPO stratosphere) and the sky-scan tropospheric column should agree.
## Only Pandora data and the TEMPO stratospheric column are used here; the
## TEMPO tropospheric retrieval being evaluated is not.
pandora_screening <- function(x, cfg) {
  ok <- is.finite(x$sky_mean) & is.finite(x$sun_minus_tempo_strat) &
    x$sky_n >= 1 & x$sun_n >= 1
  z <- x[ok, , drop = FALSE]
  sites <- sort(unique(as.character(x$site)))
  rows <- lapply(sites, function(s) {
    w <- z[as.character(z$site) == s, , drop = FALSE]
    n <- nrow(w)
    r2 <- if (n >= 3 && stats::sd(w$sky_mean) > 0 && stats::sd(w$sun_minus_tempo_strat) > 0) {
      stats::cor(w$sky_mean, w$sun_minus_tempo_strat)^2
    } else NA_real_
    bias <- if (n >= 3) 100 * (mean(w$sky_mean) - mean(w$sun_minus_tempo_strat)) / mean(w$sun_minus_tempo_strat) else NA_real_
    data.frame(site = s, n_simultaneous = n, r2_ds_vs_ss = r2, bias_ss_vs_ds_pct = bias,
               stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows)
  out$status <- ifelse(out$n_simultaneous < cfg$screen_min_n, "insufficient data",
                       ifelse(is.na(out$r2_ds_vs_ss) | out$r2_ds_vs_ss < cfg$screen_min_r2 |
                                abs(out$bias_ss_vs_ds_pct) > cfg$screen_max_bias_pct,
                              "flagged", "ok"))
  out
}

## Bias by decile bins of one covariate at a time (as in the JGR papers).
binned_bias <- function(x, vars, labels, nbins = 10) {
  out <- list()
  for (j in seq_along(vars)) {
    v <- x[[vars[j]]]
    ok <- is.finite(v) & is.finite(x$tempo) & is.finite(x$pandora)
    if (sum(ok) < 50) next
    br <- unique(stats::quantile(v[ok], seq(0, 1, length.out = nbins + 1), names = FALSE))
    if (length(br) < 3) next
    bin <- cut(v[ok], br, include.lowest = TRUE)
    s <- split(which(ok), bin)
    s <- s[lengths(s) > 0]
    out[[length(out) + 1]] <- do.call(rbind, lapply(s, function(i) {
      pdf <- x$pct_diff[i][is.finite(x$pct_diff[i])]
      q <- if (length(pdf)) stats::quantile(pdf, c(0.25, 0.5, 0.75), names = FALSE) else rep(NA_real_, 3)
      data.frame(variable = vars[j], label = labels[j], x_mid = stats::median(v[i]), n = length(i),
                 MBP = 100 * sum(x$tempo[i] - x$pandora[i]) / sum(x$pandora[i]),
                 MABP = 100 * sum(abs(x$tempo[i] - x$pandora[i])) / sum(x$pandora[i]),
                 q25 = q[1], q50 = q[2], q75 = q[3], stringsAsFactors = FALSE)
    }))
  }
  res <- do.call(rbind, out)
  rownames(res) <- NULL
  res
}

## Quantile box statistics per group (no outlier clutter).
box_stats <- function(v, g) {
  s <- split(v, as.character(g))
  out <- do.call(rbind, lapply(names(s), function(k) {
    z <- s[[k]][is.finite(s[[k]])]
    q <- if (length(z)) stats::quantile(z, c(0.05, 0.25, 0.5, 0.75, 0.95), names = FALSE) else rep(NA_real_, 5)
    data.frame(group = k, q05 = q[1], q25 = q[2], q50 = q[3], q75 = q[4], q95 = q[5], n = length(z),
               stringsAsFactors = FALSE)
  }))
  rownames(out) <- NULL
  out
}


## -----------------------------------------------------------------------------
## 6. Descriptive plots of the data
## -----------------------------------------------------------------------------

## Where are the sites, how many pairs, and what is their raw mean bias?
plot_site_map <- function(site_tab, title) {
  lim <- min(60, max(abs(site_tab$MBP), na.rm = TRUE))
  p <- ggplot2::ggplot(site_tab, ggplot2::aes(lon, lat))
  if (requireNamespace("maps", quietly = TRUE)) {
    world  <- ggplot2::map_data("world", region = c("USA", "Canada", "Mexico"))
    states <- ggplot2::map_data("state")
    p <- p +
      ggplot2::geom_polygon(data = world, ggplot2::aes(long, lat, group = group), inherit.aes = FALSE,
                            fill = "grey96", colour = "grey55", linewidth = 0.2) +
      ggplot2::geom_polygon(data = states, ggplot2::aes(long, lat, group = group), inherit.aes = FALSE,
                            fill = NA, colour = "grey75", linewidth = 0.15)
  }
  p + ggplot2::geom_point(ggplot2::aes(size = n, fill = MBP), shape = 21, colour = "grey15", stroke = 0.3) +
    ggplot2::scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", midpoint = 0,
                                  limits = c(-lim, lim), oob = scales::squish, name = "Mean bias MBP (%)") +
    ggplot2::scale_size_area(max_size = 7, name = "Pairs") +
    ggplot2::coord_quickmap(xlim = range(site_tab$lon) + c(-3, 3), ylim = range(site_tab$lat) + c(-2, 2)) +
    ggplot2::labs(x = "Longitude", y = "Latitude", title = title,
                  subtitle = "Point size: matched pairs. Colour: 100 x mean(TEMPO - Pandora) / mean(Pandora). Install 'maps' for borders.") +
    theme_tp()
}

## When does each site contribute data?
plot_coverage <- function(x, site_order) {
  wk <- format(as.Date(cut(x$local_date, "week")))
  cnt <- stats::aggregate(list(n = rep(1L, nrow(x))), by = list(site = as.character(x$site), week = wk), FUN = sum)
  cnt$week <- as.Date(cnt$week)
  cnt$site <- factor(cnt$site, levels = site_order)
  ggplot2::ggplot(cnt, ggplot2::aes(week, site, fill = n)) +
    ggplot2::geom_tile() +
    ggplot2::scale_fill_viridis_c(name = "Pairs per week") +
    ggplot2::scale_x_date(date_breaks = "1 month", date_labels = "%b %Y", expand = c(0, 0)) +
    ggplot2::labs(x = NULL, y = NULL, title = "Data coverage: matched pairs per site and week",
                  subtitle = "Sites ordered west (bottom) to east (top). Gaps are cloudy periods, outages, or seasonal SZA limits.") +
    theme_tp(9) + ggplot2::theme(axis.text.y = ggplot2::element_text(size = 6))
}

## How well do TEMPO and Pandora agree overall?
plot_scatter_pairs <- function(x, met, units, title) {
  df <- data.frame(o = x$pandora / units, e = x$tempo / units)
  lim <- stats::quantile(c(df$o, df$e), c(0.001, 0.995), names = FALSE)
  lab <- sprintf("N = %d\nR = %.2f   IOA = %.2f\nMB = %.2f (%.1f%%)\nMAB = %.2f (%.1f%%)\nRMSE = %.2f (%.1f%%)\nOLS: y = %.2fx + %.2f",
                 met$n, met$R, met$IOA, met$MB, met$MBP, met$MAB, met$MABP, met$RMSE, met$RMSEP,
                 met$slope, met$intercept)
  ggplot2::ggplot(df, ggplot2::aes(o, e)) +
    ggplot2::geom_bin_2d(bins = 90) +
    ggplot2::scale_fill_viridis_c(trans = "log10", name = "Pairs") +
    ggplot2::geom_abline(slope = 1, intercept = 0, linetype = 2) +
    ggplot2::geom_smooth(method = "lm", formula = y ~ x, se = FALSE, colour = "red", linewidth = 0.6) +
    ggplot2::annotate("text", x = lim[1], y = lim[2], label = lab, hjust = 0, vjust = 1, size = 3) +
    ggplot2::coord_equal(xlim = lim, ylim = lim) +
    ggplot2::labs(x = paste0("Pandora NO2 (", UNITS_LAB, ")"), y = paste0("TEMPO NO2 (", UNITS_LAB, ")"),
                  title = title, subtitle = "Dashed: 1:1. Red: OLS fit. Axes end at the 99.5th percentile; metrics use all pairs.") +
    theme_tp()
}

## Is the log ratio a sensible response (shape, tails)?
plot_logratio_hist <- function(d) {
  lim <- stats::quantile(d$y, c(0.005, 0.995), names = FALSE)
  ggplot2::ggplot(d, ggplot2::aes(y)) +
    ggplot2::geom_histogram(bins = 120, fill = "grey45") +
    ggplot2::geom_vline(xintercept = 0, linetype = 2) +
    ggplot2::geom_vline(xintercept = stats::median(d$y), colour = "firebrick") +
    ggplot2::scale_x_continuous(sec.axis = ggplot2::sec_axis(~ 100 * (exp(.) - 1), name = "TEMPO / Pandora - 1 (%)")) +
    ggplot2::coord_cartesian(xlim = lim) +
    ggplot2::labs(x = "log(TEMPO / Pandora)", y = "Pairs", title = "Distribution of the model response",
                  subtitle = sprintf("Red: median (%.1f%%). Dashed: perfect agreement. Central 99%% shown.", to_pct(stats::median(d$y)))) +
    theme_tp()
}

## Which sites read high or low before any modelling?
plot_site_boxes <- function(d, screening = NULL) {
  bs <- box_stats(to_pct(d$y), d$site)
  bs <- bs[order(bs$q50), , drop = FALSE]
  bs$group <- factor(bs$group, levels = bs$group)
  bs$status <- if (!is.null(screening)) screening$status[match(as.character(bs$group), screening$site)] else "not assessed"
  bs$status[is.na(bs$status)] <- "not assessed"
  ggplot2::ggplot(bs, ggplot2::aes(x = group, fill = status)) +
    ggplot2::geom_hline(yintercept = 0, linetype = 2) +
    ggplot2::geom_boxplot(ggplot2::aes(ymin = q05, lower = q25, middle = q50, upper = q75, ymax = q95),
                          stat = "identity", linewidth = 0.25) +
    ggplot2::scale_fill_manual(values = c("ok" = "grey80", "flagged" = "#fdae61",
                                          "insufficient data" = "#abd9e9", "not assessed" = "white"),
                               name = "Pandora DS/SS screening") +
    ggplot2::coord_flip() +
    ggplot2::labs(x = NULL, y = "TEMPO / Pandora - 1 (%)", title = "Raw ratio by site",
                  subtitle = "Box: 25-75%, whiskers: 5-95%, line: median. Sorted by median.") +
    theme_tp(9) + ggplot2::theme(axis.text.y = ggplot2::element_text(size = 6))
}

## Does the difference depend on the amount of NO2? (Bland-Altman)
plot_bland_altman <- function(x, units) {
  m <- (x$tempo + x$pandora) / 2 / units
  dd <- (x$tempo - x$pandora) / units
  keep <- is.finite(m) & is.finite(dd) & m > 0
  df <- data.frame(m = m[keep], dd = dd[keep])
  br <- unique(stats::quantile(df$m, seq(0, 1, 0.05), names = FALSE))
  bin <- cut(df$m, br, include.lowest = TRUE)
  med <- data.frame(m = as.numeric(tapply(df$m, bin, stats::median)), dd = as.numeric(tapply(df$dd, bin, stats::median)))
  mu <- mean(df$dd)
  s <- stats::sd(df$dd)
  ylim <- stats::quantile(df$dd, c(0.002, 0.998), names = FALSE)
  ggplot2::ggplot(df, ggplot2::aes(m, dd)) +
    ggplot2::geom_bin_2d(bins = 90) +
    ggplot2::scale_fill_viridis_c(trans = "log10", name = "Pairs") +
    ggplot2::geom_hline(yintercept = 0, colour = "grey30") +
    ggplot2::geom_hline(yintercept = mu, colour = "firebrick") +
    ggplot2::geom_hline(yintercept = mu + c(-1.96, 1.96) * s, colour = "firebrick", linetype = 2) +
    ggplot2::geom_line(data = med, colour = "orange", linewidth = 0.9) +
    ggplot2::scale_x_log10() +
    ggplot2::coord_cartesian(ylim = ylim) +
    ggplot2::labs(x = paste0("Mean of TEMPO and Pandora (", UNITS_LAB, ", log scale)"),
                  y = paste0("TEMPO - Pandora (", UNITS_LAB, ")"),
                  title = "Bland-Altman: difference vs magnitude",
                  subtitle = sprintf("Red: mean difference and 95%% limits of agreement. Orange: binned median. %d pairs with mean <= 0 not shown.", sum(!keep))) +
    theme_tp()
}

## One factor at a time: how does the bias change with each covariate?
plot_binned_bias <- function(bb, title) {
  ylim <- range(c(bb$q25, bb$q75, bb$MBP), na.rm = TRUE)
  ggplot2::ggplot(bb, ggplot2::aes(x = x_mid)) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey50") +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = q25, ymax = q75), fill = "grey75", alpha = 0.6) +
    ggplot2::geom_line(ggplot2::aes(y = q50, colour = "median pair-wise % difference")) +
    ggplot2::geom_line(ggplot2::aes(y = MBP, colour = "MBP of the bin"), linetype = 2) +
    ggplot2::geom_point(ggplot2::aes(y = MBP, colour = "MBP of the bin"), size = 1.4) +
    ggplot2::scale_colour_manual(values = c("median pair-wise % difference" = "black", "MBP of the bin" = "firebrick"), name = NULL) +
    ggplot2::facet_wrap(~ label, scales = "free_x") +
    ggplot2::coord_cartesian(ylim = ylim) +
    ggplot2::labs(x = NULL, y = "TEMPO - Pandora (%)", title = title,
                  subtitle = "Decile bins, one covariate at a time (the approach of the JGR papers). Grey: interquartile range.\nThese curves mix correlated factors (SZA, hour, season); the GAM separates them.") +
    theme_tp()
}

## What values do the covariates take?
plot_covariate_hist <- function(d, cand) {
  long <- do.call(rbind, lapply(seq_len(nrow(cand)), function(i) {
    data.frame(label = cand$xlab[i], value = d[[cand$var[i]]], stringsAsFactors = FALSE)
  }))
  ggplot2::ggplot(long, ggplot2::aes(value)) +
    ggplot2::geom_histogram(bins = 50, fill = "steelblue4") +
    ggplot2::facet_wrap(~ label, scales = "free", labeller = ggplot2::label_wrap_gen(35)) +
    ggplot2::labs(x = NULL, y = "Pairs", title = "Distributions of the candidate covariates (analysis data)") +
    theme_tp(9)
}

## Which covariates move together (concurvity risk)?
plot_correlation <- function(d, vars, labels) {
  m <- stats::cor(d[, vars, drop = FALSE], method = "spearman", use = "pairwise.complete.obs")
  dimnames(m) <- list(labels, labels)
  long <- data.frame(a = rep(labels, times = length(labels)), b = rep(labels, each = length(labels)),
                     r = as.vector(m), stringsAsFactors = FALSE)
  long$a <- factor(long$a, levels = labels)
  long$b <- factor(long$b, levels = rev(labels))
  ggplot2::ggplot(long, ggplot2::aes(a, b, fill = r)) +
    ggplot2::geom_tile(colour = "white") +
    ggplot2::geom_text(ggplot2::aes(label = sprintf("%.2f", r)), size = 3) +
    ggplot2::scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", limits = c(-1, 1), name = "Spearman") +
    ggplot2::labs(x = NULL, y = NULL, title = "Rank correlation of covariates and response",
                  subtitle = "|r| > 0.7 means the GAM can only partly separate the two effects") +
    theme_tp(9) + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 40, hjust = 1))
}

## How does the bias evolve day by day across the network?
plot_daily_bias <- function(x) {
  x <- x[is.finite(x$pct_diff), , drop = FALSE]
  dd <- do.call(rbind, lapply(split(x, format(x$local_date)), function(s) {
    data.frame(date = s$local_date[1],
               q25 = stats::quantile(s$pct_diff, 0.25, names = FALSE),
               q50 = stats::median(s$pct_diff),
               q75 = stats::quantile(s$pct_diff, 0.75, names = FALSE),
               MBP = 100 * sum(s$tempo - s$pandora) / sum(s$pandora),
               n = nrow(s), n_sites = length(unique(s$site)))
  }))
  ylim <- stats::quantile(c(dd$q25, dd$q75), c(0.01, 0.99), names = FALSE, na.rm = TRUE)
  ggplot2::ggplot(dd, ggplot2::aes(date)) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey50") +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = q25, ymax = q75), fill = "grey75") +
    ggplot2::geom_line(ggplot2::aes(y = q50), linewidth = 0.5) +
    ggplot2::geom_point(ggplot2::aes(y = MBP, size = n_sites), colour = "firebrick", alpha = 0.5) +
    ggplot2::scale_size_area(max_size = 2.5, name = "Sites that day") +
    ggplot2::scale_x_date(date_breaks = "1 month", date_labels = "%b %Y") +
    ggplot2::coord_cartesian(ylim = ylim) +
    ggplot2::labs(x = NULL, y = "TEMPO - Pandora (%)", title = "Daily network-wide bias",
                  subtitle = "Black: median, grey: IQR of pair-wise % differences. Red: daily MBP. Shared day-to-day swings motivate s(day, re).") +
    theme_tp()
}

## Diurnal pattern by month (Ghahremanloo Fig. 5, split by season).
plot_diurnal_month <- function(x, min_n = 20L) {
  x <- x[x$pandora > 0, , drop = FALSE]
  x$hbin <- floor(x$hour)
  g <- split(x, paste(x$month, x$hbin))
  dd <- do.call(rbind, lapply(g, function(s) {
    data.frame(month = s$month[1], hour = s$hbin[1] + 0.5, n = nrow(s),
               MBP = 100 * sum(s$tempo - s$pandora) / sum(s$pandora), stringsAsFactors = FALSE)
  }))
  dd <- dd[dd$n >= min_n, , drop = FALSE]
  ggplot2::ggplot(dd, ggplot2::aes(hour, MBP, colour = month)) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey50") +
    ggplot2::geom_line() + ggplot2::geom_point(ggplot2::aes(size = n)) +
    ggplot2::scale_colour_viridis_d(name = NULL) +
    ggplot2::scale_size_area(max_size = 2.5, guide = "none") +
    ggplot2::labs(x = "Local solar hour", y = "MBP (%)", title = "Diurnal bias by month",
                  subtitle = sprintf("Hour bins with at least %d pairs", min_n)) +
    theme_tp()
}

## Which Pandora instruments are internally consistent?
plot_screening <- function(scr, cfg) {
  s <- scr[is.finite(scr$r2_ds_vs_ss) & is.finite(scr$bias_ss_vs_ds_pct), , drop = FALSE]
  ggplot2::ggplot(s, ggplot2::aes(r2_ds_vs_ss, bias_ss_vs_ds_pct, colour = status)) +
    ggplot2::annotate("rect", xmin = cfg$screen_min_r2, xmax = 1, ymin = -cfg$screen_max_bias_pct,
                      ymax = cfg$screen_max_bias_pct, fill = "grey92") +
    ggplot2::geom_point(ggplot2::aes(size = n_simultaneous)) +
    ggplot2::geom_text(data = s[s$status != "ok", , drop = FALSE], ggplot2::aes(label = site),
                       size = 2.6, vjust = -0.9, show.legend = FALSE) +
    ggplot2::scale_colour_manual(values = c("ok" = "grey30", "flagged" = "#d7301f", "insufficient data" = "#4393c3")) +
    ggplot2::scale_size_area(max_size = 4, name = "Simultaneous DS/SS") +
    ggplot2::labs(x = "R2 between direct-sun and sky-scan tropospheric NO2",
                  y = "Sky-scan minus direct-sun (%)",
                  title = "Pandora self-consistency screening (Rawat et al. 2026 style)",
                  subtitle = "Grey box: accepted region. Direct-sun tropospheric = direct-sun total minus TEMPO stratosphere.") +
    theme_tp()
}


## -----------------------------------------------------------------------------
## 7. Model fitting and forward selection
## -----------------------------------------------------------------------------

## -- Error models ------------------------------------------------------------
## Three models for the residual dependence of pairs from one site on one day:
##   "ar1"          : e_t = rho e_{t-1} + u_t            (model A, mgcv::bam)
##   "site_day"     : e_t = a_sd + u_t,  a_sd ~ N(0, tau2), u_t ~ N(0, sigma2)
##                    i.e. a random intercept for every site-day     (model B)
##   "site_day_ar1" : e_t = a_sd + u_t,  a_sd ~ N(0, tau2), u_t stationary AR1 with
##                    variance sigma2 and lag-1 correlation rho, ordered by scan time
##                    within the site-day: Cov(e_i, e_j) = sigma2 rho^|i-j| + tau2  (model C)
## An error specification `err` is a list: list(model = "ar1", rho = .),
## list(model = "site_day", sigma2 = ., tau2 = ., lambda = sigma2 / tau2, rho = 0) or
## list(model = "site_day_ar1", sigma2 = ., tau2 = ., rho = ., lambda = sigma2 / tau2).
## Numeric `rho` arguments are still accepted and mean an AR1 specification.

as_error_spec <- function(err = NULL, rho = 0) {
  if (is.list(err)) return(err)
  r <- if (is.numeric(err)) err else rho
  list(model = "ar1", rho = as.numeric(r %||% 0))
}

needs_error_refit <- function(err) {
  err$model %in% c("site_day", "site_day_ar1") || isTRUE((err$rho %||% 0) > 0)
}

## Model C helpers -------------------------------------------------------------
## Within a site-day of n pairs (in time order), Cov / sigma2 = V_n = R_n(rho) + psi J,
## R_n(rho)[i, j] = rho^|i - j|, psi = tau2 / sigma2. V_n depends only on n, so the
## Cholesky factors are computed once per group size.
site_day_ar1_V <- function(n, psi, rho) rho^abs(outer(seq_len(n), seq_len(n), "-")) + psi

## Groups (site-days) as time-ordered row indices, bundled by group size:
## list(sizes, idx = list of k_n x n matrices of row numbers, one row per site-day).
site_day_blocks <- function(group, time) {
  g <- as.character(group)
  gi <- match(g, unique(g))
  o <- order(gi, as.numeric(time))
  gio <- gi[o]
  n_g <- tabulate(gi)
  pos <- stats::ave(seq_along(gio), gio, FUN = seq_along)
  sizes <- sort(unique(n_g))
  idx <- lapply(sizes, function(n) {
    gs <- which(n_g == n)
    sel <- n_g[gio] == n
    m <- matrix(NA_integer_, length(gs), n)
    m[cbind(match(gio[sel], gs), pos[sel])] <- o[sel]
    m
  })
  list(sizes = sizes, idx = idx)
}

## Exact whitening for model C: returns list(apply = function(M), logdet) where apply()
## multiplies each site-day block (time order) by U_n^{-T}, U_n = chol(V_n), so the
## transformed errors are iid N(0, sigma2); logdet = -sum log det(V_n) over site-days
## (the Jacobian term used by model_aic(), as for model B).
site_day_ar1_whitener <- function(group, time, psi, rho) {
  B <- site_day_blocks(group, time)
  W <- lapply(B$sizes, function(n) {
    U <- chol(site_day_ar1_V(n, psi, rho))
    list(W = backsolve(U, diag(n), transpose = TRUE), ld = 2 * sum(log(diag(U))))
  })
  logdet <- -sum(vapply(seq_along(B$sizes), function(k) nrow(B$idx[[k]]) * W[[k]]$ld, numeric(1)))
  apply_w <- function(M) {
    vec <- !is.matrix(M)
    if (vec) M <- matrix(M, ncol = 1)
    out <- M
    for (k in seq_along(B$sizes)) {
      n <- B$sizes[k]; I <- B$idx[[k]]; Wk <- W[[k]]$W
      for (j in seq_len(n)) {
        acc <- 0
        for (l in seq_len(j)) {                       # Wk is lower triangular
          if (Wk[j, l] != 0) acc <- acc + Wk[j, l] * M[I[, l], , drop = FALSE]
        }
        out[I[, j], ] <- acc
      }
    }
    if (vec) out[, 1] else out
  }
  list(apply = apply_w, logdet = logdet)
}

## Profile maximum likelihood of (sigma2, tau2, rho) from residuals, for model C.
## For fixed (psi, rho) sigma2 has a closed form, so only psi = tau2/sigma2 and rho are
## optimised (L-BFGS-B; rho in [0, rho_max], psi >= 1e-6).
site_day_ar1_estimate <- function(resid, group, time, rho_max = 0.9, start = c(psi = 0.3, rho = 0.2)) {
  ok <- is.finite(resid)
  B <- site_day_blocks(group[ok], time[ok])
  r <- resid[ok]
  R <- lapply(B$idx, function(I) matrix(r[I], nrow(I)))
  N <- sum(ok)
  parts <- function(psi, rho) {
    q <- 0; ld <- 0
    for (k in seq_along(B$sizes)) {
      U <- chol(site_day_ar1_V(B$sizes[k], psi, rho))
      Z <- backsolve(U, t(R[[k]]), transpose = TRUE)
      q <- q + sum(Z^2); ld <- ld + nrow(R[[k]]) * 2 * sum(log(diag(U)))
    }
    c(q = q, ld = ld)
  }
  nll <- function(par) { pr <- parts(exp(par[1]), par[2]); 0.5 * (N * log(pr[["q"]] / N) + pr[["ld"]]) }
  opt <- stats::optim(c(log(max(start[["psi"]], 1e-4)), min(max(start[["rho"]], 0), rho_max)), nll,
                      method = "L-BFGS-B", lower = c(log(1e-6), 0), upper = c(log(100), rho_max))
  psi <- exp(opt$par[1]); rho <- opt$par[2]
  sigma2 <- parts(psi, rho)[["q"]] / N
  tau2 <- if (psi > 1.01e-6) psi * sigma2 else 0
  c(sigma2 = sigma2, tau2 = tau2, rho = rho, icc = tau2 / (tau2 + sigma2), loglik = -opt$value - 0.5 * N * (log(2 * pi) + 1),
    converged = as.numeric(opt$convergence == 0))
}

## One-way random-effects ANOVA of residuals by site-day (unbalanced groups;
## Searle, Casella & McCulloch 1992, sec. 3.5). Returns the within-group
## variance sigma2, the between-group variance tau2 (truncated at 0) and the
## intra-class correlation.
site_day_anova <- function(resid, group) {
  ok <- is.finite(resid)
  r <- resid[ok]
  g <- as.character(group)[ok]
  gi <- match(g, unique(g))
  n_g <- tabulate(gi)
  n <- length(r)
  k <- length(n_g)
  rbar <- rowsum(r, gi, reorder = FALSE)[, 1] / n_g
  sigma2 <- sum((r - rbar[gi])^2) / (n - k)
  msb <- sum(n_g * (rbar - mean(r))^2) / (k - 1)
  n0 <- (n - sum(n_g^2) / n) / (k - 1)
  tau2 <- max(0, (msb - sigma2) / n0)
  c(sigma2 = sigma2, tau2 = tau2, icc = tau2 / (tau2 + sigma2), n_groups = k, n = n)
}

## Estimate the error specification of cfg$error_model from a fitted model.
estimate_error <- function(fit, data, cfg, response = "y") {
  if (identical(cfg$error_model %||% "ar1", "site_day_ar1")) {
    r <- data[[response]] - predict_eta(fit, data)
    a0 <- site_day_anova(r, data$site_day)                       # starting values
    a <- site_day_ar1_estimate(r, data$site_day, data$tempo_time, rho_max = cfg$rho_max %||% 0.9,
                               start = c(psi = max(a0[["tau2"]] / a0[["sigma2"]], 1e-3), rho = 0.2))
    lam <- if (a[["tau2"]] > 0) a[["sigma2"]] / a[["tau2"]] else Inf
    return(list(model = "site_day_ar1", sigma2 = a[["sigma2"]], tau2 = a[["tau2"]], rho = a[["rho"]],
                lambda = lam, icc = a[["icc"]]))
  }
  if (identical(cfg$error_model %||% "ar1", "site_day")) {
    r <- data[[response]] - predict_eta(fit, data)
    a <- site_day_anova(r, data$site_day)
    lam <- if (a[["tau2"]] > 0) a[["sigma2"]] / a[["tau2"]] else Inf
    return(list(model = "site_day", sigma2 = a[["sigma2"]], tau2 = a[["tau2"]], lambda = lam,
                icc = a[["icc"]], rho = 0))
  }
  list(model = "ar1", rho = estimate_rho(fit, data, cfg, response))
}

## Site-day random intercept by exact quasi-demeaning (feasible GLS):
## for a site-day with n pairs, Sigma = sigma2 I + tau2 J and
## Sigma^{-1/2} is proportional to I - theta/n J, theta = 1 - sqrt(lambda / (n + lambda)).
## Applying it to the response and to every column of the model matrix turns
## the problem into independent errors (Fuller & Battese 1974). The smooths and
## their penalties are unchanged, so mgcv's REML applies directly
## (gam(fit = FALSE) -> transform -> gam(G = G)). Coefficients keep their usual
## meaning, so predictions use the original covariates.
fit_site_day_cs <- function(fml, data, cfg, err, knots) {
  nth <- as.integer(cfg$gam_nthreads %||% 1L)
  n <- nrow(data)
  response <- as.character(fml[[2]])
  gi <- match(as.character(data$site_day), unique(as.character(data$site_day)))
  n_g <- tabulate(gi)
  lam <- err$lambda
  if (identical(err$model, "site_day_ar1")) {
    ## model C: Cholesky whitening of each site-day (time order)
    wh <- site_day_ar1_whitener(data$site_day, data$tempo_time,
                                psi = if (is.finite(lam)) 1 / lam else 0, rho = err$rho %||% 0)
    demean <- wh$apply
    logdet <- wh$logdet
  } else {
    theta <- if (is.finite(lam)) 1 - sqrt(lam / (n_g + lam)) else rep(0, length(n_g))
    th <- theta[gi]
    demean <- function(M) {
      if (is.matrix(M)) M - th * (rowsum(M, gi, reorder = FALSE) / n_g)[gi, , drop = FALSE]
      else M - th * (rowsum(M, gi, reorder = FALSE)[, 1] / n_g)[gi]
    }
    logdet <- if (is.finite(lam)) sum(log(lam / (n_g + lam))) else 0
  }
  
  ## Fast route: bam with the whole model matrix in one block (chunk.size > n),
  ## so bam uses the transformed G$X instead of rebuilding X from the data.
  ## The result is accepted only if the coefficients solve the penalized
  ## least-squares equations of the transformed data (pls_solution_ok).
  fit <- NULL
  engine <- "bam (fREML) on transformed data"
  if (!identical(cfg$site_day_engine %||% "bam", "gam")) {
    cs <- max(10000L, n + 1L)
    fit <- tryCatch({
      G <- mgcv::bam(fml, data = data, knots = knots, method = "fREML", chunk.size = cs,
                     discrete = FALSE, nthreads = nth, fit = FALSE)
      if (!is.matrix(G$X) || nrow(G$X) != n) stop("bam did not return the full model matrix")
      G$X <- demean(G$X)
      G$y <- demean(G$y)
      if (!is.null(G$mf) && response %in% names(G$mf)) G$mf[[response]] <- G$y
      Xs <- G$X
      ys <- G$y
      f <- mgcv::bam(G = G, method = "fREML", chunk.size = cs, nthreads = nth)
      if (!pls_solution_ok(f, Xs, ys)) stop("bam result does not solve the transformed problem")
      ## bam rebuilds fitted values from the UNtransformed model matrix, so deviance(f) mixes
      ## transformed y with untransformed fits. Keep the true transformed RSS for model_aic().
      f$rss_transformed <- sum((ys - drop(Xs %*% stats::coef(f)))^2)
      f
    }, error = function(e) {
      if (!isTRUE(getOption("tp.siteday.fallback.logged"))) {
        log_msg("  NOTE: fast bam route for the ", err$model, " model not usable (", conditionMessage(e),
                "); using the exact but slow gam route")
        options(tp.siteday.fallback.logged = TRUE)
      }
      NULL
    })
  }
  
  ## Exact fallback: gam(fit = FALSE) -> transform -> gam(G = G)
  if (is.null(fit)) {
    engine <- "gam (REML) on transformed data"
    G <- mgcv::gam(fml, data = data, knots = knots, method = "REML", fit = FALSE,
                   control = mgcv::gam.control(nthreads = nth))
    if (nrow(G$X) != n) stop("fit_site_day_cs(): rows were dropped while building the model matrix")
    G$X <- demean(G$X)
    G$y <- demean(G$y)
    fit <- mgcv::gam(G = G, method = "REML", control = mgcv::gam.control(nthreads = nth))
    fit$rss_transformed <- sum((G$y - drop(G$X %*% stats::coef(fit)))^2)
    rm(G)
  }
  fit$error_structure <- c(err, list(logdet = logdet, tau2_scaled = if (is.finite(lam)) fit$sig2 / lam else 0,
                                      engine = engine))
  fit
}

## TRUE if coefficients b of `fit` solve the penalized least-squares problem
## (X'X + S) b = X'y for the given X, y and the fitted smoothing parameters,
## S = sum_j sp_j S_j. Guards the bam route of fit_site_day_cs().
pls_solution_ok <- function(fit, X, y, tol = 1e-6) {
  b <- stats::coef(fit)
  if (length(b) != ncol(X)) return(FALSE)
  S <- matrix(0, length(b), length(b))
  k <- 0L
  for (sm in fit$smooth) {
    idx <- sm$first.para:sm$last.para
    for (Sj in sm$S) {
      k <- k + 1L
      if (k > length(fit$sp)) return(FALSE)
      S[idx, idx] <- S[idx, idx] + fit$sp[k] * Sj
    }
  }
  if (k != length(fit$sp)) return(FALSE)
  g <- crossprod(X, y - X %*% b) - S %*% b
  max(abs(g)) <= tol * max(1, max(abs(crossprod(X, y))))
}

## Exact AIC on the scale of the untransformed data. For the site-day models
## the transformed-data AIC is corrected by the Jacobian and the extra variance
## parameters (tau2; tau2 and rho for model C); within one forward selection the
## correction is a constant, so AIC differences are unaffected.
## FIX (Dec 2026): stats::AIC() of a bam fit on transformed data used a deviance
## that mixed transformed y with untransformed fitted values; the transformed RSS
## stored by fit_site_day_cs() is now used instead (affects model B's AIC values).
model_aic <- function(fit) {
  es <- fit$error_structure
  a <- stats::AIC(fit)
  ## Gaussian AIC depends on the residual sum of squares only through n log(RSS); replace
  ## mgcv's deviance by the true transformed RSS when the fit stored it (site-day models).
  if (is.list(es) && es$model %in% c("site_day", "site_day_ar1") && is.finite(fit$rss_transformed %||% NA_real_)) {
    a <- a + length(fit$y) * (log(fit$rss_transformed) - log(stats::deviance(fit)))
  }
  if (is.list(es) && identical(es$model, "site_day")) a <- a - es$logdet + 2       # + tau2
  if (is.list(es) && identical(es$model, "site_day_ar1")) a <- a - es$logdet + 4   # + tau2, rho
  a
}

fit_model <- function(terms, data, cfg, response = "y", family = stats::gaussian(), rho = 0, err = NULL) {
  fml <- stats::as.formula(paste(response, "~", paste(terms, collapse = " + ")), env = globalenv())
  data <- droplevels(data)
  kn <- list(dow = c(0.5, 7.5))        # Sunday (7) joins Monday (1)
  err <- as_error_spec(err, rho)
  if (err$model %in% c("site_day", "site_day_ar1")) {
    if (!identical(family$family, "gaussian") || !identical(family$link, "identity")) {
      stop("the site-day error model needs a Gaussian identity-link family", call. = FALSE)
    }
    return(fit_site_day_cs(fml, data, cfg, err, kn))
  }
  rho <- err$rho
  if (rho > 0) {
    ## AR1 within each site-day: rows must be in time order within series.
    data <- data[order(data$site_day, data$tempo_time), , drop = FALSE]
    ## AUDIT FIX [Mo2] bam's AR1 assumes equal spacing; a long gap (cloud-
    ## filtered hours) starts a new series instead of being treated as lag 1.
    gap <- c(Inf, diff(as.numeric(data$tempo_time)) / 60)
    data$.ar_start <- !duplicated(as.character(data$site_day)) |
      (is.finite(gap) & gap > (cfg$ar_max_gap_min %||% Inf))
    .ar_start <- data$.ar_start        # also visible if bam evaluates it here
    f <- mgcv::bam(fml, data = data, family = family, method = "fREML", knots = kn,
                   discrete = isTRUE(cfg$discrete), nthreads = cfg$nthreads,
                   rho = rho, AR.start = .ar_start)
  } else {
    f <- mgcv::bam(fml, data = data, family = family, method = "fREML", knots = kn,
                   discrete = isTRUE(cfg$discrete), nthreads = cfg$nthreads)
  }
  f$error_structure <- list(model = "ar1", rho = rho)
  f
}

smooth_labels <- function(fit) vapply(fit$smooth, function(s) s$label, character(1))

model_intercept <- function(fit) {
  b <- stats::coef(fit)
  if (fit$nsdf != 1L || names(b)[1] != "(Intercept)") stop("Model must have an intercept and no other parametric terms.")
  unname(b[1])
}

## Covariance of the coefficients: unconditional on smoothing parameters when
## available (as in Pearce), otherwise the Bayesian posterior Vp.
model_vcov <- function(fit) {
  if (!is.null(fit$Vc) && all(dim(fit$Vc) == dim(fit$Vp))) fit$Vc else fit$Vp
}
## AUDIT FIX [Mo5] report which covariance was actually used (bam fits may
## lack Vc, in which case intervals are conditional on smoothing parameters).
vcov_source <- function(fit) {
  if (!is.null(fit$Vc) && all(dim(fit$Vc) == dim(fit$Vp))) "Vc (smoothing-parameter uncertainty corrected)"
  else "Vp (conditional on estimated smoothing parameters)"
}

## AUDIT FIX [Mo4] AR1-whitened residuals (mgcv convention): the first element
## of each series is unchanged, later ones are (r_t - rho r_{t-1}) / sqrt(1 - rho^2).
## Their lag-1 autocorrelation should be near 0 if the AR1 model is adequate.
## For the site-day model the whitening is the quasi-demeaning used in fitting;
## whitened residuals are then independent if the model is right.
ar_whitened_residuals <- function(fit, data, cfg) {
  es <- fit$error_structure
  if (is.list(es) && identical(es$model, "site_day_ar1")) {
    r <- data$y - predict_eta(fit, data)
    lam <- es$lambda
    wh <- site_day_ar1_whitener(data$site_day, data$tempo_time,
                                psi = if (is.finite(lam)) 1 / lam else 0, rho = es$rho %||% 0)
    return(wh$apply(r))
  }
  if (is.list(es) && identical(es$model, "site_day")) {
    r <- data$y - predict_eta(fit, data)
    gi <- match(as.character(data$site_day), unique(as.character(data$site_day)))
    n_g <- tabulate(gi)
    theta <- if (is.finite(es$lambda)) 1 - sqrt(es$lambda / (n_g + es$lambda)) else rep(0, length(n_g))
    return(r - theta[gi] * (rowsum(r, gi, reorder = FALSE)[, 1] / n_g)[gi])
  }
  rho <- fit$AR1.rho %||% 0
  o <- order(as.character(data$site_day), data$tempo_time)
  r <- (data$y - predict_eta(fit, data))[o]
  g <- as.character(data$site_day)[o]
  start <- c(TRUE, g[-1] != g[-length(g)])
  gap <- c(Inf, diff(as.numeric(data$tempo_time)[o]) / 60)
  start <- start | (is.finite(gap) & gap > (cfg$ar_max_gap_min %||% Inf))
  w <- r
  if (rho > 0) {
    prev <- c(NA_real_, r[-length(r)])
    w[!start] <- (r[!start] - rho * prev[!start]) / sqrt(1 - rho^2)
  }
  out <- rep(NA_real_, length(r))
  out[o] <- w
  out
}

## AUDIT FIX [M2] Retransformation factor S, estimated on the TRAINING data
## for the same random-effect set used at prediction; corrected = T / (exp(eta) * S).
smear_factor <- function(fit, train, include, cfg) {
  mode <- cfg$retransform %||% "none"
  if (identical(mode, "none") || is.null(train)) return(1)
  eta <- predict_eta(fit, train, include = include)
  switch(mode,
         smearing = mean(exp(train$y - eta)),                       # mean ratio = 1
         mbp      = sum(train$tempo / exp(eta)) / sum(train$pandora), # ratio of sums = 1
         stop("cfg$retransform must be 'none', 'smearing' or 'mbp'", call. = FALSE))
}

## Contribution of every smooth to the linear predictor for `data`.
## Random effects are looked up by level; unseen levels contribute 0.
term_contributions <- function(fit, data) {
  b <- stats::coef(fit)
  out <- list()
  for (sm in fit$smooth) {
    idx <- sm$first.para:sm$last.para
    if (inherits(sm, "random.effect") && length(sm$term) == 1L && is.factor(fit$model[[sm$term]])) {
      lev <- levels(fit$model[[sm$term]])
      if (length(lev) != length(idx)) stop("Random-effect coefficients do not match levels for ", sm$label)
      pos <- match(as.character(data[[sm$term]]), lev)
      val <- unname(b[idx][pos])
      val[is.na(pos)] <- 0
      out[[sm$label]] <- val
    } else {
      out[[sm$label]] <- drop(mgcv::PredictMat(sm, data) %*% b[idx])
    }
  }
  as.data.frame(out, check.names = FALSE)
}

## Linear predictor. `include` selects which random effects are used
## ("site", "day"); weekly and all other smooths are always included.
predict_eta <- function(fit, data, include = c("site", "day"), comps = NULL) {
  comps <- comps %||% term_contributions(fit, data)
  drop_labs <- RE_LABELS[setdiff(names(RE_LABELS), include)]
  keep <- setdiff(names(comps), drop_labs)
  model_intercept(fit) + rowSums(comps[, keep, drop = FALSE])
}

## Lag-1 autocorrelation of residuals between consecutive pairs of a site-day.
lag1_within_site_day <- function(resid, site_day, time, max_gap_min = Inf) {
  o <- order(as.character(site_day), time)
  r <- resid[o]
  g <- as.character(site_day)[o]
  same <- g[-1] == g[-length(g)]
  dt <- diff(as.numeric(time)[o]) / 60                       # AUDIT FIX [Mo2]
  same <- same & (!is.finite(dt) | dt <= max_gap_min)
  if (sum(same) < 10) return(c(rho = NA_real_, n_pairs = sum(same)))
  c(rho = stats::cor(r[-1][same], r[-length(r)][same]), n_pairs = sum(same))
}

## AUDIT FIX [M1] response argument, so rho is estimated for the response
## actually modelled (the difference model used the log-ratio rho before).
estimate_rho <- function(fit, data, cfg, response = "y") {
  if (!isTRUE(cfg$use_ar1)) return(0)
  r <- data[[response]] - predict_eta(fit, data, include = c("site", "day"))
  rho <- lag1_within_site_day(r, data$site_day, data$tempo_time, cfg$ar_max_gap_min %||% Inf)[["rho"]]
  if (!is.finite(rho)) return(0)
  min(max(rho, 0), cfg$rho_max)
}

## Fit fixed terms with the error model of cfg$error_model, its parameters
## estimated from these data. The site-day model is iterated
## cfg$site_day_iterations times (residuals -> variance components -> refit).
## Returns list(fit, err).
fit_with_error <- function(terms, data, cfg, response = "y") {
  f0 <- fit_model(terms, data, cfg, response)
  if (!(cfg$error_model %||% "ar1") %in% c("site_day", "site_day_ar1") && !isTRUE(cfg$use_ar1)) {
    return(list(fit = f0, err = as_error_spec(0)))
  }
  err <- estimate_error(f0, data, cfg, response)
  if (!needs_error_refit(err)) return(list(fit = f0, err = err))
  fit <- fit_model(terms, data, cfg, response, err = err)
  n_iter <- if (err$model %in% c("site_day", "site_day_ar1")) max(1L, as.integer(cfg$site_day_iterations %||% 2L)) else 1L
  for (it in seq_len(n_iter - 1L)) {
    err <- estimate_error(fit, data, cfg, response)
    fit <- fit_model(terms, data, cfg, response, err = err)
  }
  list(fit = fit, err = err)
}

## Backwards-compatible name: returns the fit only.
fit_with_ar <- function(terms, data, cfg, response = "y") fit_with_error(terms, data, cfg, response)$fit

## Greedy forward selection on AIC (Pearce section 3.2). All candidates are
## compared on the same rows with the same rho, so AICs are comparable.
forward_select <- function(data, cfg, verbose = FALSE) {
  data <- droplevels(data)
  cand <- active_candidates(cfg)$name
  terms <- base_terms(cfg)
  ## the error parameters (AR1 rho, or site-day lambda) are estimated on the
  ## base model and then held fixed, so all candidate AICs are comparable
  fb <- fit_with_error(terms, data, cfg)
  fit_base <- fb$fit
  err <- fb$err
  rho <- err$rho %||% 0
  cur_fit <- fit_base
  cur_aic <- model_aic(fit_base)
  selected <- character(0)
  path <- data.frame(step = 0L, added = "(base model)", aic = cur_aic, delta_aic = NA_real_,
                     stringsAsFactors = FALSE)
  trace <- data.frame(step = integer(0), candidate = character(0), aic = numeric(0),
                      delta_aic = numeric(0), stringsAsFactors = FALSE)
  step <- 0L
  repeat {
    remaining <- setdiff(cand, selected)
    if (isTRUE(cfg$allow_interaction) && all(c("sza", "cloud") %in% selected) && !("sza:cloud" %in% selected)) {
      remaining <- c(remaining, "sza:cloud")
    }
    if (!length(remaining)) break
    step <- step + 1L
    best_fit <- NULL
    best_aic <- Inf
    best_name <- NA_character_
    aics <- numeric(length(remaining))
    for (k in seq_along(remaining)) {
      f <- tryCatch(fit_model(c(terms, cand_term(cfg, remaining[k])), data, cfg, err = err),
                    error = function(e) {
                      if (verbose) log_msg("    fit failed for ", remaining[k], ": ", conditionMessage(e))
                      NULL
                    })
      aics[k] <- if (is.null(f)) NA_real_ else model_aic(f)
      if (is.finite(aics[k]) && aics[k] < best_aic) {
        best_aic <- aics[k]
        best_fit <- f
        best_name <- remaining[k]
      }
      rm(f)
    }
    trace <- rbind(trace, data.frame(step = step, candidate = remaining, aic = aics,
                                     delta_aic = aics - cur_aic, stringsAsFactors = FALSE))
    if (is.null(best_fit) || (cur_aic - best_aic) < cfg$aic_min_gain) break
    path <- rbind(path, data.frame(step = step, added = best_name, aic = best_aic,
                                   delta_aic = best_aic - cur_aic, stringsAsFactors = FALSE))
    if (verbose) log_msg(sprintf("    step %d: + %s (dAIC = %.1f)", step, best_name, best_aic - cur_aic))
    selected <- c(selected, best_name)
    terms <- c(terms, cand_term(cfg, best_name))
    cur_fit <- best_fit
    cur_aic <- best_aic
  }
  list(selected = selected, terms = terms, fit = cur_fit, fit_base = fit_base, rho = rho, err = err,
       path = path, trace = trace)
}


## -----------------------------------------------------------------------------
## 8. Results from a fit
## -----------------------------------------------------------------------------

model_summary <- function(fit, data, label) {
  eta <- predict_eta(fit, data)
  r <- data$y - eta
  data.frame(model = label, n = nrow(data), aic = model_aic(fit),
             r2 = 1 - stats::var(r) / stats::var(data$y),
             dev_expl = 1 - fit$deviance / fit$null.deviance,
             edf_total = sum(fit$edf), resid_sd = stats::sd(r),
             rho_ar1 = fit$AR1.rho %||% fit$error_structure$rho %||% 0, stringsAsFactors = FALSE)
}

## Pearce-style term table (edf, F, p) from summary.gam.
term_table <- function(fit) {
  s <- summary(fit)
  st <- as.data.frame(s$s.table)
  st$term <- rownames(s$s.table)
  rownames(st) <- NULL
  st[, c("term", setdiff(names(st), "term"))]
}

## How much each selected term matters: refit without it.
drop_one_table <- function(terms, selected, data, cfg, err) {
  err <- as_error_spec(err)
  full <- fit_model(terms, data, cfg, err = err)
  aic_full <- model_aic(full)
  de_full <- 1 - full$deviance / full$null.deviance
  rows <- lapply(selected, function(nm) {
    t_drop <- setdiff(terms, cand_term(cfg, nm))
    ## AUDIT FIX [Mi4] keep the hierarchy: no ti(sza, cloud) without both mains
    if (nm %in% c("sza", "cloud")) t_drop <- setdiff(t_drop, cfg$interaction_term)
    f <- fit_model(t_drop, data, cfg, err = err)
    data.frame(term = nm, delta_aic_if_dropped = model_aic(f) - aic_full,
               delta_dev_expl_pct = 100 * (de_full - (1 - f$deviance / f$null.deviance)),
               stringsAsFactors = FALSE)
  })
  do.call(rbind, rows)
}

## Effect curves on fixed grids: est (log scale), CI, and % effect.
## AUDIT FIX [Mo6] critical value for a simultaneous band over the grid
## (posterior simulation, Ruppert, Wand & Carroll 2003, ch. 6.5).
simultaneous_crit <- function(X, Vs, se, cfg) {
  ok <- se > 0
  if (!any(ok)) return(NA_real_)
  nsim <- as.integer(cfg$n_sim_simultaneous %||% 5000L)
  sims <- with_seed(cfg$seed, mgcv::rmvn(nsim, rep(0, ncol(Vs)), Vs))
  sims <- matrix(sims, nrow = nsim)              # rmvn returns a vector when ncol(Vs) == 1
  dev <- abs(X[ok, , drop = FALSE] %*% t(sims)) / se[ok]
  stats::quantile(apply(dev, 2, max), cfg$ci_level, names = FALSE)
}

compute_effects <- function(fit, grids, specs, cfg, scale = c("log", "identity"), simultaneous = TRUE) {
  scale <- match.arg(scale)
  b <- stats::coef(fit)
  V <- model_vcov(fit)
  z <- stats::qnorm(1 - (1 - cfg$ci_level) / 2)
  labs <- smooth_labels(fit)
  out <- list()
  for (i in seq_len(nrow(specs))) {
    j <- match(specs$label[i], labs)
    if (is.na(j)) next
    sm <- fit$smooth[[j]]
    g <- grids[[specs$name[i]]]
    nd <- stats::setNames(data.frame(g), specs$var[i])
    X <- mgcv::PredictMat(sm, nd)
    idx <- sm$first.para:sm$last.para
    est <- drop(X %*% b[idx])
    se <- sqrt(pmax(rowSums((X %*% V[idx, idx, drop = FALSE]) * X), 0))
    zs <- if (simultaneous) simultaneous_crit(X, V[idx, idx, drop = FALSE], se, cfg) else NA_real_
    out[[length(out) + 1]] <- data.frame(name = specs$name[i], label = specs$label[i], xlab = specs$xlab[i],
                                         point = seq_along(g), x = g, est = est, se = se,
                                         lo = est - z * se, hi = est + z * se,
                                         lo_sim = est - zs * se, hi_sim = est + zs * se,
                                         stringsAsFactors = FALSE)
  }
  res <- do.call(rbind, out)
  if (is.null(res)) return(NULL)
  f <- if (scale == "log") to_pct else identity
  res$effect <- f(res$est)
  res$effect_lo <- f(res$lo)
  res$effect_hi <- f(res$hi)
  res$effect_lo_sim <- f(res$lo_sim)
  res$effect_hi_sim <- f(res$hi_sim)
  res
}

## AUDIT FIX [Mo7] Re-centre bootstrap curves on the MAIN data distribution.
## mgcv centres each smooth on its own fitting data, which differs in every
## replicate; without re-centring, band width partly reflects that shift.
recentre_effects <- function(eff, fit, specs, ref) {
  if (is.null(eff) || is.null(ref)) return(eff)
  b <- stats::coef(fit)
  labs <- smooth_labels(fit)
  for (nm in unique(eff$name)) {
    i <- match(nm, specs$name)
    j <- match(specs$label[i], labs)
    if (is.na(j) || !(specs$var[i] %in% names(ref))) next
    sm <- fit$smooth[[j]]
    nd <- stats::setNames(data.frame(ref[[specs$var[i]]]), specs$var[i])
    off <- mean(drop(mgcv::PredictMat(sm, nd) %*% b[sm$first.para:sm$last.para]))
    k <- eff$name == nm
    eff$est[k] <- eff$est[k] - off
    eff$effect[k] <- to_pct(eff$est[k])
  }
  eff
}

## Binned partial residuals (term + residual), shown as points under the curve.
partial_bins <- function(fit, data, specs, cfg, scale = c("log", "identity"), response = "y") {
  scale <- match.arg(scale)
  comps <- term_contributions(fit, data)
  res <- data[[response]] - (model_intercept(fit) + rowSums(comps))
  out <- list()
  for (i in seq_len(nrow(specs))) {
    lab <- specs$label[i]
    if (!(lab %in% names(comps))) next
    v <- data[[specs$var[i]]]
    pr <- comps[[lab]] + res
    br <- unique(stats::quantile(v, seq(0, 1, length.out = cfg$n_bins_partial + 1), names = FALSE))
    if (length(br) < 3) next
    bin <- cut(v, br, include.lowest = TRUE)
    df <- data.frame(name = specs$name[i], xlab = specs$xlab[i],
                     x = as.numeric(tapply(v, bin, mean)), est = as.numeric(tapply(pr, bin, mean)),
                     n = as.integer(tapply(pr, bin, length)), stringsAsFactors = FALSE)
    out[[length(out) + 1]] <- df[is.finite(df$x), , drop = FALSE]
  }
  r <- do.call(rbind, out)
  if (is.null(r)) return(NULL)
  r$effect <- if (scale == "log") to_pct(r$est) else r$est
  r
}

rug_data <- function(d, specs, names_keep, n_max = 1500L, seed = 1L) {
  with_seed(seed, {
    take <- sample.int(nrow(d), min(nrow(d), n_max))
    s <- specs[specs$name %in% names_keep, , drop = FALSE]
    do.call(rbind, lapply(seq_len(nrow(s)), function(i) {
      data.frame(xlab = s$xlab[i], x = d[[s$var[i]]][take], stringsAsFactors = FALSE)
    }))
  })
}

## Largest negative and positive effect of each term inside the grid.
effect_ranges <- function(eff) {
  do.call(rbind, lapply(split(eff, eff$name), function(e) {
    i_min <- which.min(e$effect)
    i_max <- which.max(e$effect)
    data.frame(name = e$name[1], xlab = e$xlab[1],
               min_effect = e$effect[i_min], x_at_min = e$x[i_min],
               max_effect = e$effect[i_max], x_at_max = e$x[i_max],
               range = e$effect[i_max] - e$effect[i_min], stringsAsFactors = FALSE)
  }))
}

## Joint SZA x cloud effect: s(sza) + s(cloud) + ti(sza, cloud).
compute_surface <- function(fit, d, cfg, n = 40) {
  labs <- intersect(c("s(sza)", "s(cloud)", cfg$interaction_label), smooth_labels(fit))
  if (!(cfg$interaction_label %in% labs)) return(NULL)
  qs <- stats::quantile(d$sza, cfg$grid_probs, names = FALSE)
  qc <- stats::quantile(d$cloud, cfg$grid_probs, names = FALSE)
  g <- expand.grid(sza = seq(qs[1], qs[2], length.out = n), cloud = seq(qc[1], qc[2], length.out = n))
  b <- stats::coef(fit)
  est <- rep(0, nrow(g))
  for (lab in labs) {
    sm <- fit$smooth[[match(lab, smooth_labels(fit))]]
    est <- est + drop(mgcv::PredictMat(sm, g) %*% b[sm$first.para:sm$last.para])
  }
  g$effect <- to_pct(est)
  g
}

## Site offsets: random-effect estimates with standard errors.
site_effects <- function(fit, cfg) {
  sm <- fit$smooth[[match("s(site)", smooth_labels(fit))]]
  idx <- sm$first.para:sm$last.para
  b <- stats::coef(fit)[idx]
  se <- sqrt(diag(model_vcov(fit))[idx])
  z <- stats::qnorm(1 - (1 - cfg$ci_level) / 2)
  lev <- levels(fit$model$site)
  data.frame(site = lev, est = unname(b), se = unname(se),
             effect = to_pct(b), effect_lo = to_pct(b - z * se), effect_hi = to_pct(b + z * se),
             n = as.integer(table(fit$model$site)[lev]), stringsAsFactors = FALSE)
}

## Second stage: do site offsets relate to site characteristics?
## (Ghahremanloo et al. found TEMPO bias grows with instrument height.)
## AUDIT FIX [M3] uses height above ground (supplied agl_m, else the terrain
## approximation) instead of elevation above sea level. AUDIT NOTE [M8]: the
## responses are shrunken BLUPs, so slopes are attenuated and SEs are
## posterior SEs; site_covariate_in_model() gives the in-model estimate.
site_level_regression <- function(se) {
  if (is.null(se$agl_m)) se$agl_m <- NA_real_
  if (is.null(se$alt_agl_approx_m)) se$alt_agl_approx_m <- NA_real_
  se$height_agl <- se$agl_m          # surveyed heights only (see site_meta note)
  vars <- c(height_agl = "Instrument height above ground (m, surveyed)",
            log10_alt_m = "log10(elevation above sea level + 1 m)", lat = "Latitude", lon = "Longitude",
            median_pandora = "Median Pandora NO2 (1e15)")
  se$log10_alt_m <- log10(pmax(se$alt_m, 0) + 1)
  rows <- lapply(names(vars), function(v) {
    ok <- is.finite(se[[v]]) & is.finite(se$est) & se$se > 0
    if (sum(ok) < 5) return(NULL)
    m <- stats::lm(se$est[ok] ~ se[[v]][ok], weights = 1 / se$se[ok]^2)
    co <- summary(m)$coefficients
    data.frame(covariate = vars[[v]], n_sites = sum(ok), slope_log_ratio = co[2, 1], se = co[2, 2],
               p_value = co[2, 4], r2 = summary(m)$r.squared,
               spearman = stats::cor(se$est[ok], se[[v]][ok], method = "spearman"),
               stringsAsFactors = FALSE)
  })
  do.call(rbind, rows)
}

## AUDIT FIX [M8] Site-level covariate estimated inside the mixed model
## (between-site effect identified next to s(site, re)), instead of regressing
## shrunken BLUPs on it. site_df: data frame with columns site, value.
site_covariate_in_model <- function(terms, data, cfg, rho, site_df, label) {
  data$site_cov <- site_df$value[match(as.character(data$site), as.character(site_df$site))]
  data <- data[is.finite(data$site_cov), , drop = FALSE]
  if (nlevels(droplevels(data$site)) < 5) return(NULL)
  f <- fit_model(c(terms, "site_cov"), data, cfg, err = as_error_spec(rho))
  pt <- summary(f)$p.table
  data.frame(covariate = label, n_sites = nlevels(droplevels(data$site)), n = nrow(data),
             estimate_log_ratio = pt["site_cov", 1], se = pt["site_cov", 2], p_value = pt["site_cov", 4],
             note = "p-value is approximate (few sites); prefer the site-cluster bootstrap",
             stringsAsFactors = FALSE)
}

## Random-effect standard deviations.
variance_components <- function(fit) {
  sds <- c(site = NA_real_, day = NA_real_)
  how <- c(site = NA_character_, day = NA_character_)
  vc <- tryCatch(mgcv::gam.vcomp(fit), error = function(e) NULL)
  m <- if (is.matrix(vc)) vc else if (is.list(vc) && is.matrix(vc$vc)) vc$vc else
    if (is.list(vc) && !is.null(vc$all)) as.matrix(vc$all) else NULL
  for (k in names(RE_LABELS)) {
    lab <- RE_LABELS[[k]]
    if (!is.null(m) && lab %in% rownames(m)) {
      sds[k] <- as.numeric(m[lab, 1])
      how[k] <- "gam.vcomp"
    } else {
      sm <- fit$smooth[[match(lab, smooth_labels(fit))]]
      sds[k] <- stats::sd(stats::coef(fit)[sm$first.para:sm$last.para])
      how[k] <- "SD of estimated effects (shrunk, a lower bound)"
    }
  }
  data.frame(component = c("site offset", "day offset"), sd_log = unname(sds),
             approx_pct = 100 * (exp(unname(sds)) - 1), method = unname(how), stringsAsFactors = FALSE)
}

## Variance of each model component across the analysis rows.
variance_decomposition <- function(fit, data) {
  comps <- term_contributions(fit, data)
  eta <- model_intercept(fit) + rowSums(comps)
  v <- vapply(comps, stats::var, numeric(1))
  out <- data.frame(component = c(names(v), "residual"), variance = c(unname(v), stats::var(data$y - eta)),
                    stringsAsFactors = FALSE)
  out$share_of_var_y_pct <- 100 * out$variance / stats::var(data$y)
  out[order(-out$variance), , drop = FALSE]
}

## Self-check: summed contributions must reproduce mgcv's own predictions.
check_contributions <- function(fit, data) {
  mine <- predict_eta(fit, data)
  ref <- as.numeric(stats::predict(fit, newdata = data))
  max(abs(mine - ref))
}

residual_frame <- function(fit, data) {
  eta <- predict_eta(fit, data)
  data.frame(fitted = eta, resid = data$y - eta, site = as.character(data$site),
             hour = data$hour, month = data$month, cloud = data$cloud, sza = data$sza,
             stringsAsFactors = FALSE)
}

## Concurvity of the selected smooths (computed on a no-random-effect GAM on
## a subsample; concurvity depends only on the covariates, not on y).
concurvity_tables <- function(d, cfg, selected, n_max = 15000L) {
  cand <- active_candidates(cfg)
  sel <- intersect(cand$name, selected)
  terms <- c(sprintf("s(time_days, k = %d)", as.integer(cfg$k_time)), vapply(sel, function(nm) cand_term(cfg, nm), ""))
  if (length(terms) < 2) return(NULL)
  sub <- with_seed(cfg$seed, d[sample.int(nrow(d), min(nrow(d), n_max)), , drop = FALSE])
  g <- mgcv::gam(stats::as.formula(paste("y ~", paste(terms, collapse = " + ")), env = globalenv()),
                 data = sub, method = "REML")
  full <- mgcv::concurvity(g, full = TRUE)
  pair <- mgcv::concurvity(g, full = FALSE)$estimate
  list(full = data.frame(measure = rownames(full), full, check.names = FALSE, stringsAsFactors = FALSE),
       pairwise = pair)
}

kcheck_table <- function(fit) {
  kc <- tryCatch(mgcv::k.check(fit, subsample = 5000), error = function(e) NULL)
  if (is.null(kc)) return(NULL)
  data.frame(term = rownames(kc), kc, check.names = FALSE, stringsAsFactors = FALSE)
}


## -----------------------------------------------------------------------------
## 9. Holdout validation and bias correction
## -----------------------------------------------------------------------------

## Corrected TEMPO = TEMPO / exp(predicted log ratio). Three levels of
## knowledge: population (covariates only), + site offset, + site and day.
## AUDIT FIX [M2] TEMPO / exp(eta) removes the GEOMETRIC bias only. With
## cfg$retransform != "none" each correction is divided by the factor from
## smear_factor() ("mbp" by default), computed on the training data `train`.
## AUDIT NOTE [M10]: "covariates + site + day" uses day effects estimated from
## Pandora on that day; it is not available operationally away from Pandora.
holdout_validation <- function(fit, fit_base, hd, cfg, train = NULL) {
  e_pop  <- predict_eta(fit, hd, include = character(0))
  e_site <- predict_eta(fit, hd, include = "site")
  e_all  <- predict_eta(fit, hd, include = c("site", "day"))
  e_base <- predict_eta(fit_base, hd, include = "site")
  S <- c(base = smear_factor(fit_base, train, "site", cfg),
         pop = smear_factor(fit, train, character(0), cfg),
         site = smear_factor(fit, train, "site", cfg),
         all = smear_factor(fit, train, c("site", "day"), cfg))
  versions <- list("TEMPO as retrieved" = hd$tempo,
                   "corrected: base model (site + season)" = hd$tempo / (exp(e_base) * S[["base"]]),
                   "corrected: covariates only" = hd$tempo / (exp(e_pop) * S[["pop"]]),
                   "corrected: covariates + site" = hd$tempo / (exp(e_site) * S[["site"]]),
                   "corrected: covariates + site + day" = hd$tempo / (exp(e_all) * S[["all"]]))
  overall <- do.call(rbind, lapply(names(versions), function(v) {
    cbind(version = v, validation_metrics(versions[[v]], hd$pandora, cfg$units))
  }))
  logm <- data.frame(prediction = c("base (site)", "covariates only", "covariates + site", "covariates + site + day"),
                     rmse_log_ratio = c(sqrt(mean((hd$y - e_base)^2)), sqrt(mean((hd$y - e_pop)^2)),
                                        sqrt(mean((hd$y - e_site)^2)), sqrt(mean((hd$y - e_all)^2))),
                     stringsAsFactors = FALSE)
  hd$tempo_corr <- hd$tempo / (exp(e_site) * S[["site"]])
  overall$smearing_factor <- c(NA_real_, S[["base"]], S[["pop"]], S[["site"]], S[["all"]])
  by_site <- merge(metrics_by(hd, "site", cfg$units)[, c("site", "n", "MBP", "MABP", "R")],
                   metrics_by(hd, "site", cfg$units, est = "tempo_corr")[, c("site", "MBP", "MABP", "R")],
                   by = "site", suffixes = c("_raw", "_corrected"))
  list(overall = overall, log_ratio = logm, by_site = by_site,
       pairs = data.frame(pandora = hd$pandora, tempo = hd$tempo, tempo_corr = hd$tempo_corr))
}


## -----------------------------------------------------------------------------
## 10. Cross-validation and day-block bootstrap
## -----------------------------------------------------------------------------

## AUDIT FIX [M4] Single-linkage clusters of sites within `km` (haversine).
site_clusters <- function(sites, lat, lon, km) {
  n <- length(sites)
  if (n < 2) return(stats::setNames(rep("C1", n), sites))
  p <- pi / 180
  la <- lat * p
  lo <- lon * p
  D <- matrix(0, n, n)
  for (i in seq_len(n)) {
    a <- sin((la - la[i]) / 2)^2 + cos(la[i]) * cos(la) * sin((lo - lo[i]) / 2)^2
    D[i, ] <- 2 * 6371 * asin(pmin(1, sqrt(a)))
  }
  cl <- stats::cutree(stats::hclust(stats::as.dist(D), method = "single"), h = km)
  stats::setNames(paste0("C", cl), sites)
}

## Assign whole units (days or sites) to folds.
make_folds <- function(units, k, seed) {
  u <- sort(unique(as.character(units)))
  if (length(u) < k) stop("Fewer units than folds")
  with_seed(seed, stats::setNames(sample(rep_len(seq_len(k), length(u))), u))
}

## One CV task. sh: list(d, cfg, tasks, folds).
cv_task_one <- function(i, sh) {
  tk <- sh$tasks[i, ]
  d <- sh$d
  cfg <- sh$cfg
  ## AUDIT FIX [M4] week blocks and spatial site clusters
  unit <- switch(tk$scheme,
                 "leave-days-out"          = format(d$local_date),
                 "leave-weeks-out"         = week_id(d$local_date),
                 "leave-sites-out"         = as.character(d$site),
                 "leave-site-clusters-out" = as.character(d$site_cluster),
                 stop("unknown CV scheme: ", tk$scheme))
  f <- sh$folds[[tk$fold_set]][unit]
  test <- f == tk$fold
  train <- d[!test, , drop = FALSE]
  te <- d[test, , drop = FALSE]
  sel <- forward_select(train, cfg)
  inc <- if (tk$scheme %in% c("leave-days-out", "leave-weeks-out")) "site" else character(0)
  e_sel <- predict_eta(sel$fit, te, include = inc)
  e_base <- predict_eta(sel$fit_base, te, include = inc)
  s_sel <- smear_factor(sel$fit, train, inc, cfg)          # AUDIT FIX [M2]
  s_base <- smear_factor(sel$fit_base, train, inc, cfg)
  m_raw <- validation_metrics(te$tempo, te$pandora, cfg$units)
  m_base <- validation_metrics(te$tempo / (exp(e_base) * s_base), te$pandora, cfg$units)
  m_sel <- validation_metrics(te$tempo / (exp(e_sel) * s_sel), te$pandora, cfg$units)
  list(ok = TRUE, i = i,
       row = data.frame(scheme = tk$scheme, repeat_id = tk$repeat_id, fold = tk$fold, n_test = nrow(te),
                        rmse_base = sqrt(mean((te$y - e_base)^2)), rmse_selected = sqrt(mean((te$y - e_sel)^2)),
                        mae_base = mean(abs(te$y - e_base)), mae_selected = mean(abs(te$y - e_sel)),
                        MABP_raw = m_raw$MABP, MABP_base = m_base$MABP, MABP_selected = m_sel$MABP,
                        MBP_raw = m_raw$MBP, MBP_base = m_base$MBP, MBP_selected = m_sel$MBP,
                        selected = paste(sel$selected, collapse = " + "), rho = sel$rho,
                        stringsAsFactors = FALSE))
}

## AUDIT FIX [M5] Block bootstrap over time blocks (day or week) and,
## optionally, spatial site clusters. Copies get their own day/site-day (and
## site) labels. Requires d$site_cluster when resample_sites = TRUE.
resample_blocks <- function(d, time_block = "day", resample_sites = FALSE) {
  tunit <- if (identical(time_block, "week")) week_id(d$local_date) else format(d$local_date)
  idx <- split(seq_len(nrow(d)), tunit)
  draw <- sample(names(idx), length(idx), replace = TRUE)
  rows <- idx[draw]
  copy <- rep(seq_along(draw), lengths(rows))
  db <- d[unlist(rows, use.names = FALSE), , drop = FALSE]
  db$day_f <- paste(as.character(db$day_f), copy, sep = "#")
  db$site_day <- paste(as.character(db$site_day), copy, sep = "#")
  db$site <- as.character(db$site)
  if (resample_sites) {
    if (is.null(db$site_cluster)) stop("resample_blocks(): site_cluster column missing")
    cl <- as.character(db$site_cluster)
    ucl <- sort(unique(as.character(d$site_cluster)))
    cdraw <- sample(ucl, length(ucl), replace = TRUE)
    parts <- lapply(seq_along(cdraw), function(k) {
      i <- which(cl == cdraw[k])
      if (!length(i)) return(NULL)
      z <- db[i, , drop = FALSE]
      z$site <- paste(z$site, k, sep = "#")
      z$site_day <- paste(z$site_day, k, sep = "#")
      z
    })
    db <- do.call(rbind, parts)
  }
  db$day_f <- factor(db$day_f)
  db$site_day <- factor(db$site_day)
  db$site <- factor(db$site)
  rownames(db) <- NULL
  db
}

## Original scheme (kept for reproducibility): whole days, sites fixed.
resample_days <- function(d) {
  days <- format(d$local_date)
  idx <- split(seq_len(nrow(d)), days)
  draw <- sample(names(idx), length(idx), replace = TRUE)
  rows <- idx[draw]
  copy <- rep(seq_along(draw), lengths(rows))
  db <- d[unlist(rows, use.names = FALSE), , drop = FALSE]
  db$day_f <- factor(paste(as.character(db$day_f), copy, sep = "#"))
  db$site_day <- factor(paste(as.character(db$site_day), copy, sep = "#"))
  rownames(db) <- NULL
  db
}

## One bootstrap replicate: selection frequency (selection re-run) and
## effect curves of the main model's terms (fixed formula, AR re-estimated).
boot_one <- function(i, sh) {
  set.seed(sh$seeds[i])
  cfg <- sh$cfg
  db <- resample_blocks(sh$d, cfg$boot_time_block %||% "day", isTRUE(cfg$boot_resample_sites))
  sel <- forward_select(db, cfg)
  fit <- fit_with_ar(sh$main_terms, db, cfg)
  eff <- compute_effects(fit, sh$grids, sh$specs, cfg, simultaneous = FALSE)
  eff <- recentre_effects(eff, fit, sh$specs, sh$ref)       # AUDIT FIX [Mo7]
  se <- site_effects(fit, cfg)
  se$site <- sub("#[0-9]+$", "", se$site)                  # site copies -> original site
  list(ok = TRUE, i = i, selected = sel$selected,
       effects = eff[, c("name", "xlab", "point", "x", "est", "effect")],
       sites = se[, c("site", "est")])
}

## Runs fun_name(i, shared) for i = 1..n, sequentially or on a PSOCK cluster
## (Windows, macOS, Linux). Each task sets its own seed, so results do not
## depend on the number of cores. `shared` is sent to each worker once.
parallel_apply <- function(n, fun_name, shared, n_cores = 1L, functions_file = NULL) {
  worker <- function(i, fun_name) {
    f <- get(fun_name, envir = globalenv(), mode = "function")
    sh <- get(".tp_shared", envir = globalenv())
    tryCatch(f(i, sh), error = function(e) list(ok = FALSE, i = i, error = conditionMessage(e)))
  }
  environment(worker) <- globalenv()     # do not ship this function's frame
  if (n_cores <= 1L) {
    assign(".tp_shared", shared, envir = globalenv())
    on.exit(rm(".tp_shared", envir = globalenv()), add = TRUE)
    return(lapply(seq_len(n), worker, fun_name = fun_name))
  }
  if (is.null(functions_file) || !file.exists(functions_file)) {
    stop("parallel_apply(): give the full path of tempo_pandora_functions.R for parallel runs")
  }
  cl <- parallel::makePSOCKcluster(n_cores)
  on.exit(parallel::stopCluster(cl), add = TRUE)
  setup <- function(ff, sh) {
    source(ff)
    assign(".tp_shared", sh, envir = globalenv())
    NULL
  }
  environment(setup) <- globalenv()
  parallel::clusterCall(cl, setup, functions_file, shared)
  parallel::parLapplyLB(cl, seq_len(n), worker, fun_name = fun_name)
}

collect_results <- function(results) {
  ok <- vapply(results, function(r) isTRUE(r$ok), logical(1))
  errs <- unlist(lapply(results[!ok], function(r) r$error))
  list(ok = results[ok], n_ok = sum(ok), n_failed = sum(!ok),
       errors = if (length(errs)) as.data.frame(table(error = errs), stringsAsFactors = FALSE) else NULL)
}

stack_results <- function(ok, element) {
  do.call(rbind, lapply(ok, function(r) {
    x <- r[[element]]
    if (is.null(x) || !nrow(x)) return(NULL)
    cbind(replicate = r$i, x)
  }))
}

selection_frequency <- function(ok, cfg) {
  cand <- active_candidates(cfg)$name
  if (isTRUE(cfg$allow_interaction)) cand <- c(cand, "sza:cloud")
  data.frame(term = cand,
             frequency = vapply(cand, function(cn) mean(vapply(ok, function(r) cn %in% r$selected, logical(1))), numeric(1)),
             n_replicates = length(ok), stringsAsFactors = FALSE)
}

## Pointwise spread of effect curves across replicates.
summarise_boot_curves <- function(df) {
  parts <- split(df, paste(df$name, df$point, sep = "|"))
  out <- do.call(rbind, lapply(parts, function(s) {
    data.frame(name = s$name[1], xlab = s$xlab[1], point = s$point[1], x = s$x[1], n = nrow(s),
               median = stats::median(s$effect),
               q025 = stats::quantile(s$effect, 0.025, names = FALSE),
               q975 = stats::quantile(s$effect, 0.975, names = FALSE), stringsAsFactors = FALSE)
  }))
  out <- out[order(out$name, out$point), , drop = FALSE]
  rownames(out) <- NULL
  out
}

## -----------------------------------------------------------------------------
## 11. Model plots
## -----------------------------------------------------------------------------

## How did forward selection proceed?
plot_selection_trace <- function(trace, path, cfg) {
  trace$chosen <- paste(trace$step, trace$candidate) %in% paste(path$step, path$added)
  ggplot2::ggplot(trace, ggplot2::aes(factor(step), delta_aic, colour = candidate, shape = chosen)) +
    ggplot2::geom_hline(yintercept = -cfg$aic_min_gain, linetype = 2) +
    ggplot2::geom_point(size = 2.6, position = ggplot2::position_dodge(width = 0.5)) +
    ggplot2::scale_y_continuous(trans = scales::pseudo_log_trans(sigma = 1, base = 10)) +
    ggplot2::scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1), name = "Added at this step") +
    ggplot2::labs(x = "Forward-selection step", y = "AIC change if added (negative = better; signed log scale)",
                  colour = "Candidate", title = "Forward selection on AIC (Pearce et al. 2011)",
                  subtitle = sprintf("A term enters if it lowers AIC by at least %g (dashed line)", cfg$aic_min_gain)) +
    theme_tp()
}

## Main result: Pearce-style partial effect plots.
plot_effects <- function(eff, bins = NULL, rug = NULL, title, ylab = "Change in TEMPO / Pandora (%)") {
  p <- ggplot2::ggplot(eff, ggplot2::aes(x, effect)) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey50") +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = effect_lo, ymax = effect_hi), fill = "steelblue", alpha = 0.25) +
    ggplot2::geom_line(colour = "steelblue4", linewidth = 0.9)
  if (!is.null(bins)) {
    b <- bins[bins$xlab %in% eff$xlab, , drop = FALSE]
    p <- p + ggplot2::geom_point(data = b, ggplot2::aes(x, effect), colour = "grey25", size = 1.1, alpha = 0.8)
  }
  if (!is.null(rug)) {
    r <- rug[rug$xlab %in% eff$xlab, , drop = FALSE]
    p <- p + ggplot2::geom_rug(data = r, ggplot2::aes(x = x), inherit.aes = FALSE, sides = "b",
                               alpha = 0.06, length = grid::unit(0.03, "npc"))
  }
  p + ggplot2::facet_wrap(~ xlab, scales = "free", labeller = ggplot2::label_wrap_gen(40)) +
    ggplot2::labs(x = NULL, y = ylab, title = title,
                  subtitle = "Line and band: effect and 95% CI, centred on the data average (Pearce). Points: binned partial residuals. Rug: data.") +
    theme_tp(10)
}

## Does the SZA effect depend on cloud?
plot_surface <- function(surf) {
  ggplot2::ggplot(surf, ggplot2::aes(sza, cloud)) +
    ggplot2::geom_raster(ggplot2::aes(fill = effect)) +
    ggplot2::geom_contour(ggplot2::aes(z = effect), colour = "white", bins = 8) +
    ggplot2::scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", name = "Effect (%)") +
    ggplot2::labs(x = "Solar zenith angle (deg)", y = "Effective cloud fraction",
                  title = "Joint SZA x cloud effect on TEMPO / Pandora",
                  subtitle = "s(sza) + s(cloud) + ti(sza, cloud), centred on the data average") +
    theme_tp()
}

## Are the residuals close to normal?
plot_resid_qq <- function(rf, n_max = 8000L) {
  r <- with_seed(1L, rf$resid[sample.int(nrow(rf), min(nrow(rf), n_max))])
  z <- (r - mean(r)) / stats::sd(r)
  ggplot2::ggplot(data.frame(z = z), ggplot2::aes(sample = z)) +
    ggplot2::stat_qq(size = 0.6, alpha = 0.4) +
    ggplot2::geom_abline(slope = 1, intercept = 0, colour = "firebrick") +
    ggplot2::labs(x = "Normal quantiles", y = "Standardised residuals", title = "Residual QQ plot",
                  subtitle = "Tails bending away from the line = heavier tails than normal (see the scaled-t sensitivity run)") +
    theme_tp()
}

## Are residuals centred everywhere (no structure left)?
plot_resid_patterns <- function(rf) {
  mk <- function(v, lab, nb = 20) {
    br <- unique(stats::quantile(v, seq(0, 1, length.out = nb + 1), names = FALSE))
    bin <- cut(v, br, include.lowest = TRUE)
    data.frame(panel = lab, x = as.numeric(tapply(v, bin, mean)),
               m = as.numeric(tapply(rf$resid, bin, mean)),
               se = as.numeric(tapply(rf$resid, bin, function(z) stats::sd(z) / sqrt(length(z)))),
               stringsAsFactors = FALSE)
  }
  df <- rbind(mk(rf$fitted, "Fitted value (log ratio)"), mk(rf$hour, "Local solar hour"),
              mk(rf$sza, "Solar zenith angle"), mk(rf$cloud, "Cloud fraction"))
  df <- df[is.finite(df$x), , drop = FALSE]
  ggplot2::ggplot(df, ggplot2::aes(x, m)) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey50") +
    ggplot2::geom_pointrange(ggplot2::aes(ymin = m - 2 * se, ymax = m + 2 * se), size = 0.25) +
    ggplot2::facet_wrap(~ panel, scales = "free_x") +
    ggplot2::labs(x = NULL, y = "Mean residual (+/- 2 SE)", title = "Residual checks",
                  subtitle = "Binned means should scatter around zero") +
    theme_tp()
}

plot_resid_by_site <- function(rf) {
  bs <- box_stats(rf$resid, rf$site)
  bs <- bs[order(bs$q50), , drop = FALSE]
  bs$group <- factor(bs$group, levels = bs$group)
  ggplot2::ggplot(bs, ggplot2::aes(x = group)) +
    ggplot2::geom_hline(yintercept = 0, linetype = 2) +
    ggplot2::geom_boxplot(ggplot2::aes(ymin = q05, lower = q25, middle = q50, upper = q75, ymax = q95),
                          stat = "identity", fill = "grey85", linewidth = 0.25) +
    ggplot2::coord_flip() +
    ggplot2::labs(x = NULL, y = "Residual (log ratio)", title = "Residuals by site (as in Pearce's monitor check)",
                  subtitle = "Medians near zero mean the site random effect has absorbed site offsets") +
    theme_tp(9) + ggplot2::theme(axis.text.y = ggplot2::element_text(size = 6))
}

plot_variance_decomp <- function(vd) {
  vd$component <- factor(vd$component, levels = rev(vd$component))
  ggplot2::ggplot(vd, ggplot2::aes(share_of_var_y_pct, component)) +
    ggplot2::geom_col(fill = "steelblue4") +
    ggplot2::geom_text(ggplot2::aes(label = sprintf("%.1f%%", share_of_var_y_pct)), hjust = -0.1, size = 3) +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0, 0.15))) +
    ggplot2::labs(x = "Variance of component / variance of log ratio (%)", y = NULL,
                  title = "Where does the variation in TEMPO / Pandora come from?",
                  subtitle = "Components are correlated, so shares need not add up to 100%") +
    theme_tp()
}

plot_site_effects <- function(se) {
  se <- se[order(se$effect), , drop = FALSE]
  se$site <- factor(se$site, levels = se$site)
  ggplot2::ggplot(se, ggplot2::aes(effect, site, colour = screening)) +
    ggplot2::geom_vline(xintercept = 0, linetype = 2) +
    ggplot2::geom_linerange(ggplot2::aes(xmin = effect_lo, xmax = effect_hi)) +
    ggplot2::geom_point(size = 1.6) +
    ggplot2::scale_colour_manual(values = c("ok" = "grey20", "flagged" = "#d7301f",
                                            "insufficient data" = "#4393c3", "not assessed" = "grey60"),
                                 name = "Pandora DS/SS screening") +
    ggplot2::labs(x = "Site offset in TEMPO / Pandora (%), relative to the network", y = NULL,
                  title = "Site offsets after removing covariate, seasonal and daily effects",
                  subtitle = "Point and bar: random-effect estimate and 95% CI") +
    theme_tp(9) + ggplot2::theme(axis.text.y = ggplot2::element_text(size = 6))
}

plot_site_vs_covariates <- function(se) {
  se$log10_alt_m <- log10(pmax(se$alt_m, 0) + 1)
  vars <- c(log10_alt_m = "log10(altitude + 1 m)", lat = "Latitude", lon = "Longitude",
            median_pandora = "Median Pandora NO2 (1e15)")
  long <- do.call(rbind, lapply(names(vars), function(v) {
    data.frame(site = se$site, panel = vars[[v]], value = se[[v]], effect = se$effect,
               w = 1 / se$se^2, stringsAsFactors = FALSE)
  }))
  long <- long[is.finite(long$value) & is.finite(long$effect), , drop = FALSE]
  ggplot2::ggplot(long, ggplot2::aes(value, effect)) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey50") +
    ggplot2::geom_point(alpha = 0.7) +
    ggplot2::geom_smooth(ggplot2::aes(weight = w), method = "lm", formula = y ~ x, colour = "firebrick") +
    ggplot2::facet_wrap(~ panel, scales = "free_x") +
    ggplot2::labs(x = NULL, y = "Site offset (%)", title = "Do site offsets relate to site characteristics?",
                  subtitle = "Weighted by 1/SE^2. Ghahremanloo et al. (2025) report larger bias for elevated Pandoras.") +
    theme_tp()
}

## Overlay of effect curves from several fits (sensitivity, total vs trop).
plot_effects_compare <- function(eff, group, title, ylab = "Change in TEMPO / Pandora (%)") {
  eff$grp <- eff[[group]]
  ggplot2::ggplot(eff, ggplot2::aes(x, effect, colour = grp, fill = grp)) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey50") +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = effect_lo, ymax = effect_hi), alpha = 0.15, colour = NA) +
    ggplot2::geom_line(linewidth = 0.8) +
    ggplot2::facet_wrap(~ xlab, scales = "free", labeller = ggplot2::label_wrap_gen(40)) +
    ggplot2::labs(x = NULL, y = ylab, colour = NULL, fill = NULL, title = title) +
    theme_tp(10) + ggplot2::guides(colour = ggplot2::guide_legend(ncol = 2))
}

plot_concurvity <- function(pair) {
  keep <- setdiff(rownames(pair), "para")
  m <- pair[keep, keep, drop = FALSE]
  long <- data.frame(a = rep(keep, times = length(keep)), b = rep(keep, each = length(keep)),
                     v = as.vector(m), stringsAsFactors = FALSE)
  ggplot2::ggplot(long, ggplot2::aes(a, b, fill = v)) +
    ggplot2::geom_tile(colour = "white") +
    ggplot2::geom_text(ggplot2::aes(label = sprintf("%.2f", v)), size = 3) +
    ggplot2::scale_fill_gradient(low = "white", high = "#b2182b", limits = c(0, 1), name = "Concurvity") +
    ggplot2::labs(x = NULL, y = NULL, title = "Pairwise concurvity of the selected smooths",
                  subtitle = "Values near 1: one smooth is almost a function of the other, and their separate curves are unreliable") +
    theme_tp(9) + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 40, hjust = 1))
}

plot_holdout <- function(pairs, units) {
  long <- rbind(data.frame(version = "TEMPO as retrieved", o = pairs$pandora / units, e = pairs$tempo / units),
                data.frame(version = "TEMPO corrected (covariates + site)", o = pairs$pandora / units, e = pairs$tempo_corr / units))
  lim <- stats::quantile(c(long$o, long$e), c(0.001, 0.995), names = FALSE, na.rm = TRUE)
  ggplot2::ggplot(long, ggplot2::aes(o, e)) +
    ggplot2::geom_bin_2d(bins = 80) +
    ggplot2::scale_fill_viridis_c(trans = "log10", name = "Pairs") +
    ggplot2::geom_abline(slope = 1, intercept = 0, linetype = 2) +
    ggplot2::facet_wrap(~ version) +
    ggplot2::coord_equal(xlim = lim, ylim = lim) +
    ggplot2::labs(x = paste0("Pandora (", UNITS_LAB, ")"), y = paste0("TEMPO (", UNITS_LAB, ")"),
                  title = "Holdout data: before and after the GAM bias correction",
                  subtitle = "Holdout rows were never used for fitting or selection") +
    theme_tp()
}

plot_cv <- function(cv) {
  a <- rbind(data.frame(scheme = cv$scheme, model = "base (site + season)", value = cv$rmse_base),
             data.frame(scheme = cv$scheme, model = "base + selected covariates", value = cv$rmse_selected))
  ggplot2::ggplot(a, ggplot2::aes(model, value, fill = model)) +
    ggplot2::geom_boxplot(width = 0.5, outlier.size = 0.8) +
    ggplot2::facet_wrap(~ scheme, scales = "free_y") +
    ggplot2::scale_fill_manual(values = c("grey80", "steelblue"), guide = "none") +
    ggplot2::labs(x = NULL, y = "Out-of-sample RMSE of log(TEMPO / Pandora)",
                  title = "Nested cross-validation (selection re-run in every training fold)",
                  subtitle = "One value per held-out fold and repeat. Lower = better.") +
    theme_tp()
}

plot_cv_mabp <- function(cv) {
  a <- rbind(data.frame(scheme = cv$scheme, version = "1 TEMPO as retrieved", value = cv$MABP_raw),
             data.frame(scheme = cv$scheme, version = "2 corrected: base", value = cv$MABP_base),
             data.frame(scheme = cv$scheme, version = "3 corrected: base + covariates", value = cv$MABP_selected))
  ggplot2::ggplot(a, ggplot2::aes(version, value, fill = version)) +
    ggplot2::geom_boxplot(width = 0.5, outlier.size = 0.8) +
    ggplot2::facet_wrap(~ scheme, scales = "free_y") +
    ggplot2::scale_fill_manual(values = c("grey60", "grey85", "steelblue"), guide = "none") +
    ggplot2::labs(x = NULL, y = "MABP on held-out data (%)", title = "Does the bias correction help on unseen days and sites?") +
    theme_tp() + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 15, hjust = 1))
}

plot_boot_bands <- function(bsum, main_eff) {
  m <- main_eff[main_eff$name %in% bsum$name, , drop = FALSE]
  ggplot2::ggplot(bsum, ggplot2::aes(x)) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey50") +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = q025, ymax = q975), fill = "darkorange", alpha = 0.3) +
    ggplot2::geom_line(data = m, ggplot2::aes(x, effect_lo), linetype = 2, colour = "steelblue4") +
    ggplot2::geom_line(data = m, ggplot2::aes(x, effect_hi), linetype = 2, colour = "steelblue4") +
    ggplot2::geom_line(data = m, ggplot2::aes(x, effect), colour = "steelblue4", linewidth = 0.9) +
    ggplot2::facet_wrap(~ xlab, scales = "free", labeller = ggplot2::label_wrap_gen(40)) +
    ggplot2::labs(x = NULL, y = "Change in TEMPO / Pandora (%)",
                  title = "Stability of the effects: day-block bootstrap",
                  subtitle = "Orange: 95% bootstrap band. Blue: main fit with its model-based 95% CI (dashed).\nAn orange band much wider than the blue one means the model CI is too optimistic.") +
    theme_tp(10)
}

plot_selection_freq <- function(sf) {
  ggplot2::ggplot(sf, ggplot2::aes(stats::reorder(term, frequency), frequency)) +
    ggplot2::geom_col(fill = "steelblue4", width = 0.6) +
    ggplot2::geom_text(ggplot2::aes(label = sprintf("%.0f%%", 100 * frequency)), hjust = -0.15, size = 3) +
    ggplot2::coord_flip(ylim = c(0, 1.08)) +
    ggplot2::labs(x = NULL, y = "Share of bootstrap replicates in which the term was selected",
                  title = "Selection stability") +
    theme_tp()
}

## -----------------------------------------------------------------------------
## 12. The complete pipeline
## -----------------------------------------------------------------------------

## Settings of one run (paths, model label, effort). Everything that defines
## the MODEL is in `cfg` (default_config()); everything that defines the RUN
## (where, how much, which steps) is here.
pipeline_settings <- function(data_dir,
                              out_root,
                              model_label,
                              functions_file   = "tempo_pandora_functions.R",
                              comparisons      = "total",
                              site_agl_file    = file.path(data_dir, "site_height_agl.csv"),
                              n_cores          = max(1L, parallel::detectCores() - 1L),
                              n_boot           = 500L,
                              n_cv_repeats     = 5L,
                              cv_day_folds     = 5L,
                              cv_site_folds    = 10L,
                              cv_week_folds    = 5L,
                              run_filter_check = TRUE,
                              run_sensitivity  = TRUE,
                              run_holdout      = TRUE,
                              run_no_re_model  = TRUE,
                              run_cv           = TRUE,
                              run_bootstrap    = TRUE,
                              run_siteday_sensitivity = FALSE) {
  if (!dir.exists(data_dir)) stop("data_dir does not exist: ", data_dir, call. = FALSE)
  if (!file.exists(functions_file)) stop("functions_file not found: ", functions_file,
                                         " (set the working directory to the folder with the R files)", call. = FALSE)
  comparisons <- match.arg(comparisons, c("total", "trop"), several.ok = TRUE)
  list(data_dir = normalizePath(data_dir), out_root = out_root, model_label = model_label,
       functions_file = normalizePath(functions_file), comparisons = comparisons, site_agl_file = site_agl_file,
       n_cores = as.integer(n_cores), n_boot = as.integer(n_boot), n_cv_repeats = as.integer(n_cv_repeats),
       cv_day_folds = as.integer(cv_day_folds), cv_site_folds = as.integer(cv_site_folds),
       cv_week_folds = as.integer(cv_week_folds), run_filter_check = isTRUE(run_filter_check),
       run_sensitivity = isTRUE(run_sensitivity), run_holdout = isTRUE(run_holdout),
       run_no_re_model = isTRUE(run_no_re_model), run_cv = isTRUE(run_cv), run_bootstrap = isTRUE(run_bootstrap),
       run_siteday_sensitivity = isTRUE(run_siteday_sensitivity))
}

## Human-readable description of an error specification.
describe_error <- function(err, short = FALSE) {
  err <- as_error_spec(err)
  if (identical(err$model, "site_day_ar1")) {
    if (short) return("Gaussian, site-day random intercept + AR1")
    return(sprintf("site-day random intercept + AR1: sigma = %.3f, tau = %.3f, rho = %.3f, intra-site-day correlation (lag 0 part) = %.3f",
                   sqrt(err$sigma2), sqrt(err$tau2), err$rho %||% 0, err$icc %||% NA_real_))
  }
  if (identical(err$model, "site_day")) {
    if (short) return("Gaussian, site-day random intercept")
    return(sprintf("site-day random intercept: sigma = %.3f, tau = %.3f, intra-site-day correlation = %.3f",
                   sqrt(err$sigma2), sqrt(err$tau2), err$icc %||% NA_real_))
  }
  if (short) return("Gaussian, AR1")
  sprintf("AR1 within site-day: rho = %.3f", err$rho %||% 0)
}

## Parameters of the fitted error structure (for compare_tempo_runs()).
error_structure_table <- function(fit, vc, model_label) {
  es <- fit$error_structure %||% list(model = "ar1", rho = fit$AR1.rho %||% 0)
  sd_of <- function(k) { v <- vc$sd_log[vc$component == k]; if (length(v)) v[1] else NA_real_ }
  site_day <- es$model %in% c("site_day", "site_day_ar1")
  has_rho <- es$model %in% c("ar1", "site_day_ar1")
  data.frame(model_label = model_label, error_model = es$model,
             sigma2 = fit$sig2,
             rho = if (has_rho) (es$rho %||% 0) else 0,
             tau2 = if (site_day && is.finite(es$lambda)) fit$sig2 / es$lambda else 0,
             sd_site = sd_of("site offset"), sd_day = sd_of("day offset"),
             stringsAsFactors = FALSE)
}

## Runs steps 1-15 for every comparison in settings$comparisons and writes all
## outputs under settings$out_root. `cfg` defines the model (default_config()).
run_tempo_pandora <- function(settings, cfg = default_config()) {
  FUNCTIONS_FILE   <- settings$functions_file
  DATA_DIR         <- settings$data_dir
  SITE_AGL_FILE    <- settings$site_agl_file
  OUT_ROOT         <- settings$out_root
  COMPARISONS      <- settings$comparisons
  N_CORES          <- settings$n_cores
  N_BOOT           <- settings$n_boot
  N_CV_REPEATS     <- settings$n_cv_repeats
  CV_DAY_FOLDS     <- settings$cv_day_folds
  CV_SITE_FOLDS    <- settings$cv_site_folds
  CV_WEEK_FOLDS    <- settings$cv_week_folds
  RUN_FILTER_CHECK <- settings$run_filter_check
  RUN_SENSITIVITY  <- settings$run_sensitivity
  RUN_HOLDOUT      <- settings$run_holdout
  RUN_NO_RE_MODEL  <- settings$run_no_re_model
  RUN_CV           <- settings$run_cv
  RUN_BOOTSTRAP    <- settings$run_bootstrap
  
  cfg_main <- cfg
  cfg_main$nthreads <- N_CORES           # single large fits in this session
  cfg_mc <- cfg
  cfg_mc$nthreads <- 1L                  # one thread per parallel worker
  cfg_mc$discrete <- TRUE                # rounds covariates onto a grid, reducing model fitting time significantly
  
  dir.create(OUT_ROOT, recursive = TRUE, showWarnings = FALSE)
  set.seed(cfg$seed)
  t_start <- Sys.time()
  
  pairs_all <- NULL
  filter_log <- NULL
  if (RUN_FILTER_CHECK) {
    f_pairs <- file.path(DATA_DIR, "pairs_all.parquet")
    f_log   <- file.path(DATA_DIR, "filter_log.csv")
    if (file.exists(f_pairs)) pairs_all <- read_parquet_df(f_pairs)
    if (file.exists(f_log)) filter_log <- utils::read.csv(f_log, stringsAsFactors = FALSE, encoding = "UTF-8")
  }
  
  results <- list()
  
  
  ## ---- Main loop over comparisons -------------------------------------------
  
  for (cmp in COMPARISONS) {
    
    ## clear objects from the previous comparison so nothing stale is reused
    for (v in c("dev_raw", "full_raw", "aud_dev", "aud_full", "sp", "prep", "d", "x", "cand", "specs",
                "grids", "screening", "site_tab", "m_all", "sel", "fit", "fit_base", "ms", "eff",
                "bins", "rug", "se", "cv", "cv_sum", "hv", "hd", "sf", "d_mc", "main_terms",
                "sel_nore", "ms_nore", "rng_nore", "hv_nore",
                ## AUDIT FIX [Mi7] objects created by the revised steps
                "ph", "tasks", "folds", "C", "B", "sens", "d_sig", "d_nl", "d_h", "d_hq", "d_sky",
                "f_sd", "sim_tab", "sc", "ref", "lc", "d_same", "vc_main")) {
      assign(v, NULL)
    }
    
    spec <- comparison_spec(cmp, DATA_DIR)
    out  <- make_out_dirs(OUT_ROOT, cmp)
    TAB <- out$tab
    FIG <- out$fig
    MOD <- out$mod
    log_file <- file.path(out$log, "run_log.txt")
    if (file.exists(log_file)) invisible(file.remove(log_file))
    set_log_file(log_file)
    log_msg("==================== ", spec$label, " ====================")
    
    
    ## ---- 1. Read --------------------------------------------------------------
    run_step("1. Read data", {
      dev_raw  <- read_parquet_df(spec$file_dev)
      full_raw <- read_parquet_df(spec$file_full)
      log_msg(sprintf("  analysis file: %d rows | full file: %d rows", nrow(dev_raw), nrow(full_raw)))
    }, critical = TRUE)
    
    
    ## ---- 2. Data audit --------------------------------------------------------
    run_step("2. Data audit", {
      aud_dev  <- audit_data(dev_raw, spec, cfg)
      aud_full <- audit_data(full_raw, spec, cfg)
      for (nm in names(aud_dev))  write_tab(aud_dev[[nm]],  TAB, paste0("01_audit_analysis_", nm))
      for (nm in names(aud_full)) write_tab(aud_full[[nm]], TAB, paste0("01_audit_full_", nm))
      idn <- aud_dev$identities
      for (k in seq_len(nrow(idn))) {
        log_msg(sprintf("  identity %s : %s (%d mismatches of %d)", if (idn$passed[k]) "PASS" else "FAIL",
                        idn$check[k], idn$n_mismatch[k], idn$n_compared[k]))
      }
      bad <- aud_dev$ranges[!aud_dev$ranges$ok, , drop = FALSE]
      if (nrow(bad)) log_msg("  WARNING: values outside the expected range in: ", paste(bad$variable, collapse = ", "))
      if (isTRUE(any(idn$passed[grepl("^no2_avg", idn$check)]))) {
        log_msg("  NOTE: no2_avg is (TEMPO + Pandora)/2. It is used only in a labelled sensitivity run.")
      }
      if (nrow(aud_dev$shared_pixels)) {
        log_msg("  WARNING: ", sum(aud_dev$shared_pixels$Freq), " TEMPO pixels are shared by two or more sites; ",
                "see 01_audit_analysis_shared_pixels.csv (site clusters handle this in CV/bootstrap)")
      }
      hc <- aud_dev$hour_check
      if (any(abs(hc$median_solar_minus_local_hour) > 1.5, na.rm = TRUE) || any(hc$share_fallback_to_local_hour > 0)) {
        log_msg("  WARNING: solar hour differs from local_hour by > 1.5 h at some sites, or fallback values were used; ",
                "check time zones in 01_audit_analysis_hour_check.csv")
      }
      log_msg(sprintf("  pairs with TEMPO or Pandora <= 0: %d (%.2f%%)",
                      aud_dev$nonpositive$n[3], aud_dev$nonpositive$pct[3]))
    }, critical = TRUE)
    
    
    ## ---- 3. Holdout split and filter chain -----------------------------------
    run_step("3a. Holdout split", {
      sp <- split_holdout(full_raw, dev_raw)
      write_tab(sp$diagnostics, TAB, "02_holdout_split")
      log_msg("  split type: ", sp$split_type, " | holdout rows: ", nrow(sp$holdout))
    }, critical = TRUE)
    
    if (!is.null(pairs_all)) run_step("3b. Rebuild the filter chain from pairs_all", {
      chain <- verify_filter_chain(pairs_all, filter_log, spec, cfg, nrow(full_raw))
      write_tab(chain, TAB, "02_filter_chain_check")
      log_msg(if (all(chain$match %in% TRUE)) "  filter chain reproduced exactly, including the final row count"
              else "  WARNING: filter chain differs from filter_log.csv; see 02_filter_chain_check.csv")
    })
    
    
    ## ---- 4. Preparation -------------------------------------------------------
    run_step("4. Prepare analysis data", {
      prep <- prepare_pairs(dev_raw, spec, cfg)
      d <- prep$data
      x <- prep$filtered
      cand <- active_candidates(cfg)
      specs <- effect_specs(cfg)
      grids <- make_grids(d, specs, cfg)
      ## AUDIT FIX [M4] spatial site clusters for CV and bootstrap
      sm0 <- site_meta(d)
      sc <- site_clusters(sm0$site, sm0$lat, sm0$lon, cfg$site_cluster_km)
      d$site_cluster <- factor(sc[as.character(d$site)])
      write_tab(data.frame(site = names(sc), cluster = unname(sc), stringsAsFactors = FALSE), TAB, "03_site_clusters")
      log_msg(sprintf("  %d sites form %d clusters at %g km", length(sc), length(unique(sc)), cfg$site_cluster_km))
      write_tab(prep$steps, TAB, "03_preparation_steps")
      write_tab(prep$nonpositive, TAB, "03_nonpositive_by_site")
      write_tab(cand, TAB, "03_candidate_covariates")
      write_tab(do.call(rbind, lapply(names(grids), function(n) {
        data.frame(name = n, grid_min = min(grids[[n]]), grid_max = max(grids[[n]]), n_points = length(grids[[n]]))
      })), TAB, "03_effect_grids")
      log_msg(sprintf("  analysis data: %d pairs, %d sites, %d days, %d site-days (median %.0f pairs per site-day)",
                      nrow(d), nlevels(d$site), nlevels(d$day_f), nlevels(d$site_day),
                      stats::median(table(d$site_day))))
      for (k in seq_len(nrow(prep$steps))) log_msg(sprintf("    %-75s %d", prep$steps$step[k], prep$steps$rows_left[k]))
    }, critical = TRUE)
    
    
    ## ---- 5. Validation metrics and Pandora screening -------------------------
    run_step("5. Validation metrics and Pandora screening", {
      U <- cfg$units
      x$hour_bin <- sprintf("%02d-%02d", as.integer(floor(x$hour)), as.integer(floor(x$hour)) + 1L)
      x$sza_bin <- as.character(cut(x$sza, seq(0, 70, 10), include.lowest = TRUE))
      pb <- unique(stats::quantile(x$pandora / U, seq(0, 1, 0.2), names = FALSE))
      x$pandora_quintile <- as.character(cut(x$pandora / U, pb, include.lowest = TRUE))
      m_all <- metrics_by(x, NULL, U)
      write_tab(m_all, TAB, "04_metrics_overall")
      write_tab(metrics_by(x, "site", U), TAB, "04_metrics_by_site")
      write_tab(metrics_by(x, "month", U), TAB, "04_metrics_by_month")
      write_tab(metrics_by(x, "hour_bin", U), TAB, "04_metrics_by_solar_hour")
      write_tab(metrics_by(x, "sza_bin", U), TAB, "04_metrics_by_sza")
      write_tab(metrics_by(x, "pandora_quintile", U), TAB, "04_metrics_by_pandora_quintile")
      write_tab(metrics_cloud_thresholds(x, cfg$cloud_thresholds, U), TAB, "04_metrics_by_cloud_threshold")
      screening <- pandora_screening(x, cfg)
      write_tab(screening, TAB, "04_pandora_screening")
      m_site <- metrics_by(x, "site", U)
      site_tab <- merge(site_meta(x), m_site[, c("site", "n", "R", "IOA", "MBP", "MABP")], by = "site")
      site_tab <- merge(site_tab, screening[, c("site", "status")], by = "site", all.x = TRUE)
      write_tab(site_tab, TAB, "04_site_table")
      log_msg(sprintf("  all filtered pairs: N = %d, R = %.3f, IOA = %.3f, MBP = %.1f%%, MABP = %.1f%%",
                      m_all$n, m_all$R, m_all$IOA, m_all$MBP, m_all$MABP))
      log_msg(sprintf("  Pandora screening: %d ok, %d flagged, %d insufficient data",
                      sum(screening$status == "ok"), sum(screening$status == "flagged"),
                      sum(screening$status == "insufficient data")))
    })
    
    
    ## ---- 6. Descriptive figures ----------------------------------------------
    run_step("6. Descriptive figures", {
      n_sites <- length(unique(x$site))
      site_order <- site_tab$site[order(site_tab$lon)]
      x$pandora_u <- x$pandora / cfg$units
      save_plot_safe(function() plot_site_map(site_tab, paste("Pandora sites:", spec$label)),
                     FIG, "01_site_map", 11, 7, cfg)
      save_plot_safe(function() plot_coverage(x, site_order), FIG, "02_coverage", 12, max(6, 0.12 * n_sites + 2), cfg)
      save_plot_safe(function() plot_scatter_pairs(x, m_all, cfg$units, spec$label),
                     FIG, "03_scatter_tempo_vs_pandora", 7.5, 7, cfg)
      save_plot_safe(function() plot_logratio_hist(d), FIG, "04_response_distribution", 8, 5, cfg)
      save_plot_safe(function() plot_site_boxes(d, screening), FIG, "05_ratio_by_site", 8, max(6, 0.12 * n_sites + 2), cfg)
      save_plot_safe(function() plot_bland_altman(x, cfg$units), FIG, "06_bland_altman", 8.5, 6, cfg)
      bb_vars <- c("sza", "cloud", "albedo", "hour", "pbl", "hetero", "level", "time_days", "site_alt_m", "pandora_u")
      bb_labs <- c("Solar zenith angle (deg)", "Effective cloud fraction", "Surface albedo", "Local solar hour",
                   "A priori PBL height (km)", "log10 TEMPO neighbour SD", "log NO2 level (other pairs, same site-day)",
                   "Days since start", "Pandora altitude (m)", "Pandora NO2 itself (shows regression to the mean)")
      bb <- binned_bias(x, bb_vars, bb_labs, cfg$n_bins_desc)
      write_tab(bb, TAB, "04_binned_bias_one_factor")
      save_plot_safe(function() plot_binned_bias(bb, paste("One-factor-at-a-time bias:", spec$label)),
                     FIG, "07_binned_bias", 13, 9, cfg)
      save_plot_safe(function() plot_covariate_hist(d, cand), FIG, "08_covariate_distributions", 11, 7, cfg)
      save_plot_safe(function() plot_correlation(d, c("y", cand$var, "time_days"),
                                                 c("log ratio (y)", cand$name, "time")),
                     FIG, "09_covariate_correlation", 8, 7, cfg)
      save_plot_safe(function() plot_daily_bias(x), FIG, "10_daily_bias", 11, 5, cfg)
      save_plot_safe(function() plot_diurnal_month(x), FIG, "11_diurnal_by_month", 9, 5.5, cfg)
      save_plot_safe(function() plot_screening(screening, cfg), FIG, "12_pandora_screening", 8.5, 6.5, cfg)
    })
    
    
    ## ---- 7. Forward selection and main fit -----------------------------------
    run_step("7. Forward selection (Pearce) and main fit", {
      sel <- forward_select(d, cfg_main, verbose = TRUE)
      fit <- sel$fit
      fit_base <- sel$fit_base
      main_terms <- sel$terms
      log_msg("  error model: ", describe_error(sel$err),
              if (!is.null(fit$error_structure$engine)) paste0(" | fitted with ", fit$error_structure$engine) else "")
      log_msg("  selected: ", if (length(sel$selected)) paste(sel$selected, collapse = " -> ") else "none")
      write_tab(sel$path, TAB, "05_selection_path")
      write_tab(sel$trace, TAB, "05_selection_trace")
      ms <- rbind(model_summary(fit_base, d, "base (Pearce 3.2): site + day + season + weekday"),
                  model_summary(fit, d, "final (Pearce 3.3): base + selected covariates"))
      ms$r2_gain_vs_base <- ms$r2 - ms$r2[1]
      write_tab(ms, TAB, "05_model_summary")
      write_tab(term_table(fit), TAB, "05_term_table_final")
      write_tab(term_table(fit_base), TAB, "05_term_table_base")
      log_msg("  covariance used for intervals: ", vcov_source(fit))      # AUDIT FIX [Mo5]
      chk <- check_contributions(fit, d)
      log_msg(sprintf("  self-check, max |own prediction - predict.bam| = %.2e %s", chk,
                      if (chk < 1e-6) "(OK)" else "(WARNING: check term_contributions)"))
      log_msg(sprintf("  R2 base = %.3f, final = %.3f, gain = %.3f", ms$r2[1], ms$r2[2], ms$r2[2] - ms$r2[1]))
      saveRDS(fit, file.path(MOD, "main_fit.rds"))
      saveRDS(fit_base, file.path(MOD, "base_fit.rds"))
      utils::capture.output(summary(fit), file = file.path(MOD, "main_fit_summary.txt"))
      utils::capture.output(summary(fit_base), file = file.path(MOD, "base_fit_summary.txt"))
      save_plot_safe(function() plot_selection_trace(sel$trace, sel$path, cfg), FIG, "20_selection_trace", 9, 5.5, cfg)
    }, critical = TRUE)
    
    
    ## ---- 8. Effects -----------------------------------------------------------
    run_step("8. Effects (Pearce partial-effect plots)", {
      eff <- compute_effects(fit, grids, specs, cfg)
      bins <- partial_bins(fit, d, specs, cfg)
      rug <- rug_data(d, specs, intersect(specs$name, c(sel$selected, "time", "dow")))
      write_tab(eff, TAB, "06_effects_main")
      write_tab(bins, TAB, "06_partial_residual_bins")
      write_tab(effect_ranges(eff), TAB, "06_effect_ranges")
      save_plot_safe(function() plot_effects(eff[eff$name %in% sel$selected, ], bins, rug,
                                             paste("Covariate effects:", spec$label)),
                     FIG, "21_effects_covariates", 11, 8, cfg)
      save_plot_safe(function() plot_effects(eff[eff$name %in% c("time", "dow"), ], bins, rug,
                                             "Base terms: seasonal drift and weekly cycle"),
                     FIG, "22_effects_base_terms", 10, 4.5, cfg)
      surf <- compute_surface(fit, d, cfg)
      if (!is.null(surf)) {
        write_tab(surf, TAB, "06_sza_cloud_surface")
        save_plot_safe(function() plot_surface(surf), FIG, "23_sza_cloud_surface", 7.5, 6, cfg)
      }
    }, critical = TRUE)
    
    
    ## ---- 9. Importance, variance, diagnostics --------------------------------
    run_step("9. Term importance, variance decomposition, diagnostics", {
      if (length(sel$selected)) {
        write_tab(drop_one_table(sel$terms, sel$selected, d, cfg_main, sel$err), TAB, "07_drop_one_importance")
      }
      write_tab(variance_components(fit), TAB, "07_variance_components")
      vd <- variance_decomposition(fit, d)
      write_tab(vd, TAB, "07_variance_decomposition")
      rf <- residual_frame(fit, d)
      lag <- lag1_within_site_day(rf$resid, d$site_day, d$tempo_time, cfg$ar_max_gap_min)
      ## AUDIT FIX [Mo4] the adequacy of AR1 is judged on whitened residuals
      wr <- ar_whitened_residuals(fit, d, cfg)
      lagw <- lag1_within_site_day(wr, d$site_day, d$tempo_time, cfg$ar_max_gap_min)
      icc_raw <- site_day_anova(rf$resid, d$site_day)[["icc"]]
      icc_w <- site_day_anova(wr, d$site_day)[["icc"]]
      write_tab(data.frame(item = c("lag-1 autocorrelation of raw residuals within site-day",
                                    "lag-1 autocorrelation of whitened residuals (should be ~0)",
                                    "intra-site-day correlation of raw residuals",
                                    "intra-site-day correlation of whitened residuals (should be ~0)",
                                    "consecutive pairs used", "AR1 rho in the error model"),
                           value = c(lag[["rho"]], lagw[["rho"]], icc_raw, icc_w, lag[["n_pairs"]], sel$rho)),
                TAB, "07_residual_autocorrelation")
      vc_main <- variance_components(fit)
      write_tab(error_structure_table(fit, vc_main, settings$model_label), TAB, "07_error_structure")
      write_tab(data.frame(site_day = as.character(d$site_day), t = as.numeric(d$tempo_time), resid = rf$resid,
                           stringsAsFactors = FALSE), TAB, "07_residuals_for_scoring")
      write_tab(kcheck_table(fit), TAB, "07_k_check")
      cc <- tryCatch(concurvity_tables(d, cfg, sel$selected), error = function(e) {
        log_msg("  concurvity failed: ", conditionMessage(e)); NULL
      })
      if (!is.null(cc)) {
        write_tab(cc$full, TAB, "07_concurvity_full")
        write_tab(cc$pairwise, TAB, "07_concurvity_pairwise")
        save_plot_safe(function() plot_concurvity(cc$pairwise), FIG, "24_concurvity", 7.5, 6.5, cfg)
      }
      save_plot_safe(function() plot_resid_qq(rf), FIG, "25_residual_qq", 6, 5.5, cfg)
      save_plot_safe(function() plot_resid_patterns(rf), FIG, "26_residual_patterns", 9, 6.5, cfg)
      save_plot_safe(function() plot_resid_by_site(rf), FIG, "27_residuals_by_site", 8, max(6, 0.12 * nlevels(d$site) + 2), cfg)
      save_plot_safe(function() plot_variance_decomp(vd), FIG, "28_variance_decomposition", 8, 5, cfg)
    })
    
    
    ## ---- 10. Site offsets -----------------------------------------------------
    run_step("10. Site offsets and site-level drivers", {
      se <- site_effects(fit, cfg)
      se <- merge(se, site_meta(d)[, c("site", "lat", "lon", "alt_m", "alt_agl_approx_m", "median_pandora")],
                  by = "site", all.x = TRUE)
      ## AUDIT FIX [M3] surveyed instrument height above ground, if supplied
      if (file.exists(SITE_AGL_FILE)) {
        agl <- utils::read.csv(SITE_AGL_FILE, stringsAsFactors = FALSE)
        se$agl_m <- agl$agl_m[match(se$site, agl$site)]
      } else {
        log_msg("  NOTE: no ", basename(SITE_AGL_FILE), "; instrument height above ground not available")
      }
      se$screening <- if (!is.null(screening)) screening$status[match(se$site, screening$site)] else NA_character_
      se$screening[is.na(se$screening)] <- "not assessed"
      write_tab(se, TAB, "08_site_effects")
      write_tab(site_level_regression(se), TAB, "08_site_level_regression")
      ## AUDIT FIX [M8] in-model estimate of the height effect (not BLUP regression)
      if (!is.null(se$agl_m) && sum(is.finite(se$agl_m)) >= 5) {
        hv_site <- data.frame(site = se$site, value = se$agl_m / 100, stringsAsFactors = FALSE)
        sim_tab <- tryCatch(site_covariate_in_model(sel$terms, d, cfg_main, sel$err, hv_site,
                                                    "height above ground (per 100 m)"),
                            error = function(e) { log_msg("  in-model site covariate failed: ", conditionMessage(e)); NULL })
        write_tab(sim_tab, TAB, "08_site_covariate_in_model")
      } else {
        log_msg("  height-above-ground test skipped: supply ", basename(SITE_AGL_FILE), " (terrain-based approximation is unreliable)")
      }
      save_plot_safe(function() plot_site_effects(se), FIG, "29_site_effects", 8, max(6, 0.12 * nrow(se) + 2), cfg)
      save_plot_safe(function() plot_site_vs_covariates(se), FIG, "30_site_effects_vs_site_characteristics", 9, 7, cfg)
    })
    
    
    ## ---- 11. Sensitivity analyses --------------------------------------------
    if (RUN_SENSITIVITY && length(sel$selected)) run_step("11. Sensitivity analyses", {
      keep_names <- sel$selected
      take <- function(e, variant) {
        if (is.null(e)) return(NULL)
        e <- e[e$name %in% keep_names, , drop = FALSE]
        cbind(variant = variant, e, stringsAsFactors = FALSE)
      }
      variants <- list(take(eff, paste0("main: ", describe_error(sel$err, short = TRUE), ", leave-one-out level")))
      aic_rows <- data.frame(variant = paste("main:", describe_error(sel$err, short = TRUE)), aic = model_aic(fit),
                             n = nrow(d), stringsAsFactors = FALSE)
      ## AUDIT FIX [Mi6] AICs below mix AR1 and no-AR1 likelihoods: not comparable
      
      ## (a) heavy-tailed errors (bam does not combine scat with AR1)
      ft <- tryCatch(fit_model(sel$terms, d, cfg_main, family = mgcv::scat()),
                     error = function(e) { log_msg("  scaled-t fit failed: ", conditionMessage(e)); NULL })
      if (!is.null(ft)) {
        variants[[length(variants) + 1]] <- take(compute_effects(ft, grids, specs, cfg), "scaled-t errors (no AR1)")
        aic_rows <- rbind(aic_rows, data.frame(variant = "scaled-t errors (no AR1)", aic = model_aic(ft), n = nrow(d)))
        aic_rows$note <- "different error models (correlated vs independent): do not compare these AICs directly"
      }
      
      ## (b) drop Pandora sites flagged by the direct-sun / sky-scan screening
      flagged <- if (!is.null(screening)) screening$site[screening$status == "flagged"] else character(0)
      if (length(flagged)) {
        d2 <- d[!(as.character(d$site) %in% flagged), , drop = FALSE]
        f2 <- fit_with_ar(sel$terms, d2, cfg_main)
        variants[[length(variants) + 1]] <- take(compute_effects(f2, grids, specs, cfg),
                                                 sprintf("without %d flagged Pandora sites", length(flagged)))
      }
      
      ## (c) stricter cloud screening (curves for cloud limited to <= 0.1)
      d3 <- d[d$cloud <= 0.1, , drop = FALSE]
      f3 <- fit_with_ar(sel$terms, d3, cfg_main)
      e3 <- compute_effects(f3, grids, specs, cfg)
      e3 <- e3[!(e3$name == "cloud" & e3$x > 0.1), , drop = FALSE]
      variants[[length(variants) + 1]] <- take(e3, "cloud fraction <= 0.1")
      
      ## (d) Paul's level covariate, no2_avg = (TEMPO + Pandora)/2 (shares TEMPO noise)
      if ("level" %in% sel$selected) {
        d4 <- d
        d4$level <- ifelse(d4$no2_avg > 0, log(d4$no2_avg / cfg$units), NA_real_)
        d4 <- d4[is.finite(d4$level), , drop = FALSE]
        f4 <- fit_with_ar(sel$terms, d4, cfg_main)
        variants[[length(variants) + 1]] <- take(compute_effects(f4, grids, specs, cfg),
                                                 "level = log no2_avg (contains TEMPO noise)")
      }
      ## AUDIT FIX [M7] (f) the 'level' candidate forces a second pair per site-day;
      ##     refit on the larger sample that does not need it
      if ("level" %in% sel$selected) {
        cfg_nl <- cfg_main
        cfg_nl$level_covariate <- "none"
        d_nl <- prepare_pairs(dev_raw, spec, cfg_nl)$data
        f_nl <- fit_with_ar(setdiff(sel$terms, cand_term(cfg_main, "level")), d_nl, cfg_nl)
        variants[[length(variants) + 1]] <- take(compute_effects(f_nl, grids, specs, cfg),
                                                 sprintf("no level covariate (n = %d, %+d pairs)", nrow(d_nl), nrow(d_nl) - nrow(d)))
      }
      ## AUDIT FIX [C2] (g) hetero as originally supplied (contains own TEMPO value)
      if ("hetero" %in% sel$selected) {
        cfg_h <- cfg_main
        cfg_h$hetero_mode <- "original"
        d_h <- prepare_pairs(dev_raw, spec, cfg_h)$data
        f_h <- fit_with_ar(sel$terms, d_h, cfg_h)
        variants[[length(variants) + 1]] <- take(compute_effects(f_h, grids, specs, cfg),
                                                 "hetero including the site pixel (original definition)")
      }
      ## AUDIT FIX [M6] (h) Pandora reference restricted to high-quality readings
      cfg_hq <- cfg_main
      cfg_hq$pandora_min_frac_high <- 1
      d_hq <- prepare_pairs(dev_raw, spec, cfg_hq)$data
      f_hq <- fit_with_ar(sel$terms, d_hq, cfg_hq)
      variants[[length(variants) + 1]] <- take(compute_effects(f_hq, grids, specs, cfg),
                                               sprintf("Pandora high quality only (n = %d)", nrow(d_hq)))
      ## (i) site-day random effect as an extra bam term (about 2 h; run B fits
      ##     this structure properly, so it is off by default)
      if (isTRUE(settings$run_siteday_sensitivity) && identical(cfg_main$error_model, "ar1")) {
        f_sd <- fit_with_ar(c(sel$terms, 's(site_day, bs = "re")'), d, cfg_main)
        variants[[length(variants) + 1]] <- take(compute_effects(f_sd, grids, specs, cfg), "plus site-day random effect")
        new_row <- data.frame(variant = "plus site-day random effect", aic = model_aic(f_sd), n = nrow(d))
        if ("note" %in% names(aic_rows)) new_row$note <- "Gaussian AR1, rho re-estimated: compare with the main fit with care"
        aic_rows <- rbind(aic_rows, new_row)
        log_msg(sprintf("  site-day RE: AR1 rho %.3f -> %.3f", sel$rho, f_sd$AR1.rho %||% 0))
      }
      ## AUDIT FIX [M11] (j) NO2 level from the sky-scan column (independent of
      ##     direct-sun error). Own grid, because sky-scan columns are tropospheric.
      if ("level" %in% sel$selected && spec$name == "total") {
        cfg_sky <- cfg_main
        cfg_sky$level_covariate <- "sky_loo"
        d_sky <- tryCatch(prepare_pairs(dev_raw, spec, cfg_sky)$data, error = function(e) {
          log_msg("  sky-scan level failed: ", conditionMessage(e)); NULL })
        if (!is.null(d_sky)) {
          f_sky <- fit_with_ar(sel$terms, d_sky, cfg_sky)
          g_sky <- grids
          g_sky$level <- make_grids(d_sky, specs[specs$name == "level", , drop = FALSE], cfg)$level
          e_sky <- take(compute_effects(f_sky, g_sky, specs, cfg),
                        sprintf("level from Pandora sky scan (n = %d)", nrow(d_sky)))
          variants[[length(variants) + 1]] <- e_sky
          rl <- function(e) { z <- e[e$name == "level", ]; max(z$effect) - min(z$effect) }
          log_msg(sprintf("  level effect range: direct-sun LOO %.1f pp | sky-scan level %.1f pp",
                          rl(variants[[1]]), rl(e_sky)))
          ## (k) CONTROL: direct-sun level on exactly the pairs of (j). Separates
          ##     the effect of the level variable from the effect of the sample.
          d_same <- d[d$key %in% d_sky$key, , drop = FALSE]
          f_same <- fit_with_ar(sel$terms, d_same, cfg_main)
          e_same <- take(compute_effects(f_same, grids, specs, cfg),
                         sprintf("direct-sun level on the sky-scan pairs (n = %d)", nrow(d_same)))
          variants[[length(variants) + 1]] <- e_same
          lc <- data.frame(
            variant = c("main: direct-sun level, all pairs", "control: direct-sun level, sky-scan pairs",
                        "sky-scan level, sky-scan pairs"),
            level_variable = c("Pandora direct sun (leave-one-out)", "Pandora direct sun (leave-one-out)",
                               "Pandora sky scan (leave-one-out)"),
            n_pairs = c(nrow(d), nrow(d_same), nrow(d_sky)),
            level_effect_range_pp = c(rl(variants[[1]]), rl(e_same), rl(e_sky)),
            stringsAsFactors = FALSE)
          lc$interpretation <- c("", "differs from main: sample effect", "differs from control: level-variable effect")
          write_tab(lc, TAB, "09_level_effect_controls")
          log_msg(sprintf("  level control: direct-sun on sky pairs %.1f pp (sample effect %+.1f, level-variable effect %+.1f)",
                          rl(e_same), rl(e_same) - rl(variants[[1]]), rl(e_sky) - rl(e_same)))
        }
      }
      sens <- do.call(rbind, variants)
      write_tab(sens, TAB, "09_sensitivity_effects")
      write_tab(aic_rows, TAB, "09_sensitivity_aic")
      save_plot_safe(function() plot_effects_compare(sens, "variant", paste("Sensitivity of the effects:", spec$label)),
                     FIG, "31_sensitivity_effects", 12, 8.5, cfg)
      
      ## (e) absolute difference as response: keeps the pairs with TEMPO <= 0
      ##     that the log ratio must drop (effects in 1e15 molec/cm2)
      ## AUDIT FIX [M1] d had already dropped TEMPO <= 0; rebuild the sample
      ##     without that filter and estimate rho for this response
      d_sig <- prepare_pairs(dev_raw, spec, cfg, require_positive = FALSE)$data
      log_msg(sprintf("  difference response: %d pairs (%d with TEMPO <= 0)", nrow(d_sig), sum(d_sig$tempo <= 0)))
      fd <- fit_with_ar(sel$terms, d_sig, cfg_main, response = "diff_u")
      ed <- compute_effects(fd, grids, specs, cfg, scale = "identity")
      ed <- ed[ed$name %in% keep_names, , drop = FALSE]
      write_tab(ed, TAB, "09_effects_difference_response")
      save_plot_safe(function() plot_effects(ed, NULL, rug, "Sensitivity: response = TEMPO - Pandora",
                                             ylab = paste0("Change in TEMPO - Pandora (", UNITS_LAB, ")")),
                     FIG, "32_effects_difference_response", 11, 8, cfg)
    })
    
    
    ## ---- 12. Holdout validation ----------------------------------------------
    if (RUN_HOLDOUT) run_step("12. Holdout validation (rows never used in fitting)", {
      if (!nrow(sp$holdout)) {
        log_msg("  no holdout rows; skipped")
      } else {
        ph <- prepare_pairs(sp$holdout, spec, cfg, level_pool = prep$pool, min_pairs_site = 0L)
        hd <- ph$data
        write_tab(ph$steps, TAB, "10_holdout_preparation_steps")
        hv <- holdout_validation(fit, fit_base, hd, cfg, train = d)      # AUDIT FIX [M2]
        write_tab(hv$overall, TAB, "10_holdout_metrics")
        write_tab(hv$log_ratio, TAB, "10_holdout_log_ratio_rmse")
        write_tab(hv$by_site, TAB, "10_holdout_metrics_by_site")
        write_tab(data.frame(site_day = as.character(hd$site_day), t = as.numeric(hd$tempo_time),
                             resid = hd$y - predict_eta(fit, hd, include = "site"), stringsAsFactors = FALSE),
                  TAB, "10_holdout_residuals")
        save_plot_safe(function() plot_holdout(hv$pairs, cfg$units), FIG, "33_holdout_before_after", 11, 6, cfg)
        for (k in seq_len(nrow(hv$overall))) {
          log_msg(sprintf("  %-42s MBP = %6.1f%%  MABP = %5.1f%%  R = %.3f",
                          hv$overall$version[k], hv$overall$MBP[k], hv$overall$MABP[k], hv$overall$R[k]))
        }
      }
    })
    
    
    ## ---- 12b. Same model without site and day random effects ----------------
    ## Repeats forward selection and fitting with the base model reduced to the
    ## seasonal trend and weekly cycle (AR1 errors kept). Shows how much the
    ## random effects change the selected terms, the effect curves, and the
    ## out-of-sample performance.
    if (RUN_NO_RE_MODEL) run_step("12b. Same model without site and day random effects", {
      cfg_nore <- cfg_main
      cfg_nore$random_effects <- FALSE
      sel_nore <- forward_select(d, cfg_nore, verbose = TRUE)
      log_msg(sprintf("  without random effects: %s | selected: %s", describe_error(sel_nore$err),
                      if (length(sel_nore$selected)) paste(sel_nore$selected, collapse = " -> ") else "none"))
      write_tab(sel_nore$path, TAB, "09b_no_re_selection_path")
      write_tab(term_table(sel_nore$fit), TAB, "09b_no_re_term_table")
      
      ms_nore <- rbind(model_summary(fit_base, d, "with random effects: base (site + day + season + weekday)"),
                       model_summary(fit, d, "with random effects: base + selected covariates"),
                       model_summary(sel_nore$fit_base, d, "no random effects: base (season + weekday)"),
                       model_summary(sel_nore$fit, d, "no random effects: base + selected covariates"))
      write_tab(ms_nore, TAB, "09b_model_summary_with_vs_without_re")
      
      eff_nore <- compute_effects(sel_nore$fit, grids, specs, cfg)
      keep <- unique(c(sel$selected, sel_nore$selected, "time", "dow"))
      both <- rbind(cbind(model = "with site and day random effects", eff, stringsAsFactors = FALSE),
                    cbind(model = "without random effects", eff_nore, stringsAsFactors = FALSE))
      both <- both[both$name %in% keep, , drop = FALSE]
      write_tab(both, TAB, "09b_effects_with_vs_without_re")
      rng_nore <- merge(effect_ranges(eff)[, c("name", "range")],
                        effect_ranges(eff_nore)[, c("name", "range")],
                        by = "name", all = TRUE, suffixes = c("_with_re", "_without_re"))
      write_tab(rng_nore, TAB, "09b_effect_ranges_with_vs_without_re")
      save_plot_safe(function() plot_effects_compare(both, "model", "Effects with and without site and day random effects"),
                     FIG, "31b_effects_with_vs_without_re", 12, 8.5, cfg)
      
      if (!is.null(hd) && nrow(hd)) {
        hv_nore <- holdout_validation(sel_nore$fit, sel_nore$fit_base, hd, cfg, train = d)
        write_tab(hv_nore$overall, TAB, "09b_no_re_holdout_metrics")
      }
      log_msg(sprintf("  R2 with random effects = %.3f | without = %.3f (AICs use different error parameters, compare with care)",
                      ms$r2[2], ms_nore$r2[4]))
    })
    
    ## data passed to cross-validation and bootstrap workers: only the columns the model needs
    d_mc <- d[, intersect(model_columns(cfg), names(d)), drop = FALSE]
    
    
    ## ---- 13. Cross-validation (forward selection inside every training fold) --
    if (RUN_CV) run_step("13. Cross-validation with in-fold selection", {
      folds <- list()
      tasks <- list()
      n_site_folds <- min(CV_SITE_FOLDS, nlevels(d_mc$site))
      n_clu_folds  <- min(CV_SITE_FOLDS, nlevels(droplevels(d_mc$site_cluster)))
      for (r in seq_len(N_CV_REPEATS)) {
        fd_name <- sprintf("days_r%d", r)
        fs_name <- sprintf("sites_r%d", r)
        fw_name <- sprintf("weeks_r%d", r)
        fc_name <- sprintf("clusters_r%d", r)
        folds[[fd_name]] <- make_folds(format(d_mc$local_date), CV_DAY_FOLDS, cfg$seed + 1000L * r)
        folds[[fs_name]] <- make_folds(as.character(d_mc$site), n_site_folds, cfg$seed + 1000L * r + 1L)
        ## AUDIT FIX [M4] dependence-aware folds
        folds[[fw_name]] <- make_folds(week_id(d_mc$local_date), CV_WEEK_FOLDS, cfg$seed + 1000L * r + 2L)
        folds[[fc_name]] <- make_folds(as.character(d_mc$site_cluster), n_clu_folds, cfg$seed + 1000L * r + 3L)
        tasks[[length(tasks) + 1]] <- data.frame(scheme = "leave-weeks-out", repeat_id = r, fold = seq_len(CV_WEEK_FOLDS),
                                                 fold_set = fw_name, stringsAsFactors = FALSE)
        tasks[[length(tasks) + 1]] <- data.frame(scheme = "leave-site-clusters-out", repeat_id = r, fold = seq_len(n_clu_folds),
                                                 fold_set = fc_name, stringsAsFactors = FALSE)
        tasks[[length(tasks) + 1]] <- data.frame(scheme = "leave-days-out", repeat_id = r, fold = seq_len(CV_DAY_FOLDS),
                                                 fold_set = fd_name, stringsAsFactors = FALSE)
        tasks[[length(tasks) + 1]] <- data.frame(scheme = "leave-sites-out", repeat_id = r, fold = seq_len(n_site_folds),
                                                 fold_set = fs_name, stringsAsFactors = FALSE)
      }
      tasks <- do.call(rbind, tasks)
      log_msg(sprintf("  %d fold fits, each with its own forward selection, on %d core(s)", nrow(tasks), N_CORES))
      res <- parallel_apply(nrow(tasks), "cv_task_one", list(d = d_mc, cfg = cfg_mc, tasks = tasks, folds = folds),
                            N_CORES, FUNCTIONS_FILE)
      C <- collect_results(res)
      log_msg(sprintf("  CV tasks: %d ok, %d failed", C$n_ok, C$n_failed))
      if (!is.null(C$errors)) write_tab(C$errors, TAB, "11_cv_errors")
      if (C$n_ok > 0) {
        cv <- do.call(rbind, lapply(C$ok, function(r) r$row))
        cv$rmse_improvement_pct <- 100 * (1 - cv$rmse_selected / cv$rmse_base)
        cv_sum <- stats::aggregate(cbind(rmse_base, rmse_selected, rmse_improvement_pct, MABP_raw, MABP_base,
                                         MABP_selected, MBP_raw, MBP_selected) ~ scheme, data = cv, FUN = mean)
        write_tab(cv, TAB, "11_cv_folds")
        write_tab(cv_sum, TAB, "11_cv_summary")
        ## AUDIT FIX [Mi5] fold-to-fold spread, not only the mean
        write_tab(stats::aggregate(cbind(rmse_base, rmse_selected, MABP_raw, MABP_selected, MBP_selected) ~ scheme,
                                   data = cv, FUN = stats::sd), TAB, "11_cv_summary_sd_across_folds")
        save_plot_safe(function() plot_cv(cv), FIG, "34_cv_rmse", 9, 5, cfg)
        save_plot_safe(function() plot_cv_mabp(cv), FIG, "35_cv_mabp", 10, 5.5, cfg)
      }
    })
    
    
    ## ---- 14. Day-block bootstrap ---------------------------------------------
    if (RUN_BOOTSTRAP) run_step(sprintf("14. Block bootstrap (%d replicates, %d core(s))", N_BOOT, N_CORES), {
      ## AUDIT FIX [Mo7] reference sample for re-centring the bootstrap curves
      ref <- with_seed(cfg$seed, d_mc[sample.int(nrow(d_mc), min(nrow(d_mc), 20000L)),
                                      intersect(specs$var, names(d_mc)), drop = FALSE])
      sh <- list(d = d_mc, cfg = cfg_mc, seeds = cfg$seed + 100000L + seq_len(N_BOOT),
                 grids = grids, specs = specs, main_terms = main_terms, ref = ref)
      log_msg(sprintf("  bootstrap blocks: %s%s", cfg$boot_time_block,
                      if (isTRUE(cfg$boot_resample_sites)) " x site clusters" else ""))
      res <- parallel_apply(N_BOOT, "boot_one", sh, N_CORES, FUNCTIONS_FILE)
      B <- collect_results(res)
      log_msg(sprintf("  bootstrap: %d ok, %d failed", B$n_ok, B$n_failed))
      if (!is.null(B$errors)) write_tab(B$errors, TAB, "12_bootstrap_errors")
      if (B$n_ok > 0) {
        sf <- selection_frequency(B$ok, cfg)
        bsum <- summarise_boot_curves(stack_results(B$ok, "effects"))
        bs <- stack_results(B$ok, "sites")
        site_iv <- do.call(rbind, lapply(split(bs, bs$site), function(s) {
          data.frame(site = s$site[1], n = nrow(s), boot_q025 = stats::quantile(to_pct(s$est), 0.025, names = FALSE),
                     boot_median = stats::median(to_pct(s$est)), boot_q975 = stats::quantile(to_pct(s$est), 0.975, names = FALSE),
                     stringsAsFactors = FALSE)
        }))
        write_tab(sf, TAB, "12_bootstrap_selection_frequency")
        write_tab(bsum, TAB, "12_bootstrap_effect_bands")
        write_tab(site_iv, TAB, "12_bootstrap_site_intervals")
        save_plot_safe(function() plot_boot_bands(bsum[bsum$name %in% c(sel$selected, "time", "dow"), ], eff),
                       FIG, "36_bootstrap_effect_bands", 11, 8, cfg)
        save_plot_safe(function() plot_selection_freq(sf), FIG, "37_bootstrap_selection_frequency", 7, 4.5, cfg)
      }
    })
    
    
    ## ---- 15. Key results ------------------------------------------------------
    run_step("15. Key results summary", {
      pr <- function(df) utils::capture.output(print(df, digits = 3, row.names = FALSE))
      lines <- c(
        paste("TEMPO-Pandora GAM analysis:", spec$label),
        paste("Model:", settings$model_label),
        paste("Run finished:", format(Sys.time())),
        "",
        sprintf("Analysis pairs: %d | sites: %d | days: %d | site-days: %d",
                nrow(d), nlevels(d$site), nlevels(d$day_f), nlevels(d$site_day)),
        paste("Holdout split:", sp$split_type),
        if (!is.null(m_all)) sprintf("Raw agreement (filtered analysis pairs): R = %.3f, IOA = %.3f, MBP = %.1f%%, MABP = %.1f%%",
                                     m_all$R, m_all$IOA, m_all$MBP, m_all$MABP),
        "",
        paste("Error model:", describe_error(sel$err)),
        paste("Selected terms (in order):", if (length(sel$selected)) paste(sel$selected, collapse = " -> ") else "none"),
        sprintf("R2 base = %.3f | final = %.3f | gain from covariates = %.3f (Pearce's aggregate effect)",
                ms$r2[1], ms$r2[2], ms$r2[2] - ms$r2[1]),
        "",
        "Effect ranges inside the 1-99% data range (% change in TEMPO/Pandora):",
        pr(effect_ranges(eff)[, c("name", "min_effect", "x_at_min", "max_effect", "x_at_max", "range")])
      )
      if (!is.null(hv)) lines <- c(lines, "", "Holdout validation:", pr(hv$overall[, c("version", "n", "MBP", "MABP", "R", "IOA")]))
      if (!is.null(sel_nore)) {
        lines <- c(lines, "", paste("Without random effects, selected terms:",
                                    if (length(sel_nore$selected)) paste(sel_nore$selected, collapse = " -> ") else "none"))
      }
      if (!is.null(ms_nore)) lines <- c(lines, "Model fit with and without random effects:",
                                        pr(ms_nore[, c("model", "r2", "aic", "rho_ar1")]))
      if (!is.null(rng_nore)) lines <- c(lines, "Effect ranges (percentage points) with and without random effects:",
                                         pr(rng_nore))
      if (!is.null(hv_nore)) lines <- c(lines, "Holdout without random effects:",
                                        pr(hv_nore$overall[, c("version", "n", "MBP", "MABP", "R", "IOA")]))
      if (!is.null(cv_sum)) lines <- c(lines, "", "Cross-validation (means over folds):", pr(cv_sum))
      if (!is.null(sf)) lines <- c(lines, "", "Bootstrap selection frequency:", pr(sf))
      if (!is.null(lc)) lines <- c(lines, "", "NO2-level effect controls:", pr(lc[, c("variant", "n_pairs", "level_effect_range_pp")]))
      writeLines(lines, file.path(out$root, "key_results.txt"))
      cat(lines, sep = "\n")
    })
    
    results[[cmp]] <- list(label = spec$label, eff = eff, selected = sel$selected, metrics = m_all, model = ms)
    rm(dev_raw, full_raw, prep, d, x, d_mc)
    invisible(gc())
  }
  
  
  ## ---- Comparison across the two references ----------------------------------
  
  if (length(results) >= 2) {
    cmp_out <- make_out_dirs(OUT_ROOT, "comparison_total_vs_trop")
    set_log_file(file.path(cmp_out$log, "run_log.txt"))
    run_step("Comparison of direct-sun and sky-scan results", {
      eff_all <- do.call(rbind, lapply(names(results), function(k) {
        e <- results[[k]]$eff
        if (is.null(e)) return(NULL)
        cbind(comparison = results[[k]]$label, e, stringsAsFactors = FALSE)
      }))
      sel_any <- unique(unlist(lapply(results, `[[`, "selected")))
      write_tab(eff_all, cmp_out$tab, "effects_both_references")
      write_tab(do.call(rbind, lapply(names(results), function(k) cbind(comparison = results[[k]]$label, results[[k]]$metrics))),
                cmp_out$tab, "raw_metrics_both_references")
      write_tab(do.call(rbind, lapply(names(results), function(k) cbind(comparison = results[[k]]$label, results[[k]]$model))),
                cmp_out$tab, "model_summary_both_references")
      save_plot_safe(function() plot_effects_compare(eff_all[eff_all$name %in% c(sel_any, "time", "dow"), ], "comparison",
                                                     "Direct-sun vs sky-scan reference: same model, different answers?"),
                     cmp_out$fig, "effects_total_vs_trop", 12, 8.5, cfg)
    })
  }
  
  writeLines(utils::capture.output(utils::sessionInfo()), file.path(OUT_ROOT, "session_info.txt"))
  writeLines(c(paste("model:", settings$model_label), utils::capture.output(utils::str(settings))),
             file.path(OUT_ROOT, "settings_used.txt"))
  writeLines(utils::capture.output(utils::str(cfg)), file.path(OUT_ROOT, "config_used.txt"))
  manifest <- data.frame(file = list.files(OUT_ROOT, recursive = TRUE), stringsAsFactors = FALSE)
  utils::write.csv(manifest, file.path(OUT_ROOT, "manifest_of_outputs.csv"), row.names = FALSE)
  log_msg(sprintf("All done in %.1f minutes. Outputs in '%s'.",
                  as.numeric(difftime(Sys.time(), t_start, units = "mins")), normalizePath(OUT_ROOT)))
  invisible(list(results = results, out_root = normalizePath(OUT_ROOT), settings = settings))
}


## -----------------------------------------------------------------------------
## 13. Comparing two runs (compare_runs.R)
## -----------------------------------------------------------------------------
## Both runs use the same data, seeds, CV folds and bootstrap resamples, so
## their results can be compared pair by pair. Criteria, in order:
##   1. Holdout log score: joint Gaussian log density of each held-out
##      site-day's residuals under the run's own error model (strictly proper
##      score; rewards the dependence structure that is actually present).
##   2. In-sample error structure: conditional log-likelihood of the dev
##      residuals, and correlation left in the whitened residuals.
##   3. Point prediction: holdout log-ratio RMSE and paired CV RMSE.
##   4. Honesty of model CIs: bootstrap band width / model band width (1 = honest).

read_run_table <- function(run_dir, name) {
  f <- file.path(run_dir, "tables", paste0(name, ".csv"))
  if (file.exists(f)) utils::read.csv(f, stringsAsFactors = FALSE) else NULL
}

## Joint Gaussian log density of residuals grouped by site-day:
## Cov = sigma2 * rho^|i - j| + common_var (rho = 0 gives the site-day model).
grouped_gaussian_loglik <- function(res, sigma2, rho, common_var) {
  res <- res[is.finite(res$resid), , drop = FALSE]
  res <- res[order(res$site_day, res$t), , drop = FALSE]
  idx <- split(seq_len(nrow(res)), res$site_day)
  ll <- vapply(idx, function(i) {
    n <- length(i)
    S <- sigma2 * rho^abs(outer(seq_len(n), seq_len(n), "-")) + common_var
    L <- chol(S)
    z <- backsolve(L, res$resid[i], transpose = TRUE)
    -0.5 * (n * log(2 * pi) + 2 * sum(log(diag(L))) + sum(z^2))
  }, numeric(1))
  c(loglik = sum(ll), n_pairs = nrow(res), per_pair = sum(ll) / nrow(res))
}

## Pair-by-pair difference of two runs' CV folds (identical folds in both runs).
paired_cv <- function(cv_a, cv_b) {
  if (is.null(cv_a) || is.null(cv_b)) return(NULL)
  k <- c("scheme", "repeat_id", "fold")
  m <- merge(cv_a[, c(k, "rmse_selected", "MABP_selected")], cv_b[, c(k, "rmse_selected", "MABP_selected")],
             by = k, suffixes = c("_A", "_B"))
  if (!nrow(m)) return(NULL)
  m$rmse_diff_B_minus_A <- m$rmse_selected_B - m$rmse_selected_A
  do.call(rbind, lapply(split(m, m$scheme), function(z) {
    data.frame(scheme = z$scheme[1], n_folds = nrow(z),
               rmse_A = mean(z$rmse_selected_A), rmse_B = mean(z$rmse_selected_B),
               mean_diff_B_minus_A = mean(z$rmse_diff_B_minus_A),
               se_diff = stats::sd(z$rmse_diff_B_minus_A) / sqrt(nrow(z)),
               share_folds_B_better = mean(z$rmse_diff_B_minus_A < 0),
               MABP_A = mean(z$MABP_selected_A), MABP_B = mean(z$MABP_selected_B),
               stringsAsFactors = FALSE)
  }))
}

## Median ratio of bootstrap to model band width over all effect grids.
band_ratio <- function(eff, boot) {
  if (is.null(eff) || is.null(boot)) return(NA_real_)
  m <- merge(eff, boot, by = c("name", "point"))
  w_model <- m$effect_hi - m$effect_lo
  ok <- is.finite(w_model) & w_model > 0
  stats::median((m$q975 - m$q025)[ok] / w_model[ok])
}

compare_tempo_runs <- function(dir_a, dir_b, out_dir, label_a = "A", label_b = "B", cfg = default_config()) {
  for (d0 in c(dir_a, dir_b)) if (!dir.exists(file.path(d0, "tables"))) stop("no tables/ folder in ", d0, call. = FALSE)
  dir.create(file.path(out_dir, "tables"), recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(out_dir, "figures"), recursive = TRUE, showWarnings = FALSE)
  set_log_file(file.path(out_dir, "compare_log.txt"))
  log_msg("Comparing ", label_a, " (", dir_a, ") with ", label_b, " (", dir_b, ")")
  R <- list(A = dir_a, B = dir_b)
  tab <- function(run, name) read_run_table(R[[run]], name)
  lab <- c(A = label_a, B = label_b)
  
  ## ---- 1-2. log scores -------------------------------------------------------
  score <- function(run, which) {
    es <- tab(run, "07_error_structure")
    res <- tab(run, if (which == "holdout") "10_holdout_residuals" else "07_residuals_for_scoring")
    if (is.null(es) || is.null(res)) return(c(loglik = NA, n_pairs = NA, per_pair = NA))
    ## held-out days have no fitted day offset, so its variance joins the common part
    common <- es$tau2 + if (which == "holdout") es$sd_day^2 else 0
    grouped_gaussian_loglik(res, es$sigma2, es$rho, common)
  }
  sc <- lapply(c("A", "B"), function(r) rbind(holdout = score(r, "holdout"), dev = score(r, "dev")))
  names(sc) <- c("A", "B")
  ms <- lapply(c("A", "B"), function(r) tab(r, "05_model_summary"))
  names(ms) <- c("A", "B")
  edf <- vapply(ms, function(m) if (is.null(m)) NA_real_ else m$edf_total[nrow(m)], numeric(1))
  caic <- vapply(c("A", "B"), function(r) -2 * sc[[r]]["dev", "loglik"] + 2 * (edf[[r]] + 2), numeric(1))
  
  ra <- lapply(c("A", "B"), function(r) tab(r, "07_residual_autocorrelation"))
  names(ra) <- c("A", "B")
  ra_val <- function(r, pattern) {
    z <- ra[[r]]
    if (is.null(z)) return(NA_real_)
    v <- z$value[grepl(pattern, z$item, fixed = TRUE)]
    if (length(v)) v[1] else NA_real_
  }
  
  ## ---- 3. point prediction ---------------------------------------------------
  hl <- lapply(c("A", "B"), function(r) tab(r, "10_holdout_log_ratio_rmse"))
  names(hl) <- c("A", "B")
  hm <- lapply(c("A", "B"), function(r) tab(r, "10_holdout_metrics"))
  names(hm) <- c("A", "B")
  get_hold <- function(r, version, col, from = hm, key = "version") {
    z <- from[[r]]
    if (is.null(z) || !all(c(col, key) %in% names(z))) return(NA_real_)
    v <- z[[col]][z[[key]] == version]
    if (length(v)) v[1] else NA_real_
  }
  pcv <- paired_cv(tab("A", "11_cv_folds"), tab("B", "11_cv_folds"))
  
  ## ---- 4. CI honesty -----------------------------------------------------------
  eff <- lapply(c("A", "B"), function(r) tab(r, "06_effects_main"))
  boot <- lapply(c("A", "B"), function(r) tab(r, "12_bootstrap_effect_bands"))
  names(eff) <- names(boot) <- c("A", "B")
  br <- vapply(c("A", "B"), function(r) band_ratio(eff[[r]], boot[[r]]), numeric(1))
  
  ## ---- criteria table ------------------------------------------------------------
  crit <- data.frame(
    criterion = c("Holdout log score per pair (higher = better)",
                  "Dev conditional log-likelihood per pair (higher = better)",
                  "Dev conditional AIC = -2 logLik + 2 (edf + 2) (lower = better)",
                  "Lag-1 autocorrelation of whitened residuals (closer to 0 = better)",
                  "Intra-site-day correlation of whitened residuals (closer to 0 = better)",
                  "Holdout log-ratio RMSE, covariates + site (lower = better)",
                  "Holdout MABP %, covariates + site (lower = better)",
                  "Holdout MABP %, covariates only (lower = better)",
                  "Bootstrap / model CI width, median (closer to 1 = more honest model CIs)"),
    A = c(sc$A["holdout", "per_pair"], sc$A["dev", "per_pair"], caic[["A"]],
          ra_val("A", "lag-1 autocorrelation of whitened"), ra_val("A", "intra-site-day correlation of whitened"),
          get_hold("A", "covariates + site", "rmse_log_ratio", hl, "prediction"),
          get_hold("A", "corrected: covariates + site", "MABP"), get_hold("A", "corrected: covariates only", "MABP"),
          br[["A"]]),
    B = c(sc$B["holdout", "per_pair"], sc$B["dev", "per_pair"], caic[["B"]],
          ra_val("B", "lag-1 autocorrelation of whitened"), ra_val("B", "intra-site-day correlation of whitened"),
          get_hold("B", "covariates + site", "rmse_log_ratio", hl, "prediction"),
          get_hold("B", "corrected: covariates + site", "MABP"), get_hold("B", "corrected: covariates only", "MABP"),
          br[["B"]]),
    stringsAsFactors = FALSE)
  better_rule <- c("max", "max", "min", "abs0", "abs0", "min", "min", "min", "to1")
  crit$better <- mapply(function(a, b, rule) {
    if (!is.finite(a) || !is.finite(b)) return("n/a")
    s <- switch(rule, max = b - a, min = a - b, abs0 = abs(a) - abs(b), to1 = abs(a - 1) - abs(b - 1))
    if (abs(s) < 1e-9) "tie" else if (s > 0) label_b else label_a
  }, crit$A, crit$B, better_rule)
  names(crit)[2:3] <- c(label_a, label_b)
  write_tab(crit, file.path(out_dir, "tables"), "comparison_criteria")
  if (!is.null(pcv)) write_tab(pcv, file.path(out_dir, "tables"), "comparison_cv_paired")
  
  ## ---- effects, ranges, selection, level controls ---------------------------------
  if (!is.null(eff$A) && !is.null(eff$B)) {
    ea <- merge(eff$A, boot$A[, c("name", "point", "q025", "q975")], by = c("name", "point"), all.x = TRUE)
    eb <- merge(eff$B, boot$B[, c("name", "point", "q025", "q975")], by = c("name", "point"), all.x = TRUE)
    ea$model <- label_a
    eb$model <- label_b
    keep <- intersect(names(ea), names(eb))
    ee <- rbind(ea[, keep], eb[, keep])
    write_tab(ee, file.path(out_dir, "tables"), "comparison_effects")
    rng <- merge(tab("A", "06_effect_ranges")[, c("name", "range")], tab("B", "06_effect_ranges")[, c("name", "range")],
                 by = "name", all = TRUE, suffixes = paste0("_", c(label_a, label_b)))
    write_tab(rng, file.path(out_dir, "tables"), "comparison_effect_ranges")
    p <- ggplot2::ggplot(ee, ggplot2::aes(x = x, y = effect, colour = model, fill = model)) +
      ggplot2::geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) +
      ggplot2::geom_ribbon(ggplot2::aes(ymin = q025, ymax = q975), alpha = 0.18, colour = NA) +
      ggplot2::geom_line(linewidth = 0.8) +
      ggplot2::facet_wrap(~ xlab, scales = "free") +
      ggplot2::labs(x = NULL, y = "Effect on TEMPO/Pandora (%)", colour = NULL, fill = NULL,
                    title = paste("Effect curves:", label_a, "vs", label_b),
                    subtitle = "Lines: estimates. Bands: each run's block-bootstrap 95% interval.") +
      ggplot2::theme_bw(base_size = 10) + ggplot2::theme(legend.position = "bottom")
    save_plot_safe(function() p, file.path(out_dir, "figures"), "effects_A_vs_B", 12, 8.5, cfg)
  }
  sel <- lapply(c("A", "B"), function(r) tab(r, "12_bootstrap_selection_frequency"))
  if (!is.null(sel[[1]]) && !is.null(sel[[2]])) {
    write_tab(merge(sel[[1]][, c("term", "frequency")], sel[[2]][, c("term", "frequency")], by = "term", all = TRUE,
                    suffixes = paste0("_", c(label_a, label_b))),
              file.path(out_dir, "tables"), "comparison_selection_frequency")
  }
  lcs <- lapply(c("A", "B"), function(r) tab(r, "09_level_effect_controls"))
  if (!is.null(lcs[[1]]) && !is.null(lcs[[2]])) {
    lcs[[1]]$model <- label_a
    lcs[[2]]$model <- label_b
    write_tab(rbind(lcs[[1]], lcs[[2]]), file.path(out_dir, "tables"), "comparison_level_controls")
  }
  
  ## ---- verdict (pre-specified rule) ------------------------------------------------
  w <- function(i) crit$better[i]
  primary <- w(1)
  structure_ok <- all(c(w(4), w(5)) %in% c(label_b, "tie"))
  pred_rel <- (crit[[label_b]][6] - crit[[label_a]][6]) / crit[[label_a]][6]
  pred_not_worse <- is.finite(pred_rel) && pred_rel <= 0.01
  verdict <- if (identical(primary, label_b) && structure_ok && pred_not_worse) {
    sprintf("%s is preferred: better out-of-sample log score, cleaner whitened residuals, and point prediction not worse (%+.1f%% holdout RMSE).",
            label_b, 100 * pred_rel)
  } else if (identical(primary, label_a)) {
    sprintf("%s is preferred: better out-of-sample log score.", label_a)
  } else {
    "No clear winner on the pre-specified rule; see the criteria table."
  }
  pr <- function(df) utils::capture.output(print(df, digits = 4, row.names = FALSE))
  lines <- c(paste("Comparison:", label_a, "vs", label_b), paste("Made:", format(Sys.time())), "",
             "Criteria:", pr(crit), "",
             if (!is.null(pcv)) c("Paired cross-validation (same folds in both runs):", pr(pcv), "") else NULL,
             "Verdict (rule: primary = holdout log score; also needs cleaner whitened residuals and",
             "holdout RMSE no more than 1% worse):", verdict, "",
             "Notes:",
             "- Point predictions for new days cannot use a site-day offset, so A and B are expected to predict",
             "  similarly; the error model matters mainly for uncertainty, model selection and weighting.",
             "- Log scores treat site-days as independent; site-days on the same day share the day offset.",
             "- The two runs use different fitting engines (bam/fREML vs gam/REML on transformed data).")
  writeLines(lines, file.path(out_dir, "comparison_report.txt"))
  cat(lines, sep = "\n")
  invisible(list(criteria = crit, cv = pcv, verdict = verdict))
}