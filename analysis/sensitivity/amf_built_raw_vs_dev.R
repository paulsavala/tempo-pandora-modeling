## =============================================================================
##  amf_built_raw_vs_dev.R  -  Does it matter whether AMF and built-up enter as raw values
##                             or as deviations from the site average?
##  Run from the repository root:  source("analysis/sensitivity/amf_built_raw_vs_dev.R")   (needs dplyr, tidyr, ggplot2, mgcv, nanoparquet)
##
##  Refits the selected model B formula (no re-selection) on exactly the same pairs, same site-day error model:
##    current : s(amf_dev)            + s(built_dev)                 (as fitted)
##    raw     : s(log_amf)            + s(built_raw)                 (what a user could plug in directly)
##    mundlak : s(log_amf) + s(amf_mean) + s(built_raw) + s(built_mean)   (raw value + site average)
##  In 'mundlak' the raw-value smooth carries the WITHIN-site effect and the site-average smooth (k = 3, so at
##  most a gentle curve over 15 site values) carries the difference between the BETWEEN-site and within-site
##  effects. If the site-average slope is ~0, the raw version is fine: within and between effects agree.
##  Each fit takes about as long as one model fit in the pipeline (whole script ~10-15 min on the 15-site data).
## =============================================================================
library(dplyr); library(tidyr); library(ggplot2)
source("model/tempo_pandora_functions.R")

RUN  <- "results/full/total"                                       # run whose main fit is reused (or results/sample/total)
DATA <- "data/full/model_total.parquet"                         # (or data/sample/model_total.parquet)
RUN_LOSO <- FALSE                                                 # leave-one-site-out check (slow: 15 fits per model)

# ---- Data: the main fit's own model frame, plus the raw values rebuilt from the site averages
fit0 <- readRDS(file.path(RUN, "models", "main_fit.rds"))
cfg  <- default_config(); cfg$error_model <- "site_day"; cfg$k_time <- 12L
site_means <- as.data.frame(nanoparquet::read_parquet(DATA)) %>% group_by(site) %>%
  summarise(amf_mean = mean(log(amf_trop) - amf_dev), built_mean = mean(built_frac_pix - built_dev), .groups = "drop")
# fit0$model$y is the quasi-demeaned response used inside the fit, so rebuild the raw log ratio:
# y = full prediction (original covariates) + saved residual. Rows are in the same order (checked).
res0 <- read.csv(file.path(RUN, "tables", "07_residuals_for_scoring.csv"))
stopifnot(nrow(res0) == nrow(fit0$model), all(sub("_\\d{4}-\\d{2}-\\d{2}$", "", res0$site_day) == as.character(fit0$model$site)))
d <- fit0$model %>% mutate(y = as.numeric(predict(fit0, fit0$model)) + res0$resid,
                           site = as.character(site)) %>% left_join(site_means, by = "site") %>%
  mutate(log_amf = amf_dev + amf_mean, built_raw = built_dev + built_mean,
         site = factor(site), day_f = factor(day_f), site_day = factor(paste(site, day_f, sep = "_")))
stopifnot(!anyNA(d$amf_mean), !anyNA(d$built_mean))

# How much of each variable's variation is between sites (what the raw version adds)?
d %>% summarise(across(c(log_amf, built_raw), list(
  between_sd = ~ sd(ave(.x, site)), within_sd = ~ sd(.x - ave(.x, site))))) %>% print()

# ---- Fit the three versions with the same terms otherwise
others <- c('s(level, k = 6)', 's(cloud, k = 5)', 's(pbl, k = 5)', 's(hour, k = 6)', 's(albedo, k = 5)', 's(hetero, k = 5)')
versions <- list(
  current = c("s(amf_dev, k = 4)", "s(built_dev, k = 4)"),
  raw     = c("s(log_amf, k = 4)", "s(built_raw, k = 4)"),
  mundlak = c("s(log_amf, k = 4)", "s(amf_mean, k = 3)", "s(built_raw, k = 4)", "s(built_mean, k = 3)"))
fits <- lapply(versions, function(v) fit_with_error(c(base_terms(cfg), v, others), d, cfg)$fit)

# Linear predictor from the fitted terms (parametric terms included), optionally without site/day effects
eta <- function(f, nd, re = TRUE) {
  nd$site <- factor(if (re) as.character(nd$site) else levels(f$model$site)[1], levels(f$model$site))
  nd$day_f <- factor(if (re) as.character(nd$day_f) else levels(f$model$day_f)[1], levels(f$model$day_f))
  as.numeric(predict(f, nd, exclude = if (re) character(0) else c("s(site)", "s(day_f)")))
}

# ---- Comparison: fit, how much the site effects shrink, and the in-sample covariates-only fit
# slope of a fitted smooth against its variable (a linear summary; fine when edf is near 1)
term_slope <- function(f, v) {
  lab <- paste0("s(", v, ")"); if (!lab %in% sapply(f$smooth, `[[`, "label")) return(NA_real_)
  unname(coef(lm(predict(f, d, type = "terms")[, lab] ~ d[[v]]))[2])
}
summ <- lapply(names(fits), function(m) {
  f <- fits[[m]]; st <- summary(f)$s.table
  va <- if (m == "current") "amf_dev" else "log_amf"; vb <- if (m == "current") "built_dev" else "built_raw"
  tibble(model = m, aic = model_aic(f),
         r2_full = cor(d$y, eta(f, d))^2,
         r2_covariates_only = 1 - mean((d$y - eta(f, d, re = FALSE))^2) / var(d$y),   # no site/day effect: new-site use
         sd_site = { sm <- f$smooth[[match("s(site)", sapply(f$smooth, `[[`, "label"))]]
                     sd(coef(f)[sm$first.para:sm$last.para]) },                        # spread of the site offsets
         edf_amf = st[paste0("s(", va, ")"), "edf"], slope_amf_within = term_slope(f, va),
         slope_amf_between_minus_within = term_slope(f, "amf_mean"),
         edf_built = st[paste0("s(", vb, ")"), "edf"], slope_built_within = term_slope(f, vb),
         slope_built_between_minus_within = term_slope(f, "built_mean"))
}) %>% bind_rows() %>% mutate(d_aic = aic - aic[model == "current"])
print(mutate(summ, across(where(is.double), ~ round(.x, 4))), width = Inf)

# ---- Effect curves: AMF and built-up in each version, plotted against the within-site deviation
#  (each curve is evaluated at its own site's average, so the x axes are comparable)
curve_of <- function(f, v, x_dev) {
  sm <- f$smooth[[match(paste0("s(", v, ")"), sapply(f$smooth, `[[`, "label"))]]
  x <- x_dev + if (v %in% c("log_amf", "built_raw")) mean(d[[if (v == "log_amf") "amf_mean" else "built_mean"]]) else 0
  b <- coef(f)[sm$first.para:sm$last.para]
  est <- drop(mgcv::PredictMat(sm, setNames(data.frame(x), v)) %*% b)
  est - mean(drop(mgcv::PredictMat(sm, d[v]) %*% b))
}
grid_amf <- seq(quantile(d$amf_dev, .01), quantile(d$amf_dev, .99), length.out = 60)
grid_blt <- seq(quantile(d$built_dev, .01), quantile(d$built_dev, .99), length.out = 60)
curves <- bind_rows(lapply(names(fits), function(m) {
  va <- if (m == "current") "amf_dev" else "log_amf"; vb <- if (m == "current") "built_dev" else "built_raw"
  bind_rows(tibble(model = m, variable = "AMF (log, minus site average)", x = grid_amf, est = curve_of(fits[[m]], va, grid_amf)),
            tibble(model = m, variable = "Built-up fraction (minus site average)", x = grid_blt, est = curve_of(fits[[m]], vb, grid_blt)))
}))
print(ggplot(curves, aes(x, 100 * (exp(est) - 1), colour = model)) + geom_hline(yintercept = 0, colour = "grey60") +
        geom_line(linewidth = 0.8) + facet_wrap(~ variable, scales = "free_x") +
        labs(x = "value minus the site's average", y = "Marginal effect on TEMPO/Pandora (%)", colour = NULL,
             title = "Raw vs within-site versions of AMF and built-up") + theme_bw())

# ---- Site offsets: does the raw version move between-site differences out of the site effects?
site_off <- lapply(names(fits), function(m) {
  f <- fits[[m]]; sm <- f$smooth[[match("s(site)", sapply(f$smooth, `[[`, "label"))]]
  tibble(model = m, site = levels(f$model$site), offset = coef(f)[sm$first.para:sm$last.para])
}) %>% bind_rows() %>% pivot_wider(names_from = model, values_from = offset) %>% left_join(site_means, by = "site")
print(mutate(site_off, across(where(is.double), ~ round(.x, 3))), n = Inf)
print(ggplot(site_off, aes(current, raw, label = site)) + geom_abline(colour = "grey60") + geom_point() +
        geom_text(size = 2.5, vjust = -0.6) + labs(x = "site offset, current model", y = "site offset, raw model") + theme_bw())

# ---- Optional: leave-one-site-out prediction without a site effect (the honest version of r2_covariates_only)
if (RUN_LOSO) {
  loso <- lapply(levels(d$site), function(s) {
    tr <- droplevels(filter(d, site != s)); te <- filter(d, site == s)
    sapply(versions, function(v) {
      f <- fit_with_error(c(base_terms(cfg), v, others), tr, cfg)$fit
      sqrt(mean((te$y - eta(f, te, re = FALSE))^2))
    }) %>% t() %>% as_tibble() %>% mutate(site = s, n = nrow(te))
  }) %>% bind_rows()
  print(loso)
  loso %>% summarise(across(names(versions), ~ sqrt(weighted.mean(.x^2, n)))) %>% print()   # pooled RMSE (log scale)
}
