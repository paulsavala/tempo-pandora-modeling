# ---- Marginal effects for the raw-log-AMF model with block-bootstrap 95% bands
# Run from the repository root after analysis/sensitivity/amf_built_raw_vs_dev.R, in the same session
# (needs d, cfg, others, fits, RUN and the pipeline functions).
# Same scheme as the pipeline: resample calendar weeks and sites with replacement, refit the fixed formula,
# re-centre each replicate's curves on the original data, take the 2.5% and 97.5% quantiles.
library(parallel)
B       <- 100                                   # replicates (the pipeline used 100; 500 is better for the final figure)
n_cores <- max(1, detectCores() - 2)             # forked workers (macOS/Linux)
terms_raw <- c(base_terms(cfg), "s(log_amf, k = 4)", "s(built_dev, k = 4)", others)
vars <- c(log_amf = "log TEMPO tropospheric AMF", level = "log NO2 level (Pmolec cm-2)", built_dev = "Built-up fraction minus site mean",
          cloud = "Effective cloud fraction", pbl = "Boundary-layer height (km)", hour = "Local solar time (h)",
          albedo = "Surface reflectivity (GLER)", hetero = "log10 SD of surrounding TEMPO pixels")

# Fixed x grids (1st-99th percentile) and a curve function that re-centres on the ORIGINAL data
grids <- setNames(lapply(names(vars), function(v) seq(quantile(d[[v]], .01), quantile(d[[v]], .99), length.out = 100)), names(vars))
curves_of <- function(f) bind_rows(lapply(names(vars), function(v) {
  sm <- f$smooth[[match(paste0("s(", v, ")"), sapply(f$smooth, `[[`, "label"))]]; b <- coef(f)[sm$first.para:sm$last.para]
  est <- drop(mgcv::PredictMat(sm, setNames(data.frame(grids[[v]]), v)) %*% b)
  tibble(v = v, x = grids[[v]], est = est - mean(drop(mgcv::PredictMat(sm, d[v]) %*% b)))
}))

# Bootstrap: weeks x spatial site clusters (sites within 25 km resampled together, as in the pipeline run RUN)
clusters <- read.csv(file.path(RUN, "tables", "03_site_clusters.csv"), stringsAsFactors = FALSE)
db0   <- d %>% mutate(local_date = as.Date(as.character(day_f)),
                      site_cluster = clusters$cluster[match(as.character(site), clusters$site)])
stopifnot(!anyNA(db0$site_cluster))
seeds <- { set.seed(20261120); sample.int(1e9, B) }
t0 <- Sys.time()
boot <- bind_rows(mclapply(seq_len(B), function(i) {
  set.seed(seeds[i])
  db <- resample_blocks(db0, time_block = "week", resample_sites = TRUE)
  tryCatch(curves_of(fit_with_error(terms_raw, db, cfg)$fit) %>% mutate(rep = i), error = function(e) NULL)
}, mc.cores = n_cores))
cat("bootstrap:", n_distinct(boot$rep), "of", B, "replicates ok in", round(difftime(Sys.time(), t0, units = "mins"), 1), "min\n")
dir.create("results/sensitivity", recursive = TRUE, showWarnings = FALSE)
saveRDS(boot, "results/sensitivity/raw_amf_bootstrap_curves.rds")     # so the plot can be redrawn without rerunning

# Main-fit curves + bootstrap percentile bands, plotted as in the paper figure (solid estimate, dashed 95% band)
if (!exists("fits") || is.null(fits$raw_amf_only)) {                # fit the main model if this session lacks it
  if (!exists("fits")) fits <- list()
  fits$raw_amf_only <- fit_with_error(terms_raw, d, cfg)$fit
}
main  <- curves_of(fits$raw_amf_only)
bands <- boot %>% group_by(v, x) %>% summarise(lo = quantile(est, 0.025), hi = quantile(est, 0.975), .groups = "drop")
main %>% left_join(bands, by = c("v", "x")) %>% mutate(variable = factor(vars[v], vars)) %>%
  ggplot(aes(x)) + geom_hline(yintercept = 0, colour = "grey60") +
  geom_line(aes(y = 100 * (exp(est) - 1)), linewidth = 0.7) +
  geom_line(aes(y = 100 * (exp(lo) - 1)), linetype = "dashed", linewidth = 0.4) +
  geom_line(aes(y = 100 * (exp(hi) - 1)), linetype = "dashed", linewidth = 0.4) +
  facet_wrap(~ variable, scales = "free", ncol = 2, strip.position = "bottom") +
  labs(x = NULL, y = "Marginal effect on TEMPO/Pandora (%)") +
  theme_bw() + theme(strip.placement = "outside", strip.background = element_blank(), panel.grid.minor = element_blank())
