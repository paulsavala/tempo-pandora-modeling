## =============================================================================
##  paper_results.R  -  Results-section tables and marginal-effect figure for a model-B run
##  Run from the repository root. Set RUN below (the run's "total" folder), then source() or step through.
##  Needs dplyr, tidyr, ggplot2, mgcv (to read the saved fit for the rug).
##
##  Table 1: selected covariates (selection order, edf, F, p, importance, variance share, effect range, bootstrap)
##  Table 2: base terms and random effects (numbers for the model-specification table)
##  Figure : marginal effect of each selected covariate, 100 * (exp(s(x)) - 1), with block-bootstrap 95% bands
##  Outputs go to RUN/paper/ (CSV tables + PNG figure).
## =============================================================================
library(dplyr); library(tidyr); library(ggplot2)

RUN  <- "results/full/total"                                     # or "results/sample/total" for the sample run
SAVE <- file.path(RUN, "paper"); dir.create(SAVE, showWarnings = FALSE)
tab  <- function(f) read.csv(file.path(RUN, "tables", paste0(f, ".csv")), stringsAsFactors = FALSE)
fmt_p <- function(p) ifelse(p < 0.001, "<0.001", sprintf("%.3f", p))

# Short names for the paper (anything not listed falls back to the run's own axis label)
short <- c(amf = "Tropospheric AMF (within-site)", level = "NO2 level", built = "Built-up fraction (within-site)",
           cloud = "Effective cloud fraction", pbl = "Boundary-layer height", hour = "Local solar hour",
           albedo = "Surface albedo", hetero = "Pixel heterogeneity", sza = "Solar zenith angle",
           cloudp = "Cloud pressure x cloud fraction")

# ---- Load the run's tables
specs <- tab("03_candidate_covariates") %>% mutate(label = paste0("s(", var, ")"))
terms <- tab("05_term_table_final") %>% rename(label = term, p = p.value)
path  <- tab("05_selection_path") %>% filter(step > 0) %>% select(step, name = added, delta_aic_entry = delta_aic)
drop1 <- tab("07_drop_one_importance") %>% select(name = term, delta_aic_drop = delta_aic_if_dropped)
vdec  <- tab("07_variance_decomposition") %>% select(label = component, var_share_pct = share_of_var_y_pct)
rng   <- tab("06_effect_ranges")
boot_sel <- tab("12_bootstrap_selection_frequency") %>% select(name = term, boot_selected_pct = frequency) %>%
  mutate(boot_selected_pct = 100 * boot_selected_pct)
eff   <- tab("06_effects_main")
bands <- tab("12_bootstrap_effect_bands")

# Linear slope on the log scale (only meaningful where edf is about 1, i.e. the smooth is a straight line)
slopes <- eff %>% group_by(name) %>% summarise(slope_log = (last(est) - first(est)) / (last(x) - first(x)), .groups = "drop")

# ---- Table 1: selected covariates, in the order forward selection added them
table1 <- path %>% left_join(specs, by = "name") %>%
  left_join(terms, by = "label") %>% left_join(drop1, by = "name") %>% left_join(vdec, by = "label") %>%
  left_join(rng %>% select(name, min_effect, max_effect), by = "name") %>%
  left_join(slopes, by = "name") %>% left_join(boot_sel, by = "name") %>%
  transmute(Step = step, Covariate = coalesce(short[name], xlab), Variable = coalesce(var, name),
            `dAIC at entry` = round(delta_aic_entry, 1), edf = round(edf, 2), F = round(F, 1), p = fmt_p(p),
            `dAIC if dropped` = round(delta_aic_drop, 1), `Var. share (% of var y)` = round(var_share_pct, 2),
            `Effect range (%)` = sprintf("%+.1f to %+.1f", min_effect, max_effect),
            `Slope (log scale, edf ~ 1)` = ifelse(!is.na(edf) & edf < 1.1, sprintf("%.3f", slope_log), ""),
            `Bootstrap selected (%)` = boot_selected_pct)
print(table1, right = FALSE)
write.csv(table1, file.path(SAVE, "table1_selected_covariates.csv"), row.names = FALSE)

# Candidates that were NOT selected in the main fit but appear in bootstrap replicates (for a table footnote)
boot_sel %>% filter(!name %in% path$name) %>% print()

# ---- Table 2: base terms, random effects and error structure (numbers for the model-specification table)
msum <- tab("05_model_summary"); err <- tab("07_error_structure"); vc <- tab("07_variance_components")
fit  <- readRDS(file.path(RUN, "models", "main_fit.rds"))
table2 <- bind_rows(
  terms %>% filter(label %in% c("s(site)", "s(day_f)", "s(time_days)", "s(dow)")) %>%
    left_join(vdec, by = "label") %>%
    transmute(Term = label, edf = round(edf, 2), Ref.df = round(Ref.df, 1), F = round(F, 2), p = fmt_p(p),
              `Var. share (% of var y)` = round(var_share_pct, 2)),
  tibble(Term = c("Site random intercept SD (log)", "Day random intercept SD (log)",
                  "Site-day error intercept SD tau (log)", "Within-site-day error SD sigma (log)",
                  "Intra-site-day correlation tau^2/(tau^2+sigma^2)", "Intercept (log)"),
         Value = round(c(vc$sd_log[vc$component == "site offset"], vc$sd_log[vc$component == "day offset"],
                         sqrt(err$tau2), sqrt(err$sigma2), err$tau2 / (err$tau2 + err$sigma2),
                         unname(coef(fit)[1])), 4)),
  tibble(Term = c("Pairs (n)", "Sites", "Days", "Site-days", "R2 base model", "R2 final model", "AIC base", "AIC final"),
         Value = c(nrow(fit$model), n_distinct(fit$model$site), n_distinct(fit$model$day_f), NA,
                   round(msum$r2, 3), round(msum$aic, 1))))
# Site-days: count from the residual file (the saved fit has no site_day column)
table2$Value[table2$Term == "Site-days"] <- n_distinct(tab("07_residuals_for_scoring")$site_day)
print(table2, right = FALSE)
write.csv(table2, file.path(SAVE, "table2_base_and_random_terms.csv"), row.names = FALSE)

# ---- Figure: marginal effects (Pearce et al. 2011, Fig. 2 style)
#  Solid line: main-fit estimate. Dashed: 95% block-bootstrap percentile band (weeks x site clusters,
#  formula held fixed, curves re-centred on the main data). Rug: the data (1-99% range, as the curves).
#  Note: the pipeline's bootstrap band is the 2.5-97.5% quantile of the replicate curves; with 100 replicates the
#  band edges rest on 2-3 curves each, so use more replicates for the final figure.
sel_names <- intersect(path$name, specs$name)                                   # selected 1-D smooths, selection order
panel_lab <- setNames(paste0(coalesce(short[sel_names], specs$xlab[match(sel_names, specs$name)]),
                             "  [", specs$var[match(sel_names, specs$name)], "]"), sel_names)
curve <- eff %>% filter(name %in% sel_names) %>% select(name, point, x, effect) %>%
  left_join(bands %>% select(name, point, lo = q025, hi = q975), by = c("name", "point")) %>%
  mutate(panel = factor(panel_lab[name], panel_lab))
rug <- lapply(sel_names, function(n) {
  v <- fit$model[[specs$var[specs$name == n]]]; q <- quantile(v, c(0.01, 0.99), na.rm = TRUE)
  tibble(name = n, x = v[v >= q[1] & v <= q[2]]) %>% slice_sample(n = min(4000, sum(v >= q[1] & v <= q[2])))
}) %>% bind_rows() %>% mutate(panel = factor(panel_lab[name], panel_lab))

p_me <- ggplot(curve, aes(x)) +
  geom_hline(yintercept = 0, colour = "grey60") +
  geom_line(aes(y = effect), linewidth = 0.7) +
  geom_line(aes(y = lo), linetype = "dashed", linewidth = 0.4) +
  geom_line(aes(y = hi), linetype = "dashed", linewidth = 0.4) +
  geom_rug(data = rug, sides = "b", alpha = 0.04, length = unit(0.04, "npc")) +
  facet_wrap(~ panel, scales = "free", ncol = 2, strip.position = "bottom") +
  labs(x = NULL, y = "Marginal effect on TEMPO/Pandora (%)") +
  theme_bw() + theme(strip.placement = "outside", strip.background = element_blank(),
                     strip.text = element_text(size = 9), panel.grid.minor = element_blank())
print(p_me)
ggsave(file.path(SAVE, "fig_marginal_effects.png"), p_me, width = 8, height = 2.4 * ceiling(length(sel_names) / 2), dpi = 300)

# ---- Check: how much wider is the bootstrap band than mgcv's own 95% CI? (1 = mgcv's CI is honest)
eff %>% filter(name %in% sel_names) %>% left_join(bands %>% select(name, point, q025, q975), by = c("name", "point")) %>%
  group_by(name) %>% summarise(width_ratio = median((q975 - q025) / (effect_hi - effect_lo)), .groups = "drop") %>%
  arrange(desc(width_ratio)) %>% print()
