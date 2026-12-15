## =============================================================================
##  residual_diagnostics.R  -  Standard residual checks for any model-B run
##  Run from the project folder. Set RUN and DATA below, then source() or step through.
##  Needs dplyr, tidyr, ggplot2, maps, mgcv, nanoparquet (or arrow).
##
##  1. Overall distribution                 4. Time: date, month/season, time of day
##  2. Space: maps by site                  5. Covariates NOT in the model (within and between sites)
##  3. Space: do nearby sites share errors?  6. Holdout vs fitted, by site
## =============================================================================
library(dplyr); library(tidyr); library(ggplot2)

RUN  <- "results/full/total"                                     # run folder (has tables/); or results/sample/total
DATA <- "data/full"                                              # the data folder that run used (data/sample for the sample run)
SAVE <- file.path(RUN, "diagnostics")                             # plots are saved here too
dir.create(SAVE, showWarnings = FALSE)
show <- function(p, name, w = 9, h = 6) { print(p); ggsave(file.path(SAVE, paste0(name, ".png")), p, width = w, height = h, dpi = 150) }
rd <- function(f) as.data.frame(nanoparquet::read_parquet(f))     # or arrow::read_parquet(f)

season_of <- function(d) factor(case_when(format(d, "%m") %in% c("12", "01", "02") ~ "Winter",
                                          format(d, "%m") %in% c("03", "04", "05") ~ "Spring",
                                          format(d, "%m") %in% c("06", "07", "08") ~ "Summer", TRUE ~ "Fall"),
                                levels = c("Summer", "Fall", "Winter", "Spring"))

# ---- Load: residuals (fitted + holdout), site offsets, and every data column for each scan
sites <- read.csv(file.path(RUN, "tables", "08_site_effects.csv")) %>% select(site, site_offset = est, lat, lon)
dat   <- rd(file.path(DATA, "model_total.parquet")) %>% mutate(t = round(as.numeric(tempo_time)))
res <- bind_rows(read.csv(file.path(RUN, "tables", "07_residuals_for_scoring.csv")) %>% mutate(kind = "fitted"),
                 read.csv(file.path(RUN, "tables", "10_holdout_residuals.csv")) %>% mutate(kind = "holdout")) %>%
  mutate(site = sub("_\\d{4}-\\d{2}-\\d{2}$", "", site_day), date = as.Date(sub("^.*_", "", site_day)),
         t = round(t), season = season_of(date)) %>%
  left_join(sites, by = "site") %>%
  left_join(select(dat, -any_of(c("lat", "lon", "site_lat", "site_lon"))), by = c("site", "t")) %>%
  mutate(solar_hr = ((t / 3600) %% 24 + lon / 15) %% 24,
         r_offset = resid + site_offset)                          # residual before the site's own correction
fit <- filter(res, kind == "fitted")
res %>% count(kind, matched = !is.na(tempo)) %>% print()

# Terms the model selected (so section 5 can skip them)
selected <- read.csv(file.path(RUN, "tables", "05_selection_path.csv"))$added[-1]
cat("Selected terms:", paste(selected, collapse = ", "), "\n")


## ---- 1. Overall distribution ------------------------------------------------------------
res %>% group_by(kind) %>%
  summarise(n = n(), mean = mean(resid), median = median(resid), sd = sd(resid), mad = mad(resid),
            skew = mean((resid - mean(resid))^3) / sd(resid)^3, pct_abs_gt_0.5 = 100 * mean(abs(resid) > 0.5)) %>%
  mutate(across(where(is.double), ~ round(.x, 3))) %>% print()

show(ggplot(fit, aes(sample = resid)) + stat_qq(size = 0.4, alpha = 0.3) + stat_qq_line(colour = "firebrick") +
       labs(title = "Fitted residuals vs normal (tails off the line = heavy tails)") + theme_bw(), "1_qq", 6, 6)


## ---- 2. Space: maps by site ----------------------------------------------------------------
basemap <- list(
  geom_polygon(data = map_data("world", region = c("USA", "Canada", "Mexico")), aes(long, lat, group = group),
               fill = "grey97", colour = "grey75", linewidth = 0.3, inherit.aes = FALSE),
  geom_polygon(data = map_data("state"), aes(long, lat, group = group), fill = NA, colour = "grey80",
               linewidth = 0.2, inherit.aes = FALSE),
  coord_quickmap(xlim = c(-125, -66), ylim = c(18, 50)), theme_bw(), labs(x = NULL, y = NULL))

site_sum <- fit %>% group_by(site, lat, lon) %>%
  summarise(n = n(), bias = mean(r_offset), sd = sd(resid),
            sd_daily = sd(tapply(resid, date, mean)), .groups = "drop")

show(ggplot(site_sum, aes(lon, lat)) + basemap +
       geom_point(aes(fill = bias, size = sd), shape = 21, colour = "grey30") +
       scale_fill_gradient2(low = "steelblue", mid = "white", high = "firebrick", limits = c(-0.25, 0.25),
                            oob = scales::squish, name = "mean residual\n+ site offset") +
       scale_size_continuous(range = c(1.5, 7), name = "residual SD") +
       ggtitle("Leftover bias (colour) and scatter (size) by site"), "2_site_map", 10, 6)

show(ggplot(site_sum, aes(lon, lat)) + basemap +
       geom_point(aes(fill = sd_daily, size = n), shape = 21, colour = "grey30") +
       scale_fill_viridis_c(option = "magma", direction = -1, name = "SD of daily\nmean residual") +
       scale_size_area(max_size = 6, name = "scans") +
       ggtitle("Day-to-day residual swings by site (the part covariates or regional effects could explain)"),
     "2_site_map_daily_sd", 10, 6)


## ---- 3. Space: do nearby sites share errors? ------------------------------------------------
#  Correlation of daily mean residuals between every pair of sites, against distance.
#  Positive at short distance = regional day effects the (national) day offset doesn't absorb.
daily <- fit %>% group_by(site, date) %>% summarise(d = mean(resid), .groups = "drop")
pair_cor <- daily %>%
  inner_join(daily, by = "date", suffix = c("1", "2"), relationship = "many-to-many") %>%
  filter(site1 < site2) %>% group_by(site1, site2) %>% filter(n() >= 20) %>%
  summarise(n_days = n(), cor = cor(d1, d2), .groups = "drop") %>%
  left_join(select(sites, site1 = site, lat1 = lat, lon1 = lon), by = "site1") %>%
  left_join(select(sites, site2 = site, lat2 = lat, lon2 = lon), by = "site2") %>%
  mutate(km = 6371 * acos(pmin(1, sin(lat1 * pi / 180) * sin(lat2 * pi / 180) +
                                  cos(lat1 * pi / 180) * cos(lat2 * pi / 180) * cos((lon2 - lon1) * pi / 180))))
pair_cor %>% mutate(dist = cut(km, c(0, 100, 300, 1000, Inf), labels = c("<100 km", "100-300", "300-1000", ">1000"))) %>%
  group_by(dist) %>% summarise(pairs = n(), median_cor = round(median(cor), 3), share_positive = round(mean(cor > 0), 2)) %>%
  print()
show(ggplot(pair_cor, aes(km, cor)) + geom_hline(yintercept = 0, colour = "grey50") +
       geom_point(alpha = 0.3) + geom_smooth(method = "gam", formula = y ~ s(x, bs = "cr", k = 6), colour = "firebrick") +
       scale_x_log10() + labs(x = "distance between sites (km)", y = "correlation of daily mean residuals",
                              title = "Do nearby sites share day-to-day residual swings?") + theme_bw(), "3_spatial_correlation")

# Same idea for the fixed site offsets: are nearby sites' offsets similar?
off_pairs <- sites %>% cross_join(sites) %>% filter(site.x < site.y) %>%
  mutate(km = 6371 * acos(pmin(1, sin(lat.x * pi / 180) * sin(lat.y * pi / 180) +
                                  cos(lat.x * pi / 180) * cos(lat.y * pi / 180) * cos((lon.y - lon.x) * pi / 180))),
         half_sq_diff = (site_offset.x - site_offset.y)^2 / 2)
off_pairs %>% mutate(dist = cut(km, c(0, 100, 300, 1000, Inf), labels = c("<100 km", "100-300", "300-1000", ">1000"))) %>%
  group_by(dist) %>% summarise(pairs = n(), semivariance = round(mean(half_sq_diff), 4)) %>%
  mutate(note = "rising with distance = nearby offsets are similar (spatial structure)") %>% print()


## ---- 4. Time --------------------------------------------------------------------------------
show(fit %>% group_by(date) %>% summarise(n = n(), mean = mean(resid), SD = sd(resid), .groups = "drop") %>%
       filter(n >= 20) %>% pivot_longer(c(mean, SD), names_to = "stat") %>%
       ggplot(aes(date, value)) + geom_point(aes(size = n), alpha = 0.3) +
       geom_smooth(method = "gam", formula = y ~ s(x, bs = "cr", k = 10), colour = "firebrick") +
       facet_wrap(~ stat, ncol = 1, scales = "free_y") + scale_size_area(max_size = 2, guide = "none") +
       labs(x = NULL, y = NULL, title = "Daily mean and SD of residuals (days with >= 20 pairs)") + theme_bw(),
     "4_time_series", 10, 6)

# Site-scaled spread by season (1 = the site's usual non-winter spread), so site mix doesn't drive it
fit <- fit %>% group_by(site) %>% mutate(z = resid / sd(resid[season != "Winter"])) %>% ungroup()
fit %>% group_by(season) %>%
  summarise(n = n(), mean = mean(resid), sd = sd(resid), scaled_spread = sd(z),
            sd_daily_means = sd(tapply(resid, paste(site, date), mean)), .groups = "drop") %>%
  mutate(across(where(is.double), ~ round(.x, 3))) %>% print()

show(fit %>% mutate(hr = floor(solar_hr)) %>% filter(hr >= 7, hr <= 17) %>%
       group_by(season, hr) %>% summarise(mean = mean(resid), spread = sd(z), n = n(), .groups = "drop") %>%
       pivot_longer(c(mean, spread), names_to = "stat") %>%
       ggplot(aes(hr, value, colour = season)) + geom_line() + geom_point(aes(size = n)) +
       facet_wrap(~ stat, ncol = 1, scales = "free_y") + scale_size_area(max_size = 3, guide = "none") +
       labs(x = "local solar hour", y = NULL, colour = NULL, title = "Residual mean and site-scaled spread by time of day") +
       theme_bw(), "4_time_of_day")


## ---- 5. Covariates NOT in the model ------------------------------------------------------------
#  For each candidate variable: does the residual move with it (a) WITHIN sites (deviation from the
#  site's average vs the residual) and (b) BETWEEN sites (site average vs the site offset)?
#  Response ingredients are excluded; 'mechanical' flags variables that enter TEMPO's own column
#  calculation (a relationship there is real but partly by construction).
in_model <- c(level = "pandora", built = "built_dev", cloud = "eff_cloud_fraction", albedo = "albedo",
              pbl = "pbl_height", hour = "local_hour", hetero = "nbr_trop_std", amf = "amf_dev", sza = "sza")
in_model <- unname(in_model[names(in_model) %in% selected])
candidates <- c("sza", "vza", "raa", "saa", "vaa", "amf_cloud_fraction", "amf_cloud_pressure", "surface_pressure",
                "terrain_height", "tropopause_pressure", "no2_strat", "amf_trop", "amf_strat", "amf_total",
                "slant_column_unc", "no2_trop_unc", "eff_cloud_fraction", "albedo", "pbl_height",
                "sun_n", "sun_std", "sun_unc_mean", "sun_dt_min", "sun_frac_high", "nbr_n", "nbr_trop_std",
                "distance_km", "water_frac_pix", "built_frac_pix", "elev_site_minus_pix", "doy")
mechanical <- c("amf_trop", "amf_strat", "amf_total", "no2_strat", "slant_column_unc", "no2_trop_unc", "tropopause_pressure")
candidates <- setdiff(intersect(candidates, names(fit)), in_model)

cov_screen <- lapply(candidates, function(v) {
  d <- fit %>% transmute(site, resid, site_offset, x = as.numeric(.data[[v]])) %>% filter(is.finite(x)) %>%
    group_by(site) %>% mutate(x_dev = x - mean(x), x_site = mean(x)) %>% ungroup()
  if (nrow(d) < 500 || sd(d$x_dev) == 0) return(NULL)
  s <- distinct(d, site, x_site, site_offset)
  tibble(variable = v, n = nrow(d),
         within_cor = cor(d$resid, d$x_dev),
         within_effect_per_sd = unname(coef(lm(resid ~ x_dev, d))[2]) * sd(d$x_dev),   # residual change per 1 SD
         between_cor = if (nrow(s) >= 8 && sd(s$x_site) > 0) cor(s$site_offset, s$x_site) else NA_real_,
         mechanical = v %in% mechanical)
}) %>% bind_rows() %>% arrange(desc(abs(within_cor)))
print(mutate(cov_screen, across(where(is.double), ~ round(.x, 3))), n = Inf)

# Binned plots for the 9 strongest within-site relationships
top <- head(cov_screen$variable, 9)
show(fit %>% select(site, resid, all_of(top)) %>%
       pivot_longer(all_of(top), names_to = "variable", values_to = "x") %>% filter(is.finite(x)) %>%
       group_by(site, variable) %>% mutate(x_dev = x - mean(x)) %>%
       group_by(variable) %>% mutate(bin = ntile(x_dev, 15)) %>%
       group_by(variable, bin) %>% summarise(x = median(x_dev), mean_resid = mean(resid), se = sd(resid) / sqrt(n()), .groups = "drop") %>%
       mutate(variable = factor(variable, top)) %>%
       ggplot(aes(x, mean_resid)) + geom_hline(yintercept = 0, colour = "grey60") +
       geom_pointrange(aes(ymin = mean_resid - 2 * se, ymax = mean_resid + 2 * se), size = 0.2, colour = "steelblue") +
       geom_line(colour = "steelblue") + facet_wrap(~ variable, scales = "free_x") +
       labs(x = "variable minus its site average", y = "mean residual",
            title = "Unused variables most related to the residuals (within sites)") + theme_bw(),
     "5_unused_covariates", 11, 8)


## ---- 6. Holdout vs fitted, by site ------------------------------------------------------------
#  Holdout residuals include the site offset but no day offset, so they are naturally wider; a site
#  whose holdout is much worse than its fitted residuals is one the model generalises poorly to.
res %>% group_by(site, kind) %>% summarise(rmse = sqrt(mean(resid^2)), bias = mean(resid), n = n(), .groups = "drop") %>%
  pivot_wider(names_from = kind, values_from = c(rmse, bias, n)) %>%
  mutate(holdout_vs_fitted = rmse_holdout / rmse_fitted) %>%
  arrange(desc(holdout_vs_fitted)) %>% mutate(across(where(is.double), ~ round(.x, 3))) %>% print(n = Inf)

cat("Plots saved to", SAVE, "\n")
