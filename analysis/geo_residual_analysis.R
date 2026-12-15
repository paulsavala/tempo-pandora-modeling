## Do the new geographic covariates explain what model B leaves to site offsets and residuals?
##
## Model B: y_logratio = covariates + seasonal drift + site offset + day offset + error.
## Two questions, matched to how each covariate varies:
##   1. Site-level covariates (fixed per site, e.g. water within 3 km): do they predict the SITE OFFSETS?
##      That is the variation they could take over from the offsets if added to the model.
##   2. Pixel-level covariates (the scan's TEMPO pixel moves a little from scan to scan, so e.g. its water
##      fraction changes): split each into its site mean (-> part of question 1) and the scan-to-scan
##      deviation within the site, compared with the RESIDUALS, which already have the site and day
##      offsets removed (Ahmad's 07_residuals_for_scoring = y - full prediction).
## No refitting: this is a screen for which covariates are worth adding to the model.
##
## Run from the project folder after build_site_geo.py has finished.

library(dplyr)
library(tidyr)
library(ggplot2)
dir.create("results/analysis_figures", recursive = TRUE, showWarnings = FALSE)
library(readr)

ahmad <- "results/full/total/tables"                    # model run whose residuals are analysed

# Model B residuals, with the id of the scan's TEMPO pixel (join on site + scan time, to the second)
# (scan_keys.csv: site, TEMPO pixel id, and scan time in UTC seconds; written by build_site_geo.py)
keys <- read_csv("data/geo/scan_keys.csv", show_col_types = FALSE)

res <- read_csv(file.path(ahmad, "07_residuals_for_scoring.csv"), show_col_types = FALSE) %>%
  mutate(site = sub("_[^_]*$", "", site_day), date = as.Date(sub(".*_", "", site_day)), t = round(t)) %>%
  left_join(keys, by = c("site", "t"))
cat("Residuals matched to a TEMPO pixel:", round(100 * mean(!is.na(res$granule)), 1), "%\n")

# Site offsets from model B, plus two site columns Ahmad already has
sites <- read_csv(file.path(ahmad, "08_site_effects.csv"), show_col_types = FALSE) %>%
  transmute(site, offset = est, offset_se = se, lat, lon, alt_agl_approx_m,
            log_no2_site = log10(median_pandora))          # site's typical NO2 level (log10, 1e15 units)

# New geographic covariates (from build_site_geo.py)
site_geo <- read_csv("data/geo/site_geo.csv", show_col_types = FALSE) %>% select(-site_lat, -site_lon)
pix_geo  <- read_csv("data/geo/pixel_geo.csv", show_col_types = FALSE)
pix_vars <- intersect(c("built_frac_pix", "water_frac_pix", "urban_contrast_pix", "road_density_pix",
                        "elev_sd_pix", "elev_site_minus_pix"), names(pix_geo))
for (v in c("road_ratio", "nox_10km_tpy", "nox_25km_tpy", "dist_nox100_km"))     # roads / emissions may be
  if (!v %in% names(site_geo)) site_geo[[v]] <- NA_real_                          # missing if a download failed

# EPA's emissions inventory is US-only: for sites in (or across the river from) Canada and Mexico the NOx
# totals are 0 or incomplete, so treat them as missing rather than as "no emissions"
non_us <- c("Windsor-West", "Egbert", "StGeorge", "Toronto-Scarborough", "Downsview",
            "MexicoCity-UNAM", "Calakmul", "Altzomoni")
site_geo <- site_geo %>%
  mutate(across(c(nox_10km_tpy, nox_25km_tpy, dist_nox100_km), ~ if_else(site %in% non_us, NA_real_, .x)))
# Note: dist_water_km counts ANY permanent water, ponds included (it is never more than ~6 km), so it is a
# weak coastline measure; water_1km / water_3km / water_25km (fractions of area) are the better ones.

# Attach pixel covariates to each scan; split into site mean and within-site deviation
res <- res %>%
  left_join(pix_geo, by = c("site", "granule", "mirror_step", "xtrack")) %>%
  mutate(urban_contrast_pix = log(urban_contrast_pix)) %>%          # ratio -> log scale
  group_by(site) %>%
  mutate(across(all_of(pix_vars), ~ mean(.x, na.rm = TRUE), .names = "{.col}_sitemean"),
         across(all_of(pix_vars), ~ .x - mean(.x, na.rm = TRUE), .names = "{.col}_within")) %>%
  ungroup()

# One row per site: offset + site-level covariates (skewed ones on log scales)
site_df <- sites %>%
  left_join(site_geo, by = "site") %>%
  left_join(res %>% group_by(site) %>% summarise(across(ends_with("_sitemean"), first)), by = "site") %>%
  mutate(log_urban_contrast = log(urban_contrast),
         log_road_ratio     = log(road_ratio),
         log_nox_10km       = log10(1 + nox_10km_tpy),
         log_nox_25km       = log10(1 + nox_25km_tpy),
         dist_nox100_km     = if_else(is.na(nox_25km_tpy), NA_real_,
                                      coalesce(dist_nox100_km, 50)))   # none within 50 km -> 50

site_vars <- intersect(c("log_no2_site", "alt_agl_approx_m",
                         "built_1km", "built_3km", "built_25km", "log_urban_contrast",
                         "water_1km", "water_3km", "water_25km", "dist_water_km",
                         "elev_sd_5km", "elev_site_minus_5km",
                         "roads_1km_km", "roads_3km_km", "log_road_ratio",
                         "log_nox_10km", "log_nox_25km", "dist_nox100_km",
                         paste0(pix_vars, "_sitemean")), names(site_df))


## ---------------------------------------------------------------------------------------------
## 1. Site level: which covariates predict the site offsets?
## ---------------------------------------------------------------------------------------------

# Leave-one-site-out R2: how well a covariate predicts the offset of a site it wasn't fitted on
loo_r2 <- function(f, d) {
  pred <- sapply(seq_len(nrow(d)), function(i) predict(lm(f, d[-i, ]), d[i, ]))
  1 - sum((d$offset - pred)^2) / sum((d$offset - mean(d$offset))^2)
}

# One covariate at a time; also: does it add anything beyond the site's NO2 level (corr -0.4 with offsets)?
uni <- lapply(site_vars, function(v) {
  d  <- site_df %>% select(offset, log_no2_site, x = all_of(v)) %>% na.omit()
  if (nrow(d) < 10 || sd(d$x) == 0) return(NULL)
  m  <- summary(lm(offset ~ x, d))
  m2 <- if (v != "log_no2_site") summary(lm(offset ~ log_no2_site + x, d)) else NULL
  tibble(covariate = v, n_sites = nrow(d),
         r = cor(d$offset, d$x), spearman = cor(d$offset, d$x, method = "spearman"),
         r2 = m$r.squared, p = m$coefficients[2, 4],
         loo_r2 = loo_r2(offset ~ x, d),
         r2_gain_over_no2 = if (is.null(m2)) NA else m2$r.squared - summary(lm(offset ~ log_no2_site, d))$r.squared,
         p_given_no2 = if (is.null(m2)) NA else m2$coefficients[3, 4])
}) %>%
  bind_rows() %>%
  mutate(p_adj = p.adjust(p, "BH")) %>%                 # ~20 covariates tested: false-discovery adjustment
  arrange(desc(r2))

print(uni %>% mutate(across(where(is.numeric) & !n_sites, ~ signif(.x, 2))), n = Inf, width = Inf)

# Scatter: site offset vs each site-level covariate, with a straight-line fit
site_df %>%
  pivot_longer(all_of(site_vars), names_to = "covariate", values_to = "x") %>%
  left_join(uni %>% transmute(covariate, lab = sprintf("%s\nr = %.2f, LOO R2 = %.2f", covariate, r, loo_r2)),
            by = "covariate") %>%
  filter(!is.na(lab), !is.na(x)) %>%
  mutate(lab = factor(lab, levels = unique(lab[order(match(covariate, uni$covariate))]))) %>%
  ggplot(aes(x, offset)) +
  geom_hline(yintercept = 0, colour = "grey60") +
  geom_point(alpha = 0.6, size = 1.2) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE, colour = "firebrick", linewidth = 0.6) +
  facet_wrap(~ lab, scales = "free_x", ncol = 5) +
  labs(x = NULL, y = "site offset (log ratio)", title = "Model B site offsets vs. site-level covariates",
       subtitle = "Panels ordered by R2; LOO = leave-one-site-out") +
  theme_bw(base_size = 9)
ggsave("results/analysis_figures/geo_site_offsets_vs_covariates.png", width = 13, height = 10, dpi = 200)

# A small model chosen in advance on physical grounds (not by the screen above), so its R2 is honest:
#   NO2 level (benchmark), water (coastlines), urban contrast (coarse a priori profile),
#   site height above its surroundings (terrain / rooftop). All sites have these.
prespec <- c("log_no2_site", "water_3km", "log_urban_contrast", "elev_site_minus_5km")
d_pre <- site_df %>% select(site, lat, lon, offset, all_of(prespec)) %>% na.omit()
f_no2 <- offset ~ log_no2_site
f_pre <- reformulate(prespec, "offset")
m_pre <- lm(f_pre, d_pre)
print(summary(m_pre))

# Same comparison, plus nearby NOx point sources -- US sites only (EPA inventory)
d_us  <- site_df %>% select(site, offset, all_of(prespec), log_nox_25km) %>% na.omit()
f_nox <- reformulate(c(prespec, "log_nox_25km"), "offset")
compare <- function(f, d, label) {
  m <- lm(f, d)
  tibble(model = label, n_sites = nrow(d), adj_r2 = summary(m)$adj.r.squared, loo_r2 = loo_r2(f, d),
         sd_offsets_left = sd(resid(m)), sd_offsets_now = sd(d$offset))
}
print(bind_rows(compare(f_no2, d_pre, "NO2 level only"),
                compare(f_pre, d_pre, "prespecified set"),
                compare(f_no2, d_us,  "NO2 level only (US sites)"),
                compare(f_pre, d_us,  "prespecified set (US sites)"),
                compare(f_nox, d_us,  "prespecified set + NOx sources (US sites)")) %>%
        mutate(across(where(is.double), ~ round(.x, 3))))

# Which sites' offsets do the covariates explain? Points near the diagonal = explained
d_pre %>%
  mutate(fitted = fitted(m_pre)) %>%
  ggplot(aes(fitted, offset)) +
  geom_abline(colour = "grey50", linetype = 2) +
  geom_hline(yintercept = 0, colour = "grey80") +
  geom_point(colour = "steelblue") +
  ggrepel::geom_text_repel(aes(label = site), size = 2.3, max.overlaps = Inf, min.segment.length = 0.2) +
  coord_equal() +
  labs(x = "offset predicted from the prespecified covariates", y = "model B site offset",
       title = "How much of each site's offset the geographic covariates account for") +
  theme_bw()
ggsave("results/analysis_figures/geo_offsets_fitted.png", width = 9, height = 9, dpi = 200)

# Map of the offsets left over after the covariates (compare with the map of the raw offsets)
d_pre %>%
  mutate(left_over = resid(m_pre)) %>%
  pivot_longer(c(offset, left_over), names_to = "which", values_to = "value") %>%
  mutate(which = factor(which, c("offset", "left_over"), c("Site offset now", "Left after geographic covariates"))) %>%
  ggplot(aes(lon, lat)) +
  geom_polygon(data = map_data("world", region = c("USA", "Canada", "Mexico")), aes(long, lat, group = group),
               fill = "grey97", colour = "grey75", linewidth = 0.3, inherit.aes = FALSE) +
  geom_polygon(data = map_data("state"), aes(long, lat, group = group),
               fill = NA, colour = "grey80", linewidth = 0.2, inherit.aes = FALSE) +
  geom_point(aes(fill = value, size = abs(value)), shape = 21, colour = "grey40") +
  scale_fill_gradient2(low = "steelblue", mid = "white", high = "firebrick", name = "log ratio") +
  scale_size_area(max_size = 6, guide = "none") +
  facet_wrap(~ which, ncol = 1) +
  coord_quickmap(xlim = c(-125, -66), ylim = c(18, 50)) +
  labs(x = NULL, y = NULL) +
  theme_bw()
ggsave("results/analysis_figures/geo_offsets_map_before_after.png", width = 9, height = 10, dpi = 200)


## ---------------------------------------------------------------------------------------------
## 2. Within sites: when the scan's pixel covers more water / city / roads, is the residual different?
## ---------------------------------------------------------------------------------------------

# Slope of residual on the within-site deviation, with a block bootstrap over sites for the interval
boot_slope <- function(d, B = 200) {
  by_site <- split(d, d$site)
  slope <- function(dd) unname(coef(lm(resid ~ x, dd))[2])
  bs <- replicate(B, slope(bind_rows(by_site[sample(names(by_site), replace = TRUE)])))
  c(slope = slope(d), lo = unname(quantile(bs, 0.025)), hi = unname(quantile(bs, 0.975)))
}

set.seed(1)
within <- lapply(pix_vars, function(v) {
  d <- res %>% select(site, resid, x = all_of(paste0(v, "_within"))) %>% na.omit()
  s <- sd(d$x)
  if (nrow(d) < 100 || !isTRUE(s > 0)) return(NULL)
  b <- boot_slope(d) * s                                    # change in residual per 1 SD of within-site variation
  tibble(covariate = v, within_site_sd = s, resid_change_per_sd = b[["slope"]],
         lo = b[["lo"]], hi = b[["hi"]], r2 = cor(d$resid, d$x)^2)
}) %>% bind_rows()
print(within %>% mutate(across(where(is.numeric), ~ signif(.x, 2))), width = Inf)

# Binned means: residual vs within-site deviation (20 equal-count bins), with the straight-line fit
res %>%
  select(site, resid, all_of(paste0(pix_vars, "_within"))) %>%
  pivot_longer(-c(site, resid), names_to = "covariate", values_to = "x") %>%
  filter(!is.na(x)) %>%
  mutate(covariate = sub("_within$", "", covariate)) %>%
  group_by(covariate) %>%
  mutate(bin = ntile(x, 20)) %>%
  group_by(covariate, bin) %>%
  summarise(x = mean(x), resid = mean(resid), n = n(), .groups = "drop") %>%
  ggplot(aes(x, resid)) +
  geom_hline(yintercept = 0, colour = "grey60") +
  geom_vline(xintercept = 0, colour = "grey85") +
  geom_point(colour = "steelblue") +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE, colour = "firebrick", linewidth = 0.6) +
  facet_wrap(~ covariate, scales = "free_x") +
  labs(x = "scan's pixel minus the site's average pixel", y = "mean residual (site and day offsets removed)",
       title = "Within sites: does the residual follow how the scan's pixel differs from usual?") +
  theme_bw()
ggsave("results/analysis_figures/geo_within_site_binned.png", width = 10, height = 6, dpi = 200)
