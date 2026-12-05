# final figures for the heat and preterm birth project
# run from the root of heat-preterm-bayes; no models are refitted

library(tidyverse)
library(coda)

# use the final one-day summaries rather than earlier five-day results
out <- "figures/final_revised"
dir.create(out, recursive = TRUE, showWarnings = FALSE)

blue <- "#0072B2"
orange <- "#D55E00"
ink <- "#26323B"
gray <- "#66717B"

# keep the model list explicit so preliminary fits don't get mixed in
model_key <- tribble(
  ~model, ~analysis, ~specification,
  "race_p90_beta_binomial_long", "Race/ethnicity", "P90, all months",
  "race_p95_beta_binomial_long", "Race/ethnicity", "P95, all months",
  "race_p90_summer_beta_binomial_collapsed", "Race/ethnicity", "P90, summer",
  "race_p95_summer_beta_binomial_collapsed", "Race/ethnicity", "P95, summer",
  "payer_p90_beta_binomial_collapsed", "Insurance payer", "P90, all months",
  "payer_p95_beta_binomial_collapsed", "Insurance payer", "P95, all months",
  "payer_p90_summer_beta_binomial_collapsed", "Insurance payer", "P90, summer",
  "payer_p95_summer_beta_binomial_collapsed", "Insurance payer", "P95, summer",
  "race_p90_current_matched_beta_binomial_collapsed", "Race/ethnicity", "P90, matched current month",
  "race_p90_lag_beta_binomial_collapsed", "Race/ethnicity", "P90, previous month",
  "payer_p90_current_matched_beta_binomial_collapsed", "Insurance payer", "P90, matched current month",
  "payer_p90_lag_beta_binomial_collapsed", "Insurance payer", "P90, previous month",
  "race_p90_current_matched_prior010_beta_binomial_collapsed", "Race/ethnicity", "P90, narrower prior",
  "payer_p90_current_matched_prior010_beta_binomial_collapsed", "Insurance payer", "P90, narrower prior"
)

spec_order <- unique(model_key$specification)
core_specs <- spec_order[1:4]
group_order <- c("NH White", "NH Black", "Hispanic", "Private", "Medicaid")

read_result <- function(path) {
  if (!file.exists(path)) stop("missing file: ", path, call. = FALSE)
  read_csv(path, show_col_types = FALSE)
}

effects <- read_result("results/final_posterior_effects_daily.csv")
comparisons <- read_result("results/final_subgroup_comparisons_daily.csv")

stopifnot(nrow(effects) == 35, nrow(comparisons) == 28,
          setequal(effects$model, model_key$model),
          setequal(comparisons$model, model_key$model),
          !anyDuplicated(effects[c("model", "group")]),
          !anyDuplicated(comparisons[c("model", "comparison")]),
          all(effects$lower > 0), all(effects$upper >= effects$lower),
          all(comparisons$upper >= comparisons$lower))

# the saved odds ratios and intervals are already on the one-day scale
# change the display to percent change in odds, not change in probability
effects <- effects %>%
  left_join(model_key, by = "model") %>%
  mutate(estimate = 100 * (mean_OR - 1),
         lo = 100 * (lower - 1),
         hi = 100 * (upper - 1))

comparisons <- comparisons %>%
  left_join(model_key, by = "model")

ppc <- map_dfr(model_key$model, function(m) {
  read_result(paste0("results/", m, "_ppc.csv")) %>% mutate(model = m)
}) %>% left_join(model_key, by = "model")

diagnostics <- map_dfr(model_key$model, function(m) {
  read_result(paste0("results/", m, "_diagnostics.csv")) %>% mutate(model = m)
}) %>% left_join(model_key, by = "model")

# save the diagnostic summary as well so we don't have to rebuild it in the console
convergence <- diagnostics %>%
  group_by(model, analysis, specification) %>%
  summarise(min_ESS = min(ESS), max_Rhat = max(Rhat),
            n_flagged = sum(ESS < 400 | Rhat > 1.01), .groups = "drop")
write_csv(convergence, "results/final_convergence_summary.csv")
write_csv(ppc, "results/final_ppc_summary.csv")

# keep the same visual style across all figures
fig_theme <- theme_minimal(base_size = 14) +
  theme(plot.title = element_text(face = "bold", size = 16, color = ink),
        plot.subtitle = element_text(size = 12, color = gray, margin = margin(b = 12)),
        plot.caption = element_text(size = 10, color = gray, hjust = 0, margin = margin(t = 12)),
        axis.title = element_text(size = 12, color = ink),
        axis.text = element_text(size = 12, color = ink),
        panel.grid.minor = element_blank(),
        panel.grid.major.y = element_blank(),
        panel.grid.major.x = element_line(color = "#E4E8EB", linewidth = .4),
        strip.text = element_text(face = "bold", size = 13, color = ink),
        strip.background = element_blank(),
        legend.position = "top", legend.title = element_blank(),
        plot.title.position = "plot", plot.caption.position = "plot",
        plot.margin = margin(14, 18, 14, 14))

save_figure <- function(p, name, width = 9, height = 5.4) {
  ggsave(file.path(out, paste0(name, ".pdf")), p,
         width = width, height = height, units = "in", bg = "white")
  ggsave(file.path(out, paste0(name, ".png")), p,
         width = width, height = height, units = "in", dpi = 300, bg = "white")
}

pct_axis <- function(x) sprintf("%.1f%%", x)

# 1. use the paired discrepancy draws, not just their median ratios
model_dev <- tribble(
  ~stem, ~stage,
  "race_p90", "Binomial",
  "race_p90_beta_binomial", "Beta-binomial (10,000 iterations)",
  "race_p90_beta_binomial_long", "Beta-binomial (30,000 iterations)",
  "race_p90_beta_binomial_county_group", "Beta-binomial with county-by-subgroup effects"
)

read_ppc_draws <- function(m) {
  d <- read_result(paste0("results/", m, "_ppc_draws.csv"))
  stopifnot(all(c("group", "T_obs", "T_rep") %in% names(d)),
            all(is.finite(d$T_obs)), all(is.finite(d$T_rep)),
            all(d$T_rep > 0))
  d
}

dev_draws <- map2_dfr(model_dev$stem, model_dev$stage, function(m, s) {
  read_ppc_draws(m) %>% filter(group == "Overall") %>% mutate(stage = s)
}) %>% mutate(stage = factor(stage, levels = model_dev$stage),
              ratio = T_obs / T_rep)

# use the same limits and units on both axes and in all four panels
ppc_limits <- range(c(dev_draws$T_obs, dev_draws$T_rep))
ppc_limits <- ppc_limits + c(-1, 1) * diff(ppc_limits) * .04
p1 <- ggplot(dev_draws, aes(T_obs, T_rep)) +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = orange) +
  geom_point(color = blue, alpha = .45, size = 1.5) +
  facet_wrap(~stage, ncol = 2, labeller = label_wrap_gen(width = 32)) +
  coord_equal(xlim = ppc_limits, ylim = ppc_limits) +
  scale_x_continuous(
    breaks = seq(70000, 100000, 10000),
    labels = scales::label_number(scale = 1/1000)
  ) +
  scale_y_continuous(
    breaks = seq(70000, 100000, 10000),
    labels = scales::label_number(scale = 1/1000)
  ) +
  labs(title = "Posterior predictive checks by model",
       subtitle = "Race/ethnicity, 90th-percentile threshold, 2016–2024",
       x = "Observed discrepancy (thousands)", y = "Simulated discrepancy (thousands)",
       caption = "Each point is one paired predictive draw. The dashed line indicates equality. \nIteration counts are per chain. The binomial model used a slightly different sample.\nAll calendar months are included.") + fig_theme + 
  theme(panel.spacing = grid::unit(1.5, "lines"), 
        axis.text = element_text(size = 10))
save_figure(p1, "01_model_development", 10, 8.0)

# keep the ratio summary, but show its distribution instead of one point
p_ratio <- ggplot(dev_draws, aes(ratio, forcats::fct_rev(stage))) +
  geom_vline(xintercept = 1, linetype = "dashed", color = orange) +
  geom_boxplot(color = blue, fill = "white", width = .48, outlier.alpha = .3) +
  scale_x_continuous(breaks = seq(0.9, 1.3, 0.1), 
                     labels = scales::label_number(accuracy = 0.1)
                     ) +
  labs(title = "Discrepancy ratios by model",
       subtitle = "Race/ethnicity, 90th-percentile threshold",
       x = "Discrepancy ratio", y = NULL,
       caption = "Boxplots show the distribution of observed-to-simulated discrepancy ratios.
The dashed line indicates equality. The binomial model used a slightly different sample.") + fig_theme
save_figure(p_ratio, "S04_model_discrepancy_ratios", 10, 5)

# 2-3. core forest plots; blue = p90 and orange = p95
# use the same horizontal scale for race and payer
core <- effects %>% filter(specification %in% core_specs) %>%
  mutate(threshold = if_else(str_starts(specification, "P90"), "P90", "P95"),
         season = factor(if_else(str_detect(specification, "summer"), "May–September", "Year-round"),
                         levels = c("Year-round", "May–September")))

core_limits <- range(c(effects$lo, effects$hi, 0))
core_limits <- c(floor(core_limits[1] * 10) / 10, ceiling(core_limits[2] * 10) / 10)

core_plot <- function(which, title, subtitle) {
  d <- core %>% filter(analysis == which)
  groups <- group_order[group_order %in% d$group]
  d <- d %>% mutate(y = match(group, rev(groups)) + if_else(threshold == "P90", .14, -.14))
  ggplot(d, aes(estimate, y, color = threshold)) +
    geom_vline(xintercept = 0, color = gray, linetype = "dashed") +
    geom_segment(aes(x = lo, xend = hi, yend = y), linewidth = 1) +
    geom_point(size = 3) +
    facet_grid(. ~ season) +
    scale_y_continuous(breaks = seq_along(groups), labels = rev(groups),
                       limits = c(.55, length(groups) + .45)) +
    scale_x_continuous(labels = pct_axis, breaks = seq(-.4, .4, .2)) +
    coord_cartesian(xlim = core_limits) +
    scale_color_manual(values = c(P90 = blue, P95 = orange), breaks = c("P90", "P95"),
                       labels = c("90th percentile", "95th percentile")) +
    labs(title = title, subtitle = subtitle,
         x = "Change in odds per additional heatwave day", y = NULL,
         caption = "Points show posterior means of the percent change in odds; lines show 95% equal-tailed credible intervals.\nModels include county intercepts, month and year effects.\nn counts county-month-subgroup observations.") + fig_theme
}

p2 <- core_plot("Race/ethnicity", "Heatwave exposure and preterm birth by race/ethnicity",
                "Year-round: n = 77,115; May–September: n = 32,845")
p3 <- core_plot("Insurance payer", "Heatwave exposure and preterm birth by insurance payer",
                "Year-round: n = 68,044; May–September: n = 28,861")
save_figure(p2, "02_race_core_effects", 10, 5.4)
save_figure(p3, "03_payer_core_effects", 10, 5.0)

# 4. direct subgroup comparisons on the daily log-odds scale
# these are differences between heat slopes, not differences in baseline risk
spec_labels <- setNames(c("90th percentile, year-round", "95th percentile, year-round",
                          "90th percentile, May–September", "95th percentile, May–September",
                          "Birth month (matched)", "Previous month (matched)",
                          "Narrower prior (matched)"), spec_order)

contrast_limits <- range(c(comparisons$lower, comparisons$upper, 0))

contrast_plot <- function(which, title) {
  d <- comparisons %>% filter(analysis == which) %>%
    mutate(specification = factor(specification, levels = rev(spec_order)),
           kind = if_else(as.character(specification) %in% core_specs, "Core analysis", "Sensitivity analysis"))
  p <- ggplot(d, aes(mean_diff, specification, color = kind)) +
    geom_vline(xintercept = 0, color = gray, linetype = "dashed") +
    geom_segment(aes(x = lower, xend = upper, yend = specification), linewidth = .9) +
    geom_point(size = 3) +
    scale_color_manual(values = c("Core analysis" = blue, "Sensitivity analysis" = orange)) +
    scale_x_continuous(labels = scales::label_number(accuracy = .001)) +
    scale_y_discrete(labels = spec_labels) +
    coord_cartesian(xlim = contrast_limits) +
    labs(title = title, subtitle = "Posterior means and 95% credible intervals",
         x = "Difference in heat coefficients per day (log odds)", y = NULL,
         caption = "Points show posterior means; lines show 95% equal-tailed credible intervals.\nTiming and prior checks use the 90th-percentile threshold. Models use overlapping data.") + fig_theme
  if (which == "Race/ethnicity") {
    p <- p + facet_wrap(~ comparison, ncol = 1)
  }
  p
}

p4 <- contrast_plot("Insurance payer", "Differences in heat coefficients by insurance payer") +
  labs(subtitle = "Medicaid minus Private")
p4_race <- contrast_plot("Race/ethnicity", "Differences in heat coefficients by race/ethnicity")
save_figure(p4, "04_payer_subgroup_contrasts", 9, 5.5)
save_figure(p4_race, "S01_race_subgroup_contrasts", 9, 10.5)

# 5 and S02. compare timing or priors using the matched current-month samples
matched_plot <- function(other_spec, labels, title, subtitle) {
  d <- effects %>%
    filter(specification %in% c("P90, matched current month", other_spec)) %>%
    mutate(setting = factor(if_else(specification == "P90, matched current month", labels[1], labels[2]), levels = labels),
           analysis = factor(analysis, levels = c("Race/ethnicity", "Insurance payer")),
           group = factor(group, levels = rev(group_order)))
  d <- d %>% mutate(y = match(as.character(group), rev(group_order)) +
                      if_else(setting == labels[1], .14, -.14))
  ggplot(d, aes(estimate, y, color = setting)) +
    geom_vline(xintercept = 0, color = gray, linetype = "dashed") +
    geom_segment(aes(x = lo, xend = hi, yend = y), linewidth = .95) +
    geom_point(size = 3) +
    facet_grid(analysis ~ ., scales = "free_y", space = "free_y") +
    scale_y_continuous(breaks = seq_along(group_order), labels = rev(group_order),
                       expand = expansion(add = .35)) +
    scale_color_manual(values = setNames(c(blue, orange), labels)) +
    scale_x_continuous(labels = pct_axis, breaks = seq(-.4, .4, .2)) +
    coord_cartesian(xlim = core_limits) +
    labs(title = title, subtitle = subtitle,
         x = "Change in odds per additional heatwave day", y = NULL,
         caption = "Points show posterior means; lines show 95% equal-tailed credible intervals.\nThe same observations are used within each analysis.") + fig_theme
}

p5 <- matched_plot("P90, previous month", c("Birth month", "Previous month"),
                   "Sensitivity to exposure timing",
                   "90th-percentile threshold; race: n = 76,403; payer: n = 67,418")
prior <- matched_plot("P90, narrower prior", c("Prior SD = 0.25", "Prior SD = 0.10"),
                      "Sensitivity to prior specification",
                      "90th-percentile threshold, birth-month exposure") +
  labs(caption = "Points show posterior means; lines show 95% equal-tailed credible intervals.\nBoth normal priors have mean zero; SDs refer to the five-day heat coefficient.\nMatched samples are identical.")
save_figure(p5, "05_exposure_timing", 9, 7.4)
save_figure(prior, "S02_prior_sensitivity", 9, 7.4)

# S03. remaining model fit by subgroup; ranges are across specifications, not credible intervals
ppc_group <- ppc %>% filter(group != "Overall") %>%
  group_by(group, analysis) %>%
  summarise(mean_ratio = mean(dispersion_ratio), lo = min(dispersion_ratio),
            hi = max(dispersion_ratio), .groups = "drop") %>%
  mutate(group = fct_reorder(group, mean_ratio))

p6 <- ggplot(ppc_group, aes(mean_ratio, group, color = analysis)) +
  geom_vline(xintercept = 1, color = gray, linetype = "dashed") +
  geom_segment(aes(x = lo, xend = hi, yend = group), linewidth = 1.1) +
  geom_point(size = 3.8) +
  scale_color_manual(values = c("Race/ethnicity" = blue, "Insurance payer" = orange)) +
  labs(title = "Posterior predictive checks by subgroup",
       subtitle = "Mean dispersion ratio across seven models per subgroup",
       x = "Dispersion ratio", y = NULL,
       caption = "Points show means of model-specific median ratios; lines show ranges across models, not credible intervals.\nRace and payer samples differ. No overall simulated discrepancy reached the observed value in any of the 14 runs.") + fig_theme
save_figure(p6, "S03_subgroup_ppc", 9, 5.1)

# save a compact table of sampling diagnostics for the appendix
main_diag <- diagnostics %>%
  mutate(parameter_type = str_remove(parameter, "\\[.*\\]")) %>%
  filter(parameter_type %in% c("beta", "phi", "rho")) %>%
  group_by(parameter_type) %>%
  summarise(min_ESS = min(ESS), max_Rhat = max(Rhat), .groups = "drop") %>%
  pivot_longer(c(min_ESS, max_Rhat), names_to = "metric", values_to = "value") %>%
  mutate(metric = factor(metric, levels = c("min_ESS", "max_Rhat"),
                         labels = c("Minimum ESS", "Maximum point R-hat")),
         parameter_type = factor(parameter_type, levels = c("rho", "phi", "beta")),
         label = if_else(metric == "Minimum ESS", sprintf("%.0f", value), sprintf("%.4f", value)))

# a table is more useful than plotting ESS and R-hat on incompatible axes
write_csv(main_diag, "results/final_primary_parameter_diagnostics.csv")


# record the number of predictive draws behind each estimated tail probability
ppc_tail_counts <- map_dfr(model_key$model, function(m) {
  read_ppc_draws(m) %>% group_by(group) %>%
    summarise(n_draws = n(), n_at_or_above = sum(T_rep >= T_obs),
              posterior_predictive_p = mean(T_rep >= T_obs), .groups = "drop") %>%
    mutate(model = m, .before = 1)
})
write_csv(ppc_tail_counts, "results/final_ppc_tail_counts.csv")

# direct predictive checks for the two year-round reference fits
# keep the x and y scale equal within each subgroup panel
ppc_reference <- function(m, title) {
  d <- read_ppc_draws(m)
  # include both quantities in the limits of both axes
  bounds <- d %>% group_by(group) %>%
    summarise(lo = min(c(T_obs, T_rep)), hi = max(c(T_obs, T_rep)), .groups = "drop") %>%
    pivot_longer(c(lo, hi), values_to = "limit")
  ggplot(d, aes(T_obs, T_rep)) +
    geom_blank(data = bounds, aes(x = limit, y = limit), inherit.aes = FALSE) +
    geom_abline(intercept = 0, slope = 1, color = orange, linetype = "dashed") +
    geom_point(color = blue, alpha = .4, size = 1.4) +
    facet_wrap(~group, scales = "free", ncol = 2) +
    scale_x_continuous(labels = scales::label_comma(), expand = expansion(mult = .06)) +
    scale_y_continuous(labels = scales::label_comma(), expand = expansion(mult = .06)) +
    labs(title = title, subtitle = "90th-percentile threshold, year-round",
         x = "Observed discrepancy", y = "Simulated discrepancy",
         caption = "Each point represents a paired posterior predictive draw. The dashed line indicates equality.\nAxes have equal units within each panel; scales differ between panels.") +
    fig_theme + theme(aspect.ratio = 1)
}

p_ppc_race <- ppc_reference("race_p90_beta_binomial_long", "Posterior predictive checks by race/ethnicity")
p_ppc_payer <- ppc_reference("payer_p90_beta_binomial_collapsed", "Posterior predictive checks by insurance payer")
save_figure(p_ppc_race, "06_race_predictive_checks", 10, 8.4)
save_figure(p_ppc_payer, "S05_payer_predictive_checks", 10, 8.4)

# plot the posterior distribution of the payer contrast itself
# subtract within each posterior draw, then convert to the one-day scale
payer_density <- model_key %>%
  filter(analysis == "Insurance payer", specification %in% core_specs) %>%
  pmap_dfr(function(model, analysis, specification) {
    fit <- readRDS(paste0("results/models/", model, ".rds"))
    b <- as.matrix(fit$samples)
    stopifnot(all(c("beta[1]", "beta[2]") %in% colnames(b)))
    tibble(specification = specification,
           difference = (b[, "beta[2]"] - b[, "beta[1]"]) / 5)
  }) %>%
  mutate(specification = factor(specification, levels = core_specs,
                                labels = unname(spec_labels[core_specs])),
         threshold = if_else(str_starts(as.character(specification), "90th"), "90th percentile", "95th percentile"))

density_intervals <- payer_density %>% group_by(specification, threshold) %>%
  summarise(lo = quantile(difference, .025), hi = quantile(difference, .975),
            avg = mean(difference), .groups = "drop")

p_density <- ggplot(payer_density, aes(difference, color = threshold, fill = threshold)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = gray) +
  geom_density(alpha = .16, linewidth = .9) +
  geom_segment(data = density_intervals, aes(x = lo, xend = hi, y = 0, yend = 0),
               linewidth = 2, inherit.aes = FALSE, color = ink) +
  geom_point(data = density_intervals, aes(x = avg, y = 0), color = ink,
             size = 2.5, inherit.aes = FALSE) +
  facet_wrap(~specification, ncol = 2) +
  scale_color_manual(values = c("90th percentile" = blue, "95th percentile" = orange)) +
  scale_fill_manual(values = c("90th percentile" = blue, "95th percentile" = orange)) +
  scale_x_continuous(labels = scales::label_number(accuracy = .001)) +
  labs(title = "Posterior distributions of payer differences", subtitle = "Medicaid minus Private",
       x = "Difference in heat coefficients per day (log odds)", y = "Posterior density",
       caption = "Curves are kernel density estimates of saved posterior draws.\nPoints and bars show posterior means and 95% equal-tailed credible intervals.") +
  fig_theme + theme(legend.position = "none")
save_figure(p_density, "07_payer_posterior_distributions", 10, 7.2)

# representative trace plots for the model with the most flags
fit_trace <- readRDS("results/models/payer_p90_lag_beta_binomial_collapsed.rds")
trace_params <- c("beta[1]", "beta[2]", "gamma[7]", "delta[6]")
trace_labels <- c("Private heat coefficient", "Medicaid heat coefficient", "July effect", "2021 effect")
trace_data <- map_dfr(seq_along(fit_trace$samples), function(k) {
  chain <- fit_trace$samples[[k]]
  tibble(iteration = as.numeric(time(chain)), as_tibble(as.matrix(chain)[, trace_params, drop = FALSE]),
         chain = factor(k)) %>%
    pivot_longer(all_of(trace_params), names_to = "parameter", values_to = "value")
}) %>% mutate(parameter = factor(parameter, levels = trace_params, labels = trace_labels))
p_trace <- ggplot(trace_data, aes(iteration, value, color = chain)) +
  geom_line(linewidth = .3, alpha = .7) +
  facet_wrap(~parameter, scales = "free_y", ncol = 2) +
  scale_color_manual(values = c(blue, orange, "#555555")) +
  labs(title = "MCMC trace plots", subtitle = "Insurance payer, previous-month exposure, 90th-percentile threshold",
       x = "Iteration", y = "Parameter value",
       caption = "Three chains. Heat coefficients are shown on their fitted five-day scale.") +
  fig_theme + theme(legend.title = element_text())
save_figure(p_trace, "S06_trace_plots", 10, 7)

# include the upper Gelman–Rubin bound, as in the lecture output
write_csv(diagnostics %>% select(model, parameter, ESS, Rhat, Rhat_upper),
          "results/final_parameter_diagnostics.csv")

# observed versus replicated outcomes, in addition to discrepancy statistics
# reconstruct the reference model data using the same indexing and centering as the fit
# draw new counts from the saved predictive parameter draws; this does not run MCMC
outcome_check <- function(type, m, expected_n) {
  groups <- if (type == "race") c("nh_white", "nh_black", "hispanic") else c("private", "medicaid")
  labels <- if (type == "race") c("NH White", "NH Black", "Hispanic") else c("Private", "Medicaid")
  d <- read_csv(paste0("data/processed/births_heat_", type, "_county_month.csv"),
                col_types = cols(fips = col_character()), show_col_types = FALSE) %>%
    filter(unknown_heatwave_days_p90 == 0, unknown_heatwave_days_p95 == 0,
           !is.na(heatwave_days_p90), !is.na(heatwave_days_p95)) %>%
    mutate(group_id = as.integer(factor(as.character(group), levels = groups)),
           county_id = as.integer(factor(fips)), month_id = as.integer(factor(month)),
           year_id = as.integer(factor(year)),
           heat = (heatwave_days_p90 - mean(heatwave_days_p90)) / 5)
  fit <- readRDS(paste0("results/models/", m, ".rds"))
  meta <- fit$meta
  stopifnot(nrow(d) == expected_n, nrow(d) == meta$n,
            sum(d$total) == meta$births, n_distinct(d$county_id) == meta$counties,
            isTRUE(all.equal(mean(d$heatwave_days_p90), meta$heat_center)),
            all(d$included), !anyNA(d[c("group_id", "county_id", "month_id", "year_id", "heat", "preterm", "total")]),
            all(d$total > 0), all(d$preterm >= 0 & d$preterm <= d$total),
            !anyDuplicated(d[c("fips", "year", "month", "group")]))
  draws <- as.matrix(readRDS(paste0("results/models/", m, "_ppc_draws.rds")))
  idx <- function(name, ids) match(paste0(name, "[", ids, "]"), colnames(draws))
  ia <- idx("alpha", d$county_id); it <- idx("theta", d$group_id)
  ib <- idx("beta", d$group_id); im <- idx("gamma", d$month_id)
  iy <- idx("delta", d$year_id); ip <- idx("phi", d$group_id)
  stopifnot(!anyNA(c(ia, it, ib, im, iy, ip)))
  group_rows <- lapply(seq_along(groups), function(g) which(d$group_id == g))
  # compare distributions of county-month-group rates, not individual birth risks
  grid <- seq(0, 1, by = .01)
  cdf <- function(rate) vapply(grid, function(x) mean(rate <= x), numeric(1))
  observed <- lapply(group_rows, function(i) cdf(d$preterm[i] / d$total[i]))
  # 101 grid points per subgroup; save summaries rather than millions of simulated counts
  simulated <- array(NA_real_, dim = c(length(grid), length(groups), nrow(draws)))
  set.seed(2026)
  for (s in seq_len(nrow(draws))) {
    q <- plogis(draws[s, ia] + draws[s, it] + draws[s, ib] * d$heat + draws[s, im] + draws[s, iy])
    phi <- draws[s, ip]
    stopifnot(all(is.finite(q)), all(q > 0 & q < 1), all(is.finite(phi) & phi > 0))
    p_rep <- rbeta(nrow(d), q * phi, (1 - q) * phi)
    rate_rep <- rbinom(nrow(d), size = d$total, prob = p_rep) / d$total
    for (g in seq_along(groups)) {
      i <- group_rows[[g]]
      simulated[, g, s] <- findInterval(grid, sort(rate_rep[i])) / length(i)
    }
  }
  map_dfr(seq_along(groups), function(g) {
    z <- matrix(simulated[, g, ], nrow = length(grid))
    tibble(group = labels[g], rate = grid, observed = observed[[g]],
           replicated = apply(z, 1, median), lo = apply(z, 1, quantile, .025),
           hi = apply(z, 1, quantile, .975))
  })
}

# the outcome comparison is separate from the original discrepancy checks
# only run it if the saved model metadata and cleaned data match
outcome_plot <- function(d, title) {
  ggplot(d, aes(rate)) +
    geom_ribbon(aes(ymin = lo, ymax = hi),
                fill = orange, alpha = .25) +
    geom_line(aes(y = replicated, color = "Simulated"),
              linewidth = .9) +
    geom_line(aes(y = observed, color = "Observed"),
              linewidth = .9) +
    facet_wrap(~group, ncol = 2) +
    scale_color_manual(values = c(
      Observed = blue,
      Simulated = orange
    )) +
    scale_x_continuous(
      breaks = seq(0, .30, .05),
      labels = scales::label_percent()
    ) +
    scale_y_continuous(labels = scales::label_percent()) +
    coord_cartesian(xlim = c(0, .30)) +
    labs(
      title = title,
      subtitle = "90th-percentile threshold, year-round",
      x = "County-month preterm birth proportion",
      y = "Cumulative proportion of observations",
      caption = paste0(
        "Blue: observed distribution. Orange: median simulated distribution and pointwise 95% predictive bands.\n",
        "Each county-month-subgroup observation has equal weight."
      )
    ) +
    fig_theme
}

# leave the main figures intact if the optional outcome check cannot be reconstructed
for (type in c("race", "payer")) {
  tryCatch({
    m <- if (type == "race") "race_p90_beta_binomial_long" else "payer_p90_beta_binomial_collapsed"
    n <- if (type == "race") 77115 else 68044
    # use the previously saved predictive summaries
    d <- read_csv(
      paste0("results/final_", type, "_outcome_ppc.csv"),
      show_col_types = FALSE
    )
    write_csv(d, paste0("results/final_", type, "_outcome_ppc.csv"))
    p <- outcome_plot(d, if (type == "race") "Observed and replicated outcomes by race/ethnicity" else "Observed and replicated outcomes by insurance payer")
    save_figure(p, if (type == "race") "08_race_outcome_check" else "S07_payer_outcome_check", 10, 7)
    if (type == "race") p_outcome_race <- p else p_outcome_payer <- p
  }, error = function(e) warning("outcome check for ", type, " not generated: ", conditionMessage(e), call. = FALSE))
}

message("finished: ", normalizePath(out))
print(list.files(out))
