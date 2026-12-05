# load functions from 08 w/o running the main models again
old_options <- options(subgroup.helpers_only = TRUE)
tryCatch(source("scripts/08_subgroup_mod_extended.R"),
         finally = options(old_options))

# use the same likelihood as the final models in 08
likelihood <- "beta_binomial"
# start with summer p95. add the other analyses if we have time.
# choices: summer, lag, prior
analyses_to_run <- c("summer")
thresholds <- c("p95") # add "p90" if needed
subgroups <- c("race", "payer")

# get previous-month exposure from the NOAA data, not the births data.
# otherwise a missing/suppressed birth row could give us the wrong month.
if ("lag" %in% analyses_to_run) {
  noaa <- read_csv("data/processed/noaa_county_month.csv",
                   col_types = cols(fips = col_character()), show_col_types = FALSE)
  stopifnot(!anyDuplicated(noaa[, c("fips", "year", "month")]))
  # shift each NOAA row forward one month to match the following month's births
  lag_heat <- noaa %>% transmute(fips, year = year + as.integer(month == 12),
                                 month = if_else(month == 12, 1L, as.integer(month + 1)),
                                 lag_p90 = heatwave_days_p90, lag_p95 = heatwave_days_p95,
                                 lag_unknown_p90 = unknown_heatwave_days_p90,
                                 lag_unknown_p95 = unknown_heatwave_days_p95)
}

for (type in subgroups) {
  d <- if (type == "race") race_common else payer_common
  for (threshold in thresholds) {
    exposure <- paste0("heatwave_days_", threshold)
    prefix <- paste(type, threshold, sep = "_")
    if ("summer" %in% analyses_to_run) {
      # May through September, same model and priors
      fit_subgroup(d, type, exposure, paste(prefix, "summer", likelihood, sep = "_"),
                   likelihood, months = 5:9)
    }
    if ("lag" %in% analyses_to_run) {
      # Jan 2016 is dropped if Dec 2015 isn't in the monthly NOAA file.
      # fit both current and previous month on the same rows for comparison.
      lag_data <- d %>% left_join(lag_heat, by = c("fips", "year", "month")) %>%
        filter(lag_unknown_p90 == 0, lag_unknown_p95 == 0,
               !is.na(lag_p90), !is.na(lag_p95))
      print(tibble(type = type, before = nrow(d), after = nrow(lag_data)))
      fit_subgroup(lag_data, type, exposure, paste(prefix, "current_matched", likelihood, sep = "_"), likelihood)
      fit_subgroup(lag_data, type, paste0("lag_", threshold),
                   paste(prefix, "lag", likelihood, sep = "_"), likelihood)
    }
    if ("prior" %in% analyses_to_run) {
      # try a narrower zero-centered prior, not a literature-derived prior
      fit_subgroup(d, type, exposure, paste(prefix, "prior_sd10", likelihood, sep = "_"),
                   likelihood, beta_sd = .10)
    }}}
