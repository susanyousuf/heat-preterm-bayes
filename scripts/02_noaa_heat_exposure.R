# NOAA heat exposure measures
# reference period: 1991-2020
# study period: 2016-2024

library(tidyverse)
library(arrow)
library(lubridate)

# load cleaned daily temperature data
noaa_daily <- open_dataset("data/processed/noaa_daily_clean", format = "parquet")

noaa_daily$schema 

# calculate historical p90 and p95 of Tmax for each county and month
# process one month at a time to avoid loading too much data into memory

thresholds <- map_dfr(1:12, function(m) {
  message("Calculating thresholds for month ", m)
  noaa_daily %>%
    filter(YEAR >= 1991, YEAR <= 2020, month(date) == !!m) %>%
    select(fips, tmax) %>%
    collect() %>%
    group_by(fips) %>%
    summarise(tmax_p90 = quantile(tmax, probs = 0.90, type = 7),
      tmax_p95 = quantile(tmax, probs = 0.95, type = 7),
      .groups = "drop") %>%
    mutate(month = m)})

# check thresholds
dim(thresholds)
head(thresholds)
summary(thresholds$tmax_p90)
summary(thresholds$tmax_p95)
sum(is.na(thresholds$tmax_p90))
sum(is.na(thresholds$tmax_p95))

# using separate thresholds for each county and month accounts 
# for differences in climate across counties and seasons

# should have 37,284 unique county-month thresholds, no NAs, 
# and p90 should never be greater than p95
stopifnot(nrow(thresholds) == 37284,
  !anyNA(thresholds$tmax_p90),
  !anyNA(thresholds$tmax_p95),
  !anyDuplicated(thresholds[c("fips", "month")]), 
  all(thresholds$tmax_p90 <= thresholds$tmax_p95))

# save thresholds so we don't have to recalculate them later
write_csv(thresholds, "data/processed/noaa_tmax_thresholds.csv")

# identify hot days and heat waves for 2016-2024
monthly_heat <- map_dfr(2016:2024, function(yr) {
  message("Processing heat exposure for ", yr)
  # include a day on either end of the year so we don't 
  # cut off heat waves that carry over into the next year
  start_date <- as.Date(paste0(yr, "-01-01")) - 1
  end_date <- as.Date(paste0(yr, "-12-31")) + 1
  noaa_daily %>%
    filter(date >= !!start_date, date <= !!end_date) %>%
    select(fips, date, YEAR, tmax) %>%
    collect() %>%
    mutate(month = month(date)) %>%
    left_join(thresholds, by = c("fips", "month")) %>%
    group_by(fips) %>%
    arrange(date, .by_group = TRUE) %>%
    mutate(hot_day_p90 = tmax > tmax_p90, 
           hot_day_p95 = tmax > tmax_p95,
      # a hot day is part of a heat wave if the day before 
      # or the day after is also a hot day
      heatwave_day_p90 = hot_day_p90 & (lag(hot_day_p90) | lead(hot_day_p90)), 
      heatwave_day_p95 = hot_day_p95 & (lag(hot_day_p95) | lead(hot_day_p95))) %>%
    ungroup() %>%
    filter(YEAR == yr) %>%
    
    # aggregate to county-month to match the births data
    group_by(fips, year = YEAR, month) %>%
    summarise(n_days = n(),
              hot_days_p90 = sum(hot_day_p90),
              hot_days_p95 = sum(hot_day_p95),
              heatwave_days_p90 = sum(heatwave_day_p90, na.rm = TRUE),
              heatwave_days_p95 = sum(heatwave_day_p95, na.rm = TRUE),
              any_heatwave_p90 = as.integer(any(heatwave_day_p90)),
              any_heatwave_p95 = as.integer(any(heatwave_day_p95)),
              unknown_heatwave_days_p90 = sum(is.na(heatwave_day_p90)),
              unknown_heatwave_days_p95 = sum(is.na(heatwave_day_p95)),
              .groups = "drop")})

# take a look at the monthly data
dim(monthly_heat)
glimpse(monthly_heat)

summary(monthly_heat)

colSums(is.na(monthly_heat))

# how many county-months had at least one heat wave?
monthly_heat %>% count(any_heatwave_p90)
monthly_heat %>% count(any_heatwave_p95)

# check for duplicate county-months
monthly_heat %>%
  count(fips, year, month) %>%
  filter(n > 1)

# see which months have days with unknown heat-wave status
monthly_heat %>%
  filter(unknown_heatwave_days_p90 > 0 |
           unknown_heatwave_days_p95 > 0) %>%
  group_by(year, month) %>%
  summarise(unknown_p90 = sum(unknown_heatwave_days_p90), 
            unknown_p95 = sum(unknown_heatwave_days_p95), 
            .groups = "drop")

# all unknown days fall in December 2024 (210 for p90 and 132 for p95) 
# we don't have data for Jan 1, 2025, so we can't always tell 
# if a hot day on Dec 31 was part of a heat wave 
# monthly counts only include confirmed heat-wave days

# final checks: 
# 3,107 counties x 108 months = 335,556 rows
# no duplicates or missing calendar days 
# p95 counts should not exceed p90 counts
# heat-wave days should not exceed hot days 
stopifnot(nrow(monthly_heat) == 335556, 
          !anyDuplicated(monthly_heat[c("fips", "year", "month")]), 
          all(monthly_heat$n_days == 
                days_in_month(make_date(monthly_heat$year, 
                                        monthly_heat$month))), 
          all(monthly_heat$hot_days_p95 <= monthly_heat$hot_days_p90),
          all(monthly_heat$hot_days_p90 <= monthly_heat$n_days),
          all(monthly_heat$heatwave_days_p95 <= monthly_heat$heatwave_days_p90),
          all(monthly_heat$heatwave_days_p90 <= monthly_heat$hot_days_p90),
          all(monthly_heat$heatwave_days_p95 <= monthly_heat$hot_days_p95))


# save monthly heat data for the merge with natality data
write_csv(monthly_heat, "data/processed/noaa_county_month.csv")