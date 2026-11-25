# NOAA daily temperature data
# county-level daily Tmax and Tmin
# reference period: 1991-2020
# study period: 2016-2024


library(tidyverse)
library(arrow)
library(lubridate)

# access EpiNOAA data

# use Arrow to access the NOAA data on AWS without downloading everything 
bucket <- s3_bucket("noaa-nclimgrid-daily-pds",
                    anonymous = TRUE, 
                    region = "us-east-1") 

# see what folders are available 
bucket$ls("EpiNOAA/v1-0-0/parquet")

# open the county-level data
epi <- open_dataset(bucket$path("EpiNOAA/v1-0-0/parquet/cty"))

# take a look at the variable names and data types
epi$schema
epi %>%
  head(5) %>%
  collect() 

# each dated row represents one county on one day
# fips is already character, so leading zeros are preserved
# Tmax and Tmin are stored as text and need to be numeric
# the dates look shifted, so check the time zone first


# we need 1991-2020 for the historical reference and
# 2016-2024 to match the births data

# pull a few rows to get a feel for the data
daily <- epi %>%
  filter(YEAR >= 1991, YEAR <= 2024) %>%
  select(fips, date, YEAR, tmax, tmin, STATUS) %>%
  head(10) %>%
  collect() 

glimpse(daily)
print(daily)

# fips codes have five digits and temperatures look reasonable
# dates look a day earlier than expected; check the time zone below

# check processing status

# start with 2020
status <- epi %>%
  filter(YEAR == 2020) %>% 
  count(STATUS) %>%  # count rows by status, not counties
  collect() 

print(status)

# all 1,155,804 rows in 2020 are scaled
# STATUS tells us which processing stage the data are in
# scaled records have gone through NOAA's scaling process
# check other years before deciding which records to keep

status_24 <- epi %>%
  filter(YEAR == 2024) %>% 
  count(STATUS) %>% 
  collect() 
print(status_24)

# 2024 has 1,155,804 scaled rows and 96,317 prelim rows

# check the status for every year
epi %>%
  filter(YEAR >= 1991, YEAR <= 2024) %>%
  count(YEAR, STATUS) %>%
  collect() %>%
  print(n = Inf)

# the full check confirms the 2024 counts
# see which months have prelim records
prelim_dates <- epi %>% 
  filter(YEAR == 2024, STATUS == "prelim") %>% 
  select(date) %>% 
  collect() 

prelim_dates %>% 
  mutate(date = as.Date(date, tz = "UTC"), 
         month = month(date)) %>%
  count(month)

# all 96,317 prelim rows are from December 2024
# check if we already have scaled data for those same days

# compare scaled and prelim counts by month
status_month <- epi %>%
  filter(YEAR == 2024) %>%
  select(date, STATUS) %>%
  collect() %>%
  mutate(date = as.Date(date, tz = "UTC"),
    month = month(date)) %>%
  count(month, STATUS)

print(status_month, n = Inf)

# December has 96,317 rows of each status
# there are also 18,642 scaled rows with no date


# check if we have more than one row per county and day in December
dec_2024 <- epi %>%
  filter(YEAR == 2024) %>%
  select(fips, date, STATUS, tmax, tmin) %>%
  collect() %>%
  mutate(date = as.Date(date, tz = "UTC")) %>%
  filter(month(date) == 12)

dec_2024 %>%
  count(fips, date) %>%
  count(n)
# 96,317 county-days in December, each appearing twice
# one scaled and one prelim record for each day

# take a look at the rows with no date
date_check <- epi %>%
  filter(YEAR == 2024) %>%
  select(fips, date, STATUS) %>%
  collect() %>%
  mutate(date_utc = as.Date(date, tz = "UTC"))

date_check %>%
  filter(is.na(date_utc)) %>%
  head(10)
# some scaled rows have a fips code but no date
# see if there is any way to assign them to a day before dropping them

# compare scaled and prelim temperatures for the same county and day
# convert temperatures to numeric first
dec_compare <- dec_2024 %>%
  mutate(tmax = as.numeric(trimws(tmax)),    # remove spaces and convert to numeric
         tmin = as.numeric(trimws(tmin)), 
         tmax = na_if(tmax, -999.99),        # replace -999.99 with NA
         tmin = na_if(tmin, -999.99)) %>%
  pivot_wider(id_cols = c(fips, date),       # put scaled and prelim side by side
              names_from = STATUS, 
              values_from = c(tmax, tmin))

# see how often the scaled and prelim temperatures differ
dec_compare %>%
  summarise(total = n(), 
            same_tmax = sum(tmax_scaled == tmax_prelim, na.rm = TRUE), 
            different_tmax = sum(tmax_scaled  != tmax_prelim, na.rm = TRUE), 
            same_tmin = sum(tmin_scaled == tmin_prelim, na.rm = TRUE), 
            different_tmin = sum(tmin_scaled != tmin_prelim, na.rm = TRUE), 
            missing_pairs_tmax = sum(is.na(tmax_scaled) | is.na(tmax_prelim)),    # pairs where either value is missing
            missing_pairs_tmin = sum(is.na(tmin_scaled) | is.na(tmin_prelim)))

# out of 96,317 pairs, Tmax differs in 95,496 and Tmin in 95,820
# no missing temperatures in either version for these pairs

# check missing dates and temperature values

# look at a few rows with missing dates
epi %>%
  filter(YEAR == 2024) %>% 
  filter(is.na(date)) %>%
  select(fips, YEAR, date, STATUS, tmax, tmin) %>% 
  head(10) %>% 
  collect() 

# the rows we looked at also have temperatures of -999.99
# recode these as NA and drop rows we can't assign to a date

# look at a few scaled and prelim temperatures side by side
dec_compare %>% 
  select(fips, date, tmax_scaled, tmax_prelim, tmin_scaled, tmin_prelim) %>% 
  head(10)

# the two versions give different temperatures for the same county-day

# check for missing temperatures in both versions
dec_compare %>%
  summarise(missing_tmax_scaled = sum(is.na(tmax_scaled)), 
            missing_tmax_prelim = sum(is.na(tmax_prelim)), 
            missing_tmin_scaled = sum(is.na(tmin_scaled)), 
            missing_tmin_prelim = sum(is.na(tmin_prelim)))

## no missing temperatures in the December pairs after recoding -999.99

# check the time zone

# dates look shifted in R, so check how they are being displayed
attr(daily$date, "tzone")

# compare the same timestamps in UTC and New York time
tibble(original = daily$date,
  utc = format(daily$date, tz = "UTC"),
  new_york = format(daily$date, tz = "America/New_York"))

# take another look at the raw temperature values
daily %>%
  select(fips, date, tmax, tmin, STATUS) %>%
  print(n = 10)
# R displays these timestamps in New York time, which can shift the date
# back to the previous evening. use UTC so days end up in the right month

# test the cleaning process on 2024

# start with 2024 since it has both scaled and prelim records
# use UTC dates, convert temperatures to numeric and replace -999.99 with NA
daily_2024 <- epi %>%
  filter(YEAR == 2024) %>%
  select(fips, date, YEAR, tmax, tmin, STATUS) %>%
  collect() %>%
  mutate(date = as.Date(date, tz = "UTC"),
    tmax = as.numeric(trimws(tmax)),
    tmin = as.numeric(trimws(tmin)),
    tmax = na_if(tmax, -999.99),
    tmin = na_if(tmin, -999.99))

# check missing dates and temperatures before dropping anything
daily_2024 %>%
  summarise(total = n(),
    missing_dates = sum(is.na(date)),
    missing_tmax = sum(is.na(tmax)),
    missing_tmin = sum(is.na(tmin)))

# drop rows with no date since we can't assign them to a day
# keep scaled over prelim if both exist for the same county and day

daily_2024_clean <- daily_2024 %>%
  filter(!is.na(date)) %>%
  arrange(fips, date, desc(STATUS == "scaled")) %>%
  distinct(fips, date, .keep_all = TRUE)

# make sure there is only one row per county and day
daily_2024_clean %>%
  count(fips, date, name = "n") %>%
  summarise(total_county_days = n(),
    duplicates = sum(n > 1))

# see which processing statuses are left
daily_2024_clean %>%
  count(STATUS)

# check for missing temperatures, odd values or Tmax below Tmin
daily_2024_clean %>%
  summarise(missing_tmax = sum(is.na(tmax)),
    missing_tmin = sum(is.na(tmin)),
    min_tmax = min(tmax, na.rm = TRUE),
    max_tmax = max(tmax, na.rm = TRUE),
    min_tmin = min(tmin, na.rm = TRUE),
    max_tmin = max(tmin, na.rm = TRUE),
    tmax_below_tmin = sum(tmax < tmin, na.rm = TRUE))

# prelim is only kept if there is no scaled record for that county-day
# 2024 now has only scaled records, no missing temperatures or duplicates

# check how many counties and dates we have 
daily_2024_clean %>%
  summarise(n_counties = n_distinct(fips),
            n_dates = n_distinct(date), 
            first_date = min(date), 
            last_date = max(date), 
            missing_fips = sum(is.na(fips)))

# does each county have a full year of data?
daily_2024_clean %>%
  count(fips, name = "n_days") %>% 
  count(n_days, name = "n_counties")

# all 3,107 counties have 366 days of data in 2024, including Feb 29
# no missing fips codes, dates or duplicate county-days
# we need consecutive daily observations to identify heat waves later

# check for duplicates within scaled and prelim separately
daily_2024 %>%
  filter(!is.na(date)) %>%
  count(fips, date, STATUS) %>%
  filter(n > 1)

# no duplicates within either status, so we can keep scaled over prelim
# without having to choose between records of the same status

# functions to clean and check all years

# load one year at a time and fix dates, temperature types and missing values
read_daily <- function(year) {
  epi %>%
    filter(YEAR == !!year) %>%
    select(fips, date, YEAR, tmax, tmin, STATUS) %>%
    collect() %>%
    mutate(date = as.Date(date, tz = "UTC"),
      tmax = as.numeric(tmax),
      tmin = as.numeric(tmin),
      tmax = na_if(tmax, -999.99),
      tmin = na_if(tmin, -999.99))}

# drop missing dates and keep scaled over prelim for duplicate county-daysclean_daily <- function(year, pre_clean = read_daily(year)) {
  pre_clean %>%
    filter(!is.na(date)) %>%
    arrange(fips, date, desc(STATUS == "scaled")) %>%
    distinct(fips, date, .keep_all = TRUE)

# make sure the functions give us the same results for 2024
identical(daily_2024_clean, clean_daily(2024, daily_2024))
# TRUE means we get the same cleaned data as before

# load the first year of the reference period
daily_1991 <- read_daily(1991)

# test the same cleaning function on 1991
daily_1991_clean <- clean_daily(1991, daily_1991)

# take a look at the cleaned data
dim(daily_1991_clean)
glimpse(daily_1991_clean)

# check the counties and dates covered
daily_1991_clean %>% 
  summarise(n_counties = n_distinct(fips), 
            n_dates = n_distinct(date), 
            first_date = min(date), 
            last_date = max(date), 
            missing_fips = sum(is.na(fips)))

# check how many days of data each county has
daily_1991_clean %>%
  count(fips, name = "n_days") %>%
  count(n_days, name = "n_counties")

# see which processing statuses are left
daily_1991_clean %>% 
  count(STATUS)

# 1991 has 1,134,055 county-days across 3,107 counties
# all counties have 365 days, no missing fips codes and only scaled records

# do 1991 and 2024 have the same fips codes?
setequal(daily_1991_clean$fips, daily_2024_clean$fips)

# both years have the same 3,107 counties

# check temperature ranges, missing values and Tmax below Tmin
daily_1991_clean %>%
  summarise(missing_tmax = sum(is.na(tmax)),
            missing_tmin = sum(is.na(tmin)),
            min_tmax = min(tmax, na.rm = TRUE),
            max_tmax = max(tmax, na.rm = TRUE),
            min_tmin = min(tmin, na.rm = TRUE),
            max_tmin = max(tmin, na.rm = TRUE),
            tmax_below_tmin = sum(tmax < tmin, na.rm = TRUE))

# no missing temperatures, -999.99 values or Tmax below Tmin
# temperature ranges look reasonable

# check missing values in the original 1991 data
daily_1991 %>%
  summarise(total = n(),
    missing_dates = sum(is.na(date)),
    missing_tmax = sum(is.na(tmax)),
    missing_tmin = sum(is.na(tmin)))

# check status before cleaning
daily_1991 %>%
  count(STATUS)

# check for duplicates within each status
daily_1991 %>%
  filter(!is.na(date)) %>%
  count(fips, date, STATUS) %>%
  filter(n > 1)

# compare row counts before and after cleaning
nrow(daily_1991)
nrow(daily_1991_clean)

# 1991 only has scaled records and no duplicate county-days with valid dates
# dropping 21,749 rows with no date leaves 1,134,055 county-days


# put the same checks into a function so we can run them for every year
# keep one row of results per year
validate_daily <- function(pre_clean, post_clean, year) { 
  # get all dates in the year, including leap day if there is one
  expected_dates <- seq(as.Date(paste0(year, "-01-01")), 
                        as.Date(paste0(year, "-12-31")), 
                        by = "day")
  # count days per county
  county_days <- post_clean %>%
    count(fips, name = "n_days")
  
  tibble(year = year, 
         # row counts and missing values before cleaning
         n_rows_before = nrow(pre_clean), 
         missing_dates = sum(is.na(pre_clean$date)), 
         missing_tmax_before = sum(is.na(pre_clean$tmax)), 
         missing_tmin_before = sum(is.na(pre_clean$tmin)), 
         n_rows_removed = nrow(pre_clean) - nrow(post_clean), 
         n_rows_after = nrow(post_clean),
         # counties and dates covered
         n_counties = n_distinct(post_clean$fips),  
         n_dates = n_distinct(post_clean$date),
         first_date = min(post_clean$date),
         last_date = max(post_clean$date),
         missing_fips = sum(is.na(post_clean$fips)),
         # missing temperatures and duplicates after cleaning
         missing_tmax_after = sum(is.na(post_clean$tmax)), 
         missing_tmin_after = sum(is.na(post_clean$tmin)),
         duplicates = sum(duplicated(post_clean[c("fips", "date")])),
         # temperature ranges and Tmax below Tmin
         min_tmax = min(post_clean$tmax, na.rm = TRUE), 
         max_tmax = max(post_clean$tmax, na.rm = TRUE),
         min_tmin = min(post_clean$tmin, na.rm = TRUE),
         max_tmin = max(post_clean$tmin, na.rm = TRUE),
         tmax_below_tmin = sum(post_clean$tmax < post_clean$tmin, na.rm = TRUE),
         # status after cleaning
         n_scaled = sum(post_clean$STATUS == "scaled", na.rm = TRUE), 
         n_prelim = sum(post_clean$STATUS == "prelim", na.rm = TRUE), 
         # check for missing days and changes in county coverage
  expected_n_dates = length(expected_dates),
  complete_calendar = setequal(post_clean$date, expected_dates),
  counties_incomplete = sum(county_days$n_days != length(expected_dates)),
  same_fips_as_2024 = setequal(post_clean$fips, daily_2024_clean$fips),
  # check for duplicates within each status
  within_status_duplicates = sum(duplicated(
    pre_clean %>%
      filter(!is.na(date)) %>%
      select(fips, date, STATUS))),
  # check for missing or unexpected statuses
  other_status_before = sum(
    !pre_clean$STATUS %in% c("scaled", "prelim")))
  }

# test the validation function on the two years we already cleaned
validation_1991 <- validate_daily(daily_1991, daily_1991_clean, 1991)
validation_2024 <- validate_daily(daily_2024, daily_2024_clean, 2024)

# put both years of results in one table
annual_validation <- bind_rows(validation_1991, validation_2024)

View(annual_validation)

# check coverage, duplicates within status and unexpected statuses
annual_validation %>%
  select(year, expected_n_dates, complete_calendar, counties_incomplete, 
         same_fips_as_2024, within_status_duplicates, other_status_before)

# both years pass the same checks we ran individually
# same 3,107 counties, complete daily coverage, no duplicates within status
# and no unexpected statuses
# we can now use the same process for the rest of the years

# clean and validate all years (1991-2024)

# create a folder for the cleaned daily data
dir.create("data/processed/noaa_daily_clean", recursive = TRUE, showWarnings = FALSE)

# set the years and start a list for the validation results
years <- 1991:2024
validation_results <- list()

# process one year at a time so we don't load the entire dataset into memory
for (year in years) {
  message("Processing ", year)
  # reuse the 1991 and 2024 data we already loaded
  if (year == 1991) {
    pre_clean <- daily_1991
  } else if (year == 2024) {
    pre_clean <- daily_2024
  } else {
    pre_clean <- read_daily(year)}

post_clean <- clean_daily(year, pre_clean)
  
# run the checks before and after cleaning
check <- validate_daily(pre_clean, post_clean, year)
  
# flag any year that fails one or more checks
check <- check %>%
   mutate(checks_passed = complete_calendar &
      counties_incomplete == 0 &
      same_fips_as_2024 &
      missing_fips == 0 &
      missing_tmax_after == 0 &
      missing_tmin_after == 0 &
      duplicates == 0 &
      within_status_duplicates == 0 &
      other_status_before == 0 &
      tmax_below_tmin == 0)
  
# keep the results for each year
validation_results[[as.character(year)]] <- check
  
# only save the cleaned data if all checks pass
if (isTRUE(check$checks_passed)) {
  # save as Parquet to keep files small and easy to load with Arrow
  arrow::write_parquet(
    post_clean,
    paste0("data/processed/noaa_daily_clean/daily_", year, ".parquet"))
  message(year, " complete")
} else {
  message(year, " needs further review")}}

# combine the results for all 34 years
annual_validation <- bind_rows(validation_results)

View(annual_validation)

# see if any years need another look
annual_validation %>%
  filter(!checks_passed)

# how many years passed?
annual_validation %>%
  count(checks_passed)

# all 34 years passed
# we have daily data for the same 3,107 counties from 1991-2024

# check how many rows we started with, removed and kept
annual_validation %>%
  summarise( n_years = n_distinct(year),
    total_before = sum(n_rows_before),
    total_removed = sum(n_rows_removed),
    total_after = sum(n_rows_after),
    missing_dates_removed = sum(missing_dates),
    overlapping_records_removed = sum(n_rows_removed - missing_dates),
    total_scaled = sum(n_scaled),
    total_prelim = sum(n_prelim))

# check the overall temperature ranges
annual_validation %>%
  summarise(min_tmax = min(min_tmax),
    max_tmax = max(max_tmax),
    min_tmin = min(min_tmin),
    max_tmin = max(max_tmin))

# started with 39,393,653 rows across 1991-2024
# removed 711,503 rows with no date and 96,317 overlapping records
# left with 38,585,833 county-days, all scaled
#
# all 3,107 counties have complete daily coverage over the 34 years
# no missing temperatures, -999.99 values or Tmax below Tmin
# make sure we saved a Parquet file for every year
saved_files <- list.files("data/processed/noaa_daily_clean",pattern = "\\.parquet$")
length(saved_files)
setdiff(paste0("daily_", years, ".parquet"), saved_files)
write_csv(annual_validation, "data/validation/noaa_annual_validation.csv")