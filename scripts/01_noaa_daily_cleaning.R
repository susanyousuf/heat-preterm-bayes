# NOAA daily temperature data
# County-level daily maximum and minimum temperatures

# --------------------------------------------------
# Load packages
# --------------------------------------------------

library(tidyverse)
library(arrow)
library(lubridate)

# --------------------------------------------------
# Access the EpiNOAA dataset
# --------------------------------------------------

# EpiNOAA stores daily NOAA temperature data on AWS.
# Arrow lets us access the data without downloading the entire dataset.
bucket <- s3_bucket("noaa-nclimgrid-daily-pds",
                    anonymous = TRUE, 
                    region = "us-east-1") 

# Check available folders in the S3 bucket. 
bucket$ls("EpiNOAA/v1-0-0/parquet")

# Open the county-level Parquet dataset.
epi <- open_dataset(bucket$path("EpiNOAA/v1-0-0/parquet/cty"))

# --------------------------------------------------
# Check data structure
# --------------------------------------------------

# Check variable names and data types.
epi$schema
epi %>%
  head(5) %>%
  collect() 

# - Each dated record represents a county on a given day. 
# - FIPS is stored as character, which preserves leading zeros.
# - Tmax and Tmin are stored as text and need to be converted to numeric.
# - Dates are stored as timestamps and appear shifted. Check the time zone before extracting dates.

# --------------------------------------------------
# Define the reference and study periods
# --------------------------------------------------

# Use 1991-2020 as the historical temperature reference period.
# Birth data cover 2016-2024, so we need daily temperatures from 1991-2024.

# Pull a small sample to get familiar with the data.
daily <- epi %>%
  filter(YEAR >= 1991, YEAR <= 2024) %>%
  select(fips, date, YEAR, tmax, tmin, STATUS) %>%
  head(10) %>%
  collect() 

glimpse(daily)
print(daily)

# Sample records contain five-digit FIPS codes and daily Tmax and Tmin.
# Temperature values look reasonable but are still stored as text.
# Dates appear one day earlier than expected. Check the time zone before aggregating by month.

# --------------------------------------------------
# Explore temperature processing statuses
# --------------------------------------------------

# Start by checking the processing statuses in 2020. 
status <- epi %>%
  filter(YEAR == 2020) %>% # Select 2020 records.
  count(STATUS) %>% # Count records by status, not by county.
  collect() # Bring the results into R.

print(status)

# All 1,155,804 records in 2020 have scaled status.
# STATUS indicates the processing stage of the temperature data. 
# Scaled records have undergone NOAA's scaling procedure.
# Check other years before deciding whether to filter by status.

status_24 <- epi %>%
  filter(YEAR == 2024) %>% 
  count(STATUS) %>% 
  collect() 
print(status_24)

# Earlier years contain scaled records. 
# In 2024, there are 1,155,804 scaled and 96,317 preliminary records.

# Check processing statuses across the full 1991-2024 period.
epi %>%
  filter(YEAR >= 1991, YEAR <= 2024) %>%
  count(YEAR, STATUS) %>%
  collect() %>%
  print(n = Inf)

# The full-period check confirms the 2024 counts.
# Find out which months contain preliminary records.
prelim_dates <- epi %>% 
  filter(YEAR == 2024, STATUS == "prelim") %>% 
  select(date) %>% 
  collect() 

prelim_dates %>% 
  mutate(date = as.Date(date, tz = "UTC"), 
         month = month(date)) %>%
  count(month)

# All 96,317 preliminary records are from December 2024. 
# Check whether these overlap with scaled records for the same county and date.

# Compare processing statuses by month in 2024.
status_month <- epi %>%
  filter(YEAR == 2024) %>%
  select(date, STATUS) %>%
  collect() %>%
  mutate(date = as.Date(date, tz = "UTC"),
    month = month(date)) %>%
  count(month, STATUS)

print(status_month, n = Inf)

# December contains 96,317 records of each status.
# Another 18,642 scaled records have missing dates.


# Check whether December has multiple records for the same county and date.
dec_2024 <- epi %>%
  filter(YEAR == 2024) %>%
  select(fips, date, STATUS, tmax, tmin) %>%
  collect() %>%
  mutate(date = as.Date(date, tz = "UTC")) %>%
  filter(month(date) == 12)

dec_2024 %>%
  count(fips, date) %>%
  count(n)
# December contains 96,317 unique county-days, each appearing twice. 
# Each pair contains one scaled and one preliminary record.

# Look at records with missing dates
date_check <- epi %>%
  filter(YEAR == 2024) %>%
  select(fips, date, STATUS) %>%
  collect() %>%
  mutate(date_utc = as.Date(date, tz = "UTC"))

date_check %>%
  filter(is.na(date_utc)) %>%
  head(10)
# Some scaled records have valid FIPS codes but no date. 
# Check whether these records can be assigned to a specific day before removing them.

# Compare scaled vs preliminary temperatures in December 2024. 
# Convert temperatures to numeric before comparing the two versions.
dec_compare <- dec_2024 %>%
  mutate(tmax = as.numeric(trimws(tmax)),    # Remove extra spaces and convert to numeric.
         tmin = as.numeric(trimws(tmin)), 
         tmax = na_if(tmax, -999.99),        # Recode the sentinel value as NA.
         tmin = na_if(tmin, -999.99)) %>%
  pivot_wider(id_cols = c(fips, date),       # Put scaled and prelim in separate columns for comparison.
              names_from = STATUS, 
              values_from = c(tmax, tmin))

# Check how often the two temperature versions agree or differ.
dec_compare %>%
  summarise(total = n(), 
            same_tmax = sum(tmax_scaled == tmax_prelim, na.rm = TRUE), 
            different_tmax = sum(tmax_scaled  != tmax_prelim, na.rm = TRUE), 
            same_tmin = sum(tmin_scaled == tmin_prelim, na.rm = TRUE), 
            different_tmin = sum(tmin_scaled != tmin_prelim, na.rm = TRUE), 
            missing_pairs_tmax = sum(is.na(tmax_scaled) | is.na(tmax_prelim)),    # County-days where either value is missing.
            missing_pairs_tmin = sum(is.na(tmin_scaled) | is.na(tmin_prelim)))

# Of the 96,317 paired county-days, Tmax differs in 95,496 and Tmin in 95,820. 
# No missing values were found in either processing version for these pairs.

# --------------------------------------------------
# Investigate missing dates and sentinel values
# --------------------------------------------------

# Inspect records with missing dates.
epi %>%
  filter(YEAR == 2024) %>% 
  filter(is.na(date)) %>%
  select(fips, YEAR, date, STATUS, tmax, tmin) %>% 
  head(10) %>% 
  collect() 

# Sampled records with missing dates also have temperatures coded as -999.99. 
# Recode this sentinel value as NA and remove records that cannot be assigned to a date.

# Look at a few paired temperature values from December.
dec_compare %>% 
  select(fips, date, tmax_scaled, tmax_prelim, tmin_scaled, tmin_prelim) %>% 
  head(10)

# Scaled and preliminary values differ even when they represent the same county and date.

# Check for missing temperatures in both processing versions.
dec_compare %>%
  summarise(missing_tmax_scaled = sum(is.na(tmax_scaled)), 
            missing_tmax_prelim = sum(is.na(tmax_prelim)), 
            missing_tmin_scaled = sum(is.na(tmin_scaled)), 
            missing_tmin_prelim = sum(is.na(tmin_prelim)))

# No missing temperatures were found in the paired December records after recoding sentinel values.

# --------------------------------------------------
# Check date format and time zone
# --------------------------------------------------

# Dates appear shifted in the console. Check the time zone before extracting month and year.
attr(daily$date, "tzone")

# Compare how the timestamps appear in UTC and New York time.
tibble(original = daily$date,
  utc = format(daily$date, tz = "UTC"),
  new_york = format(daily$date, tz = "America/New_York"))

# Inspect a few temperature values. Tmax and Tmin are still stored as text. 
daily %>%
  select(fips, date, tmax, tmin, STATUS) %>%
  print(n = 10)
# R displays the timestamps in New York time, which can shift the displayed date to the previous evening. 
# Use UTC when converting timestamps to dates so observations are assigned to the correct day and month.

# --------------------------------------------------
# Clean and validate daily temperatures for 2024
# --------------------------------------------------

# Use 2024 to develop and test the cleaning process. 
# Convert timestamps to dates using UTC, convert temperatures to numeric, and recode sentinel values as NA.
daily_2024 <- epi %>%
  filter(YEAR == 2024) %>%
  select(fips, date, YEAR, tmax, tmin, STATUS) %>%
  collect() %>%
  mutate(date = as.Date(date, tz = "UTC"),
    tmax = as.numeric(trimws(tmax)),
    tmin = as.numeric(trimws(tmin)),
    tmax = na_if(tmax, -999.99),
    tmin = na_if(tmin, -999.99))

# Check missing dates and temperatures before removing rows.
daily_2024 %>%
  summarise(total = n(),
    missing_dates = sum(is.na(date)),
    missing_tmax = sum(is.na(tmax)),
    missing_tmin = sum(is.na(tmin)))

# Remove records with missing dates since they cannot be assigned to a county-day. 
# Keep scaled over prelim when both exist for the same county and date.

daily_2024_clean <- daily_2024 %>%
  filter(!is.na(date)) %>%
  arrange(fips, date, desc(STATUS == "scaled")) %>%
  distinct(fips, date, .keep_all = TRUE)

# Check that each county has only one record per date.
daily_2024_clean %>%
  count(fips, date, name = "n") %>%
  summarise(total_county_days = n(),
    duplicates = sum(n > 1))

# Check which statuses remain after cleaning.
daily_2024_clean %>%
  count(STATUS)

# Check missing temperatures, temperature ranges, and whether Tmax is ever below Tmin.
daily_2024_clean %>%
  summarise(missing_tmax = sum(is.na(tmax)),
    missing_tmin = sum(is.na(tmin)),
    min_tmax = min(tmax, na.rm = TRUE),
    max_tmax = max(tmax, na.rm = TRUE),
    min_tmin = min(tmin, na.rm = TRUE),
    max_tmin = max(tmin, na.rm = TRUE),
    tmax_below_tmin = sum(tmax < tmin, na.rm = TRUE))

# The cleaning process keeps preliminary records only when no scaled record exists for the same county-day. 
# In 2024, all retained records have scaled status, with no missing temperatures or duplicate county-days.

# 2024 validation results
#
# Check                  Before cleaning    After cleaning
# Total records          1,252,121          1,137,162
# Missing dates          18,642             0
# Missing Tmax           18,642             0
# Missing Tmin           18,642             0
# Duplicate county-days  96,317             0
# Tmax below Tmin        Not checked        0
# Processing status      Scaled and prelim  Scaled only
#
# A total of 114,959 records were removed:
# - 18,642 records with missing dates.
# - 96,317 overlapping preliminary records.
#
# Temperature ranges after cleaning:
# Variable               Minimum            Maximum
# Tmax                   -32.54 C           48.27 C
# Tmin                   -42.53 C           32.76 C
#
# These ranges look reasonable for a full year of county-level
# temperature data. No remaining -999.99 sentinel values or
# instances of Tmax below Tmin.

# Check the number of counties and overall date coverage. 
daily_2024_clean %>%
  summarise(n_counties = n_distinct(fips),
            n_dates = n_distinct(date), 
            first_date = min(date), 
            last_date = max(date), 
            missing_fips = sum(is.na(fips)))

# Check whether each county has a full year of daily observations. 
daily_2024_clean %>%
  count(fips, name = "n_days") %>% 
  count(n_days, name = "n_counties")

# All 3,107 counties have complete daily coverage in 2024,
# including February 29. There are no missing FIPS codes,
# missing dates, or duplicate county-days.
#
# This gives us a balanced county-day panel, which is important
# when identifying consecutive days of extreme temperatures.

# Check for duplicates within each processing status.
daily_2024 %>%
  filter(!is.na(date)) %>%
  count(fips, date, STATUS) %>%
  filter(n > 1)

# No duplicate county-days within the same status. 
# We can keep scaled over prelim without having to choose between multiple records of the same status.

# ------------------------------------------------------------
# Create reusable functions for 1991-2024
# ------------------------------------------------------------

# Retrieve one year of data, standardize data types, and recode sentinel values as NA.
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

# Remove missing-date records and keep scaled over prelim when both exist for the same county-day.
clean_daily <- function(year, pre_clean = read_daily(year)) {
  pre_clean %>%
    filter(!is.na(date)) %>%
    arrange(fips, date, desc(STATUS == "scaled")) %>%
    distinct(fips, date, .keep_all = TRUE)}

# Make sure the reorganized functions give us the same 2024 results.
identical(daily_2024_clean, clean_daily(2024, daily_2024))
# TRUE confirms that the cleaning results are unchanged.

# Retrieve data for the first year of our reference period. 
daily_1991 <- read_daily(1991)

# Test the cleaning function on 1991 data.
daily_1991_clean <- clean_daily(1991, daily_1991)

# Check the dimensions and structure of the cleaned data.
dim(daily_1991_clean)
glimpse(daily_1991_clean)

# Check geographic and temporal coverage. 
daily_1991_clean %>% 
  summarise(n_counties = n_distinct(fips), 
            n_dates = n_distinct(date), 
            first_date = min(date), 
            last_date = max(date), 
            missing_fips = sum(is.na(fips)))

# Check how many days are available for each county. 
daily_1991_clean %>%
  count(fips, name = "n_days") %>%
  count(n_days, name = "n_counties")

# Check which statuses remain after cleaning. 
daily_1991_clean %>% 
  count(STATUS)

# The cleaning function also works for 1991, giving us
# 1,134,055 county-days across 3,107 counties.
# Each county has all 365 days of data, with no missing FIPS codes.
# All retained records have scaled status.

# Check whether 1991 and 2024 contain the same county FIPS codes.
setequal(daily_1991_clean$fips, daily_2024_clean$fips)

# Both years contain the same 3,107 FIPS codes, so geographic
# coverage is consistent between 1991 and 2024.

# Check temperature ranges, missing values, and internal consistency.
daily_1991_clean %>%
  summarise(missing_tmax = sum(is.na(tmax)),
            missing_tmin = sum(is.na(tmin)),
            min_tmax = min(tmax, na.rm = TRUE),
            max_tmax = max(tmax, na.rm = TRUE),
            min_tmin = min(tmin, na.rm = TRUE),
            max_tmin = max(tmin, na.rm = TRUE),
            tmax_below_tmin = sum(tmax < tmin, na.rm = TRUE))

# No missing temperatures or instances of Tmax below Tmin in 1991. 
# Temperature ranges look reasonable, with no remaining -999.99 sentinel values.

# Check missing values before removing any records.
daily_1991 %>%
  summarise(
    total = n(),
    missing_dates = sum(is.na(date)),
    missing_tmax = sum(is.na(tmax)),
    missing_tmin = sum(is.na(tmin)))

# Check processing statuses before cleaning.
daily_1991 %>%
  count(STATUS)

# Check for duplicates within each processing status.
daily_1991 %>%
  filter(!is.na(date)) %>%
  count(fips, date, STATUS) %>%
  filter(n > 1)

# Compare the number of records before and after cleaning.
nrow(daily_1991)
nrow(daily_1991_clean)

# Unlike 2024, the 1991 data contain only scaled records.
# There are no duplicate county-days with valid dates.
# Removing 21,749 records with missing dates leaves us with
# 1,134,055 county-days with complete temperature data.


# Create a function to run the same data quality checks for every year. 
# Store the results in one summary row per year.
validate_daily <- function(pre_clean, post_clean, year) { 
  # Create all calendar dates for the year, including leap day when needed.
  expected_dates <- seq(as.Date(paste0(year, "-01-01")), 
                        as.Date(paste0(year, "-12-31")), 
                        by = "day")
  # Count how many days of data each county has.
  county_days <- post_clean %>%
    count(fips, name = "n_days")
  
  tibble(year = year, 
         # Record counts and missing values before and after cleaning
         n_rows_before = nrow(pre_clean), 
         missing_dates = sum(is.na(pre_clean$date)), 
         missing_tmax_before = sum(is.na(pre_clean$tmax)), 
         missing_tmin_before = sum(is.na(pre_clean$tmin)), 
         n_rows_removed = nrow(pre_clean) - nrow(post_clean), 
         n_rows_after = nrow(post_clean),
         # Geographic and temporal coverage
         n_counties = n_distinct(post_clean$fips),  
         n_dates = n_distinct(post_clean$date),
         first_date = min(post_clean$date),
         last_date = max(post_clean$date),
         missing_fips = sum(is.na(post_clean$fips)),
         # Remaining missing temperatures and duplicate county-days
         missing_tmax_after = sum(is.na(post_clean$tmax)), 
         missing_tmin_after = sum(is.na(post_clean$tmin)),
         duplicates = sum(duplicated(post_clean[c("fips", "date")])),
         # Temperature ranges and internal consistency
         min_tmax = min(post_clean$tmax, na.rm = TRUE), 
         max_tmax = max(post_clean$tmax, na.rm = TRUE),
         min_tmin = min(post_clean$tmin, na.rm = TRUE),
         max_tmin = max(post_clean$tmin, na.rm = TRUE),
         tmax_below_tmin = sum(post_clean$tmax < post_clean$tmin, na.rm = TRUE),
         # Processing statuses after cleaning
         n_scaled = sum(post_clean$STATUS == "scaled", na.rm = TRUE), 
         n_prelim = sum(post_clean$STATUS == "prelim", na.rm = TRUE), 
  # Check for missing days and differences in county coverage.
  expected_n_dates = length(expected_dates),
  complete_calendar = setequal(post_clean$date, expected_dates),
  counties_incomplete = sum(county_days$n_days != length(expected_dates)),
  same_fips_as_2024 = setequal(post_clean$fips, daily_2024_clean$fips),
  # Check for duplicates within each processing status.
  within_status_duplicates = sum(duplicated(
    pre_clean %>%
      filter(!is.na(date)) %>%
      select(fips, date, STATUS))),
  # Check for missing statuses or anything other than scaled or prelim.
  other_status_before = sum(
    !pre_clean$STATUS %in% c("scaled", "prelim")))
  }

# Test the validation function on 1991 and 2024.
validation_1991 <- validate_daily(daily_1991, daily_1991_clean, 1991)
validation_2024 <- validate_daily(daily_2024, daily_2024_clean, 2024)

# Combine the validation results into one table.
annual_validation <- bind_rows(validation_1991, validation_2024)

View(annual_validation)

# Review the remaining geographic, temporal, and processing status checks.
annual_validation %>%
  select(year, expected_n_dates, complete_calendar, counties_incomplete, 
         same_fips_as_2024, within_status_duplicates, other_status_before)

# The validation function reproduces our individual checks
# for 1991 and 2024, with all results in one summary table.
#
# Both years passed all specified validation checks and contain
# the same 3,107 counties with complete daily temperature data.
# No within-status duplicates or unexpected processing statuses
# were found.
#
# We can now apply the same cleaning and validation process
# to the remaining years.

# ------------------------------------------------------------
# Clean and validate daily NOAA data for 1991-2024
# ------------------------------------------------------------

# Create a folder for the cleaned daily data.
dir.create("data/noaa_daily_clean", recursive = TRUE, showWarnings = FALSE)

# Set the year range and create an empty list to store validation results.
years <- 1991:2024
validation_results <- list()

# Process one year at a time to avoid loading the entire
# historical temperature dataset into memory.
# Retrieve, clean, validate, and save one year at a time.
for (year in years) {
  message("Processing ", year)
  # Reuse the data we already retrieved for 1991 and 2024.
  if (year == 1991) {
    pre_clean <- daily_1991
  } else if (year == 2024) {
    pre_clean <- daily_2024
  } else {
    pre_clean <- read_daily(year)}

post_clean <- clean_daily(year, pre_clean)
  
# Compare the data before and after cleaning.
check <- validate_daily(pre_clean, post_clean, year)
  
# Flag any year that does not meet our data quality criteria.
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
  
# Store the validation results for each year.
validation_results[[as.character(year)]] <- check
  
# Save each year as a Parquet file if the checks pass.
if (isTRUE(check$checks_passed)) {
  # Use Parquet to store the cleaned data efficiently and
  # make it easier to work with later using Arrow.
  arrow::write_parquet(
    post_clean,
    paste0("data/noaa_daily_clean/daily_", year, ".parquet"))
  message(year, " complete")
} else {
  message(year, " needs further review")}}

# Combine the validation results for all 34 years.
annual_validation <- bind_rows(validation_results)

View(annual_validation)

# Check whether any years need further review.
annual_validation %>%
  filter(!checks_passed)

# Count how many years passed our checks.
annual_validation %>%
  count(checks_passed)

# All 34 years passed our automated data quality checks.
# The same 3,107 counties have complete daily coverage from
# 1991-2024, giving us a balanced county-day panel.

# Summarize the number of records before and after cleaning.
annual_validation %>%
  summarise( n_years = n_distinct(year),
    total_before = sum(n_rows_before),
    total_removed = sum(n_rows_removed),
    total_after = sum(n_rows_after),
    missing_dates_removed = sum(missing_dates),
    overlapping_records_removed = sum(n_rows_removed - missing_dates),
    total_scaled = sum(n_scaled),
    total_prelim = sum(n_prelim))

# Review temperature ranges across the full 34-year period.
annual_validation %>%
  summarise(min_tmax = min(min_tmax),
    max_tmax = max(max_tmax),
    min_tmin = min(min_tmin),
    max_tmin = max(max_tmin))

# Across 1991-2024, we started with 39,393,653 records.
# Removed 711,503 records with missing dates and 96,317
# overlapping processing records.

# This leaves 38,585,833 county-days across the same
# 3,107 counties, all with scaled status.

# All counties have complete daily temperature data over
# the 34-year period, giving us a balanced county-day panel.

# Temperature ranges look reasonable, with no missing values,
# remaining sentinel values, or instances of Tmax below Tmin.

# Check that we have a Parquet file for every year.
saved_files <- list.files("data/noaa_daily_clean",pattern = "\\.parquet$")
length(saved_files)
setdiff(paste0("daily_", years, ".parquet"), saved_files)

# Save the annual validation results for future reference.
write_csv(annual_validation, "data/noaa_annual_validation.csv")