# merge CDC WONDER natality data with NOAA heat exposure data
# unit of analysis: county-month
# study period: 2016-2024

library(tidyverse)

# load both cleaned datasets
# keep fips as character so we don't lose leading zeros
births <- read_csv("data/processed/births_county_month.csv", col_types = cols(fips = col_character()))

heat <- read_csv("data/processed/noaa_county_month.csv", col_types = cols(fips = col_character()))

# take a look at both datasets
dim(births)
glimpse(births)

dim(heat)
glimpse(heat)

# check how unidentified counties and suppressed counts are recorded
births %>% count(unidentified)
births %>% count(preterm_suppr)

# check how many births are from unidentified counties 
births %>% 
  group_by(unidentified) %>%
  summarise(n_rows = n(), 
            total_births = sum(births, na.rm = TRUE), 
            .groups = "drop") %>%
  mutate(prop_births = total_births / sum(total_births)) 

# unidentified counties account for about 20.4% of all births
# we have to exclude them since we don't know which temperature
# data to match them to

# remove unidentified counties since we can't match them 
# to county-level temperature data 
births_known <- births %>%
  filter(!unidentified, !is.na(fips))

dim(births_known)
n_distinct(births_known$fips)

births_known %>%
  count(fips, year, month) %>%
  filter(n >1)

heat %>%
  count(fips, year, month) %>%
  filter(n > 1)

stopifnot(!anyDuplicated(births_known[c("fips", "year", "month")]),
  !anyDuplicated(heat[c("fips", "year", "month")]))

# see which births records don't have matching temperature data
unmatched_births <- births_known %>%
  anti_join(heat, by = c("fips", "year", "month"))

dim(unmatched_births)

# see which counties are missing temperature data 
unmatched_births %>%
  distinct(fips, county)

# check how many births we would lose in the merge 
unmatched_births %>%
  summarise(n_counties = n_distinct(fips), 
            n_rows = n(), 
            total_births = sum(births, na.rm = TRUE))

# five counties didn't match: Anchorage, DC, Hawaii, Honolulu and Maui
# this accounts for 540 county-months and 252,399 births

# merge on fips, year and month
# only keep county-months with both births and temperature data 
births_heat <- births_known %>%
  inner_join(heat, by = c("fips", "year", "month")) 

# check the merged data
dim(births_heat)
glimpse(births_heat)
n_distinct(births_heat$fips)
range(births_heat$year)

colSums(is.na(births_heat))

# make sure we only lost the rows that didn't match 
stopifnot(nrow(births_heat) == nrow(births_known) - nrow(unmatched_births), 
          !anyDuplicated(births_heat[c("fips", "year", "month")]))

# final merged data: 573 counties and 61,884 county-months
# each county has 108 months of data from 2016-2024
# no duplicate county-months

# check how many preterm counts are still suppressed or missing 
births_heat %>%
  count(preterm_suppr, missing_preterm = is.na(preterm))

# 7,168 preterm counts are suppressed and stored as NA
# keep these rows for now and deal with suppression in the model

# check that preterm counts don't exceed total births 
births_heat %>%
  filter(preterm > births | preterm < 0) 

# check overall preterm birth rate using nonmissing counts 
births_heat %>%
  filter(!is.na(preterm)) %>%
  summarise(total_births = sum(births), 
            total_preterm = sum(preterm), 
            preterm_rate = total_preterm / total_births)

# overall preterm birth rate is about 10.2% among county-months
# with nonmissing preterm counts

# see what heat exposure looks like in the merged data 
births_heat %>%
  select(hot_days_p90, hot_days_p95, 
         heatwave_days_p90, heatwave_days_p95) %>%
  summary() 

births_heat %>% count(any_heatwave_p90) 
births_heat %>% count(any_heatwave_p95) 

# see how many matched county-months still have unknown heat-wave days 
births_heat %>%
  filter(unknown_heatwave_days_p90 > 0 | 
           unknown_heatwave_days_p95 > 0) %>% 
  group_by(year, month) %>% 
  summarise(unknown_p90 = sum(unknown_heatwave_days_p90), 
            unknown_p95 = sum(unknown_heatwave_days_p95), 
            .groups = "drop") 
# after the merge, 47 days for p90 and 34 for p95 still have
# unknown heat-wave status, all in December 2024

# keep all months and both heat wave definitions for now 
# we'll subset the data as needed when fitting the models

write_csv(births_heat, "data/processed/births_heat_county_month.csv")