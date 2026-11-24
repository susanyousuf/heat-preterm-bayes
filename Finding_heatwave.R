# Install from CRAN (coming soon...)
install.packages("arrow")
library(tidyverse)
epi <- open_dataset("data/EpiNOAA/parquet")

epi$schema     # column names and types
epi
bucket <- s3_bucket("noaa-nclimgrid-daily-pds", anonymous = TRUE, region = "us-east-1")

bucket$ls("EpiNOAA/v1-0-0/parquet")   # see the folder structure

epi <- open_dataset(bucket$path("EpiNOAA/v1-0-0/parquet/cty"))
epi$schema
epi %>% head(5) %>% collect()

daily <- epi %>%
  filter(YEAR >= 1990, YEAR <= 2024) %>%   # rename to match the schema
  select(fips, date, tmax, tmin) %>%       # rename to match the schema
  collect()
head(daily)


daily <-open_dataset("data/noaa_daily_clean")

thresholds <-  daily%>%
  filter(YEAR <= 2020) %>%
  select(fips, tmax, date)%>%
  collect()%>%
  group_by(fips)%>%
  summarise(p90 = quantile(tmax, 0.90),
            p95 = quantile(tmax, 0.95))

#So for selecting consecutive days of hot days (more than 2 days of heat), it may happen that the streak starts in end of June and
#goes till July first week. If I do a monthly consecutive count, it may cut of in the middle
#so for now i am choosing the months April to August and treating it as continuous 
#then i check for consecutive hot days
#________
#For the analysis below I only use the months from april to august compared against the tresholds calculated above
#_____
hot_days_2016_2024 <- daily%>%
  filter(YEAR > 2015)%>%
  select(fips, date, tmax)%>%
  collect()%>%
  filter(month(date) %in% 4:8) %>%
  left_join(thresholds, by = "fips")%>% #calculated
  arrange(fips,date)%>%
  group_by(fips, year = year(date))%>%
  mutate(hot90 = tmax>=p90,#whether the county's tmax is >= the 90th percentile for that county over the whole year-TRUE/FALSE
         hot95 = tmax>=p95,#whether the county's tmax is >= the 95th percentile for that county over the whole year-TRUE/FALSE
         run90 = consecutive_id(hot90),#Generate a unique identifier for consecutive runs of hot or not-hot days
         # the ID increases by one each time hot90 switches between TRUE and FALSE
         run95 = consecutive_id(hot95)) %>%
  group_by(fips, year, run90) %>%
  mutate(hw90 = hot90 & n() >= 2) %>% #
  group_by(fips, year, run95) %>%
  mutate(hw95 = hot95 & n() >= 2) %>%
  ungroup()
# 1. Collapse to county-month
hw_monthly <- hot_days_2016_2024 %>%
  group_by(fips, year, month = month(date)) %>%
  summarise(hw_days90 = sum(hw90),
            hw_days95 = sum(hw95),
            n_days    = n(),
            .groups = "drop")
# consecutive_id() labels each streak of hot/not-hot days for the whole-season(april-august); n() counts days per streak.
# A hot day in a streak of 2+ days gets hw90 = TRUE (heatwave day).
# sum(hw90) counts each TRUE as 1 and it counts for a county for a given month
nrow(hw_monthly)   
# 2. Overall: how many county-months had any heatwave days
hw_monthly %>%
  summarise(pct_exposed90 = mean(hw_days90 > 0) * 100,
            pct_exposed95 = mean(hw_days95 > 0) * 100,
            mean_days90   = mean(hw_days90),
            mean_days95   = mean(hw_days95),
            max_days90    = max(hw_days90),
            max_days95    = max(hw_days95))
hw_monthly %>% 
  count(hw_days95) %>% 
  print(n = Inf)
hw_monthly %>% 
  count(hw_days90) %>% 
  print(n = Inf)   
#In both the results we can see that 0 number of heatwaves are the most common; with 95th percentile having 0 in 71937 counties and 
#with 90th percentile above 95th percentile in 50247 counties

         
         