# Reusable county-month temperature threshold function

# Purpose:
# Calculate county-specific monthly 90th and 95th
# percentile thresholds of daily maximum temperature.

# Default reference period : 1991-2020
# Alternative reference period: 1991-2012
# Quantile estimation: Type 7

# This function follows the threshold methodology used
# in 02_noaa_heat_exposure.R.

# It allows alternative historical reference periods
# without modifying the original processed datasets.



# Loading the libraries

library(tidyverse)
library(arrow)
library(lubridate)

# Function
calculate_thresholds <- function(
    daily_data,
    start_year = 1991,
    end_year = 2020,
    months = 1:12
) {
  
  stopifnot(
    start_year <= end_year,
    all(months %in% 1:12),
    !anyDuplicated(months)
  )
  
  thresholds <- map_dfr(months, function(m) {
    
    message(
      "Calculating thresholds for ",
      month.name[m],
      " | Reference: ",
      start_year, "-", end_year
    )
    
    daily_data |>
      dplyr::filter(
        YEAR >= !!start_year,
        YEAR <= !!end_year,
        month(date) == !!m
      ) |>
      dplyr::select(fips, tmax) |>
      collect() |>
      group_by(fips) |>
      summarise(
        tmax_p90 = quantile(
          tmax,
          probs = 0.90,
          type = 7
        ),
        tmax_p95 = quantile(
          tmax,
          probs = 0.95,
          type = 7
        ),
        .groups = "drop"
      ) |>
      mutate(month = m)
    
  })
  
  stopifnot(
    !anyNA(thresholds$tmax_p90),
    !anyNA(thresholds$tmax_p95),
    !anyDuplicated(thresholds[c("fips", "month")]),
    all(thresholds$tmax_p90 <= thresholds$tmax_p95)
  )
  
  return(thresholds)
}

# Note: Historical Reference Period Sensitivity
# A reusable function was created to calculate county-specific monthly
# 90th and 95th percentile thresholds using alternative historical reference periods.

# The original 1991-2020 reference period was compared with a shorter
# 1991-2012 reference period, which does not overlap with the study period of 2016-2024.

# Both approaches generated 37,284 county-month threshold records. The average differences
# between the two reference periods were approx. -0.040C and -0.039C for the 90th and 
# 95th percentile.

# Although the average differences were small, individual county-month thresholds exhibited 
# greater variation. Therefore, the impact of changing the reference period on 
# actual heat exposure counts requires further invrestigation. 

# To maintain methodological consistency across the group, the original 1991-2020 reference
# period and finalized merged dataset were retained for the primary statistical analysis. 

