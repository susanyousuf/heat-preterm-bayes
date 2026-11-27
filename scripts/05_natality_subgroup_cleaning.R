# CDC WONDER natality data by race/ethnicity and payer
# county-month level, 2016-2024

library(tidyverse)


# identify the new subgroup files
subgroup_files <- list.files("data/raw",
  pattern = "^wonder_(total|preterm)_(nh_black|nh_white|hispanic|medicaid|private)_",
  full.names = TRUE)

# check that we have all 30 files
length(subgroup_files)
basename(subgroup_files)

# check that WONDER retained zero and suppressed counts
# earlier race exports dropped these due to the size of the query

export_check <- map_dfr(subgroup_files, function(file) {
  lines <- readLines(file, warn = FALSE)
  tibble(file = basename(file),
    show_zeros = any(str_detect(lines, "Show Zero Values: True")),
    show_suppressed = any(str_detect(lines, "Show Suppressed: True")),
    row_limit = any(str_detect(lines, "full results are too long")))})

print(export_check, n = Inf)

# check for any files with restricted results
export_check %>%
  filter(!show_zeros | !show_suppressed | row_limit)

# look at one total and preterm file before combining
total_check <- read_tsv("data/raw/wonder_total_nh_black_2016_2018.tsv",
  col_types = cols(.default = col_character()))
preterm_check <- read_tsv("data/raw/wonder_preterm_nh_black_2016_2018.tsv",
  col_types = cols(.default = col_character()))

glimpse(total_check)
head(total_check)
glimpse(preterm_check)
head(preterm_check)

# all 30 exports retain zero and suppressed counts
# no restrictions due to query size

# read the data without the WONDER notes at the end of each file
read_subgroup <- function(file) {
  lines <- readLines(file, warn = FALSE)
  
  # the first separator marks the end of the data
  end <- which(lines == '"---"')[1]
  if (is.na(end)) {
    stop("Missing separator in ", basename(file))}
  
  df <- read_tsv(I(paste(lines[1:(end - 1)], collapse = "\n")),
    col_types = cols(.default = col_character()),
    show_col_types = FALSE)
  if (nrow(problems(df)) > 0) {
    stop("Parsing issues in ", basename(file))}
  
  # get the subgroup and birth type from the filename
  df %>%
    transmute(fips = `County of Residence Code`,
      county = `County of Residence`,
      year = as.integer(Year),
      month = as.integer(`Month Code`),
      group = str_extract(basename(file),
        "nh_black|nh_white|hispanic|medicaid|private"),
      type = str_extract(basename(file), "total|preterm"),
      births_raw = Births)}

# combine subgroup data across all years
subgroup_births <- map_dfr(subgroup_files, read_subgroup)

glimpse(subgroup_births)
head(subgroup_births)

# 677,160 rows and 7 col

# check coverage by group and birth type
subgroup_births %>%
  group_by(group, type) %>%
  summarise(rows = n(),
    counties = n_distinct(fips),
    years = n_distinct(year),
    .groups = "drop")

# check suppression and zeros by subgroup
subgroup_births %>%
  group_by(group, type) %>%
  summarise(n = n(),
    suppressed = sum(births_raw == "Suppressed", na.rm = TRUE),
    zeros = sum(births_raw == "0", na.rm = TRUE),
    missing = sum(is.na(births_raw)),
    pct_suppressed = round(100 * suppressed / n, 2),
    .groups = "drop")

# each group should have one count per county-month and birth type
subgroup_births %>%
  count(fips, year, month, group, type) %>%
  filter(n > 1)

# 677,160 rows 627 geo locations 5 subgroups
# no duplicate keys and all groups span 9 year period
# no missing raw birth counts
# suppression highest for Hispanic and NH Black preterm

# verify population and gestational age filters
filter_check <- map_dfr(subgroup_files, function(file) {
  lines <- readLines(file, warn = FALSE)
  tibble(file = basename(file),
    filters = paste(lines[str_detect(lines,
                                     "Mother's Single Race 6:|Hispanic Origin:|Source of Payment for Delivery:|OE Gestational Age Recode 11:|Year:|Group By:")],
                    collapse = "; "))})

print(filter_check, n = Inf, width = Inf)

# check identified and unidentified counties
subgroup_births %>%
  distinct(fips, county) %>%
  count(unidentified = str_detect(county, "Unidentified"))


# check for unexpected birth count values
subgroup_births %>%
  filter(is.na(births_raw) | !str_detect(births_raw, "^[0-9]+$|^Suppressed$")) %>%
  count(births_raw)


# check that each county has all 108 months per group and type
subgroup_births %>%
  count(fips, group, type) %>%
  filter(n != 108)

# see how much suppression remains after excluding unidentified counties
subgroup_births %>%
  filter(!str_detect(county, "Unidentified")) %>%
  group_by(group, type) %>%
  summarise(n = n(),
    suppressed = sum(births_raw == "Suppressed"),
    zeros = sum(births_raw == "0"),
    pct_suppressed = round(100 * suppressed / n, 2),
    .groups = "drop") %>%
  print(width = Inf)

# remove unidentified counties and put total and preterm counts in the same row
subgroup_wide <- subgroup_births %>%
  filter(!str_detect(county, "Unidentified")) %>%
  pivot_wider(names_from = type,
    values_from = births_raw) %>%
  mutate(total_suppr = total == "Suppressed",
    preterm_suppr = preterm == "Suppressed",
    total = as.integer(na_if(total, "Suppressed")),
    preterm = as.integer(na_if(preterm, "Suppressed")))

glimpse(subgroup_wide)
head(subgroup_wide)

# check for unmatched counts
subgroup_wide %>%
  filter(is.na(total_suppr) | is.na(preterm_suppr))

# check that preterm counts do not exceed total births
subgroup_wide %>%
  filter(preterm > total)

# keep track of excluded rows for the heat exposure comparison
subgroup_wide <- subgroup_wide %>%
  mutate(included = !total_suppr &
      !preterm_suppr &
      !is.na(total) &
      !is.na(preterm) &
      total > 0 &
      preterm <= total)

# check retention by group
retention <- subgroup_wide %>%
  group_by(group) %>%
  summarise(n = n(),
    retained = sum(included),
    excluded = sum(!included),
    pct_retained = round(100 * retained / n, 2),
    .groups = "drop")

print(retention, width = Inf)

# exclude suppressed counts and zero denominators
# keep actual zero preterm counts
subgroup_clean <- subgroup_wide %>%
  filter(included) %>%
  mutate(rate = preterm / total)

# check remaining coverage
subgroup_clean %>%
  group_by(group) %>%
  summarise(rows = n(),
    counties = n_distinct(fips),
    years = n_distinct(year),
    births = sum(total),
    preterm_births = sum(preterm),
    preterm_rate = sum(preterm) / sum(total),
    .groups = "drop")

# load monthly heat exposure data
noaa_monthly <- read_csv("data/processed/noaa_county_month.csv", col_types = cols(fips = col_character()))

glimpse(noaa_monthly)
dim(noaa_monthly)

# check for duplicate county-months
noaa_monthly %>%
  count(fips, year, month) %>%
  filter(n > 1)

# check which natality counties don't match NOAA
unmatched_subgroups <- subgroup_wide %>%
  anti_join(noaa_monthly, by = c("fips", "year", "month"))

unmatched_subgroups %>%
  distinct(fips, county)

# track observations lost due to missing NOAA coverage
unmatched_summary <- unmatched_subgroups %>%
  group_by(group) %>%
  summarise(total_unmatched = n(),
    already_excluded = sum(!included),
    eligible_lost = sum(included),
    .groups = "drop")

print(unmatched_summary)

# five counties do not have matching NOAA data
# Anchorage, DC, Hawaii, Honolulu and Maui
# exclude these counties, consistent with the overall births merge

# track data loss from natality cleaning and the NOAA merge
subgroup_retention <- retention %>%
  left_join(unmatched_summary, by = "group") %>%
  mutate(final_retained = retained - eligible_lost,
    final_pct_retained = round(100 * final_retained / n, 2))

print(subgroup_retention, width = Inf)

write_csv(subgroup_retention,
          "data/validation/natality_subgroup_retention.csv")

# reshape retention data for plotting
retention_plot <- subgroup_retention %>%
  select(group, n, final_retained, excluded, eligible_lost) %>%
  pivot_longer(cols = c(final_retained, excluded, eligible_lost),
    names_to = "status",
    values_to = "count") %>%
  mutate(pct = count / n,
    group = recode(group,
                   nh_black = "Non-Hispanic Black",
                   nh_white = "Non-Hispanic White",
                   hispanic = "Hispanic",
                   medicaid = "Medicaid",
                   private = "Private insurance"),
    status = factor(status,
                    levels = c("final_retained", "excluded", "eligible_lost"),
                    labels = c("Retained", "Excluded during cleaning",
                               "No NOAA match (eligible)")))

# plot retention by subgroup
p_retention <- ggplot(retention_plot,
                      aes(x = pct, y = group, fill = status)) +
  geom_col(position = position_stack(reverse = TRUE)) +
  scale_x_continuous(labels = scales::label_percent()) +
  scale_fill_manual(values = c("#397D80", "#C4C9CF", "#D29A48")) +
  labs(title = "County-month data retention by subgroup",
    subtitle = "2016-2024",
    x = "Percentage of county-month observations",
    y = NULL,
    fill = NULL) +
  theme_minimal() +
  theme(legend.position = "bottom")

p_retention

# save figure
dir.create("figures", showWarnings = FALSE)

ggsave("figures/subgroup_retention.png",
       plot = p_retention,
       width = 9, height = 5, dpi = 300)

ggsave("figures/subgroup_retention.pdf",
       plot = p_retention,
       width = 9, height = 5)

# merge subgroup births with monthly heat exposure
subgroup_heat <- subgroup_wide %>%
  inner_join(noaa_monthly,
             by = c("fips", "year", "month"),
             relationship = "many-to-one")

dim(subgroup_heat)
glimpse(subgroup_heat)

# check for duplicates
subgroup_heat %>%
  count(fips, year, month, group) %>%
  filter(n > 1)

# compare heat exposure between retained and excluded rows
heat_comparison <- subgroup_heat %>%
  group_by(group, included) %>%
  summarise(n = n(),
    counties = n_distinct(fips),
    mean_hot_p90 = mean(hot_days_p90),
    mean_hot_p95 = mean(hot_days_p95),
    mean_heatwave_p90 = mean(heatwave_days_p90),
    mean_heatwave_p95 = mean(heatwave_days_p95),
    .groups = "drop")

print(heat_comparison, width = Inf)
# are the county months we're excluding hotter or cooler than the ones we're keeping?

# check if retention varies by month
subgroup_heat %>%
  group_by(group, month) %>%
  summarise(n = n(),
    retained = sum(included),
    pct_retained = round(100 * mean(included), 2),
    .groups = "drop") %>%
  print(n = 60)

# the rows we kept have slightly more hot days on average,
# especially for Hispanic births, but the differences are small.
# retention doesn't change much throughout the year, though
# February is consistently the lowest across all groups.
# this doesn't mean we can rule out selection bias

# save the heat comparison so we can refer back to it
# when discussing potential selection bias
write_csv(heat_comparison,
          "data/validation/subgroup_heat_comparison.csv")

# also keep track of how much data we retained by month
monthly_retention <- subgroup_heat %>%
  group_by(group, month) %>%
  summarise(n = n(),
    retained = sum(included),
    pct_retained = round(100 * mean(included), 2),
    .groups = "drop")

write_csv(monthly_retention,
          "data/validation/subgroup_monthly_retention.csv")

# now that we've compared the retained and excluded rows,
# we can drop the rows we can't use for modeling
subgroup_heat_clean <- subgroup_heat %>%
  filter(included) %>%
  mutate(nonpreterm = total - preterm,
    rate = preterm / total)

# keep race and payer separate since these groups overlap
# and we'll be looking at them in separate models
births_heat_race <- subgroup_heat_clean %>%
  filter(group %in% c("nh_black", "nh_white", "hispanic"))

births_heat_payer <- subgroup_heat_clean %>%
  filter(group %in% c("medicaid", "private"))

# see how much data we're left with
dim(births_heat_race)
dim(births_heat_payer)

subgroup_heat_clean %>% count(group)

# save both datasets so we don't have to redo the cleaning
# every time we want to run a model
write_csv(births_heat_race,
          "data/processed/births_heat_race_county_month.csv")
write_csv(births_heat_payer,
          "data/processed/births_heat_payer_county_month.csv")

# make sure both files were saved
list.files("data/processed", pattern = "births_heat")