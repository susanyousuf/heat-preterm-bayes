library(tidyverse)
library(R2jags)
library(rjags)
library(coda)

# load race and payer data
births_race <- read_csv("data/processed/births_heat_race_county_month.csv",
  col_types = cols(fips = col_character()))

births_payer <- read_csv("data/processed/births_heat_payer_county_month.csv",
  col_types = cols(fips = col_character()))

glimpse(births_race)
glimpse(births_payer)

# we already took care of suppression during cleaning,
# but double checking before running JAGS
stopifnot(!anyNA(births_race$preterm),
  !anyNA(births_race$total),
  all(births_race$included),
  all(births_race$total > 0),
  all(births_race$preterm <= births_race$total))

# start with p90 heatwave days and keep all months for now.
# drop the few county-months where we don't know the exact
# number of heatwave days
race_model_data <- births_race %>%
  filter(unknown_heatwave_days_p90 == 0) %>%
  mutate(group = factor(group,
                   levels = c("nh_white", "nh_black", "hispanic")),
    group_id = as.integer(group),
    county_id = as.integer(factor(fips)),
    month_id = month,
    year_id = year - 2015)

# center heat exposure like Rushika did in her model
# to help with mixing. dividing by 5 lets us look at
# change in odds for every 5 additional heatwave days
# instead of just one day
race_model_data <- race_model_data %>%
  mutate(heat = (heatwave_days_p90 -
                   mean(heatwave_days_p90)) / 5)

# look at what we've got
race_model_data %>%
  group_by(group, group_id) %>%
  summarise(n = n(),
    counties = n_distinct(fips),
    births = sum(total),
    preterm_rate = sum(preterm) / sum(total),
    mean_heatwave_days = mean(heatwave_days_p90),
    .groups = "drop") %>%
  print(width = Inf)

# pretty much the same setup as Rushika's model,
# except need an index for each race group
race_jags_data <- list(preterm = race_model_data$preterm,
  births = race_model_data$total,
  heat = race_model_data$heat,
  county_id = race_model_data$county_id,
  group_id = race_model_data$group_id,
  month_id = race_model_data$month_id,
  year_id = race_model_data$year_id,
  N = nrow(race_model_data),
  J = n_distinct(race_model_data$county_id),
  G = n_distinct(race_model_data$group_id))

str(race_jags_data)

# preterm rates are higher among NH Black births,
# even though average heatwave exposure is pretty similar
# across the groups
# we'll see whether the association with heat also differs
# by group after fitting the model

# make sure we aren't passing NAs to JAGS
stopifnot(!anyNA(unlist(race_jags_data)))

# build off the logit model but allow both baseline
# preterm odds and the association with heat to differ by race
model_subgroup <- function() {
  for (i in 1:N) {
    preterm[i] ~ dbin(p[i], births[i])
    logit(p[i]) <- alpha[county_id[i]] +
      theta[group_id[i]] +
      beta[group_id[i]] * heat[i] +
      gamma[month_id[i]] +
      delta[year_id[i]]}
  # counties don't all have the same baseline preterm rate,
  # so let the intercept vary across counties
  for (j in 1:J) {
    alpha[j] ~ dnorm(mu, tau)}
  # baseline odds can also differ by race.
  # use NH White as the reference group for now
  theta[1] <- 0
  for (g in 2:G) {
    theta[g] ~ dnorm(0, 1)}
  # this is the main thing we're interested in.
  # instead of one beta for everyone, estimate a separate
  # beta for each group so we can compare them
  for (g in 1:G) {
    beta[g] ~ dnorm(0, 16)
    OR[g] <- exp(beta[g])}
  # account for seasonal differences in preterm births
  # using January as the reference month
  gamma[1] <- 0
  for (m in 2:12) {
    gamma[m] ~ dnorm(0, 1)}
  # also account for changes over time,
  # using 2016 as reference year
  delta[1] <- 0
  for (t in 2:9) {
    delta[t] ~ dnorm(0, 1)}
  # keep same priors on the county intercept parameters
  # as the overall model
  mu ~ dnorm(0, 0.01)
  sigma ~ dunif(0, 1)
  tau <- pow(sigma, -2)}

# using a weaker prior on beta for now since we dont have
# a good estimate from the literature that directly translates
# to 5 additional heatwave days at the county-month level.
# center it at zero so we're not assuming the direction
# of the association before looking at the data.
# JAGS uses precision, so 16 gives us an SD of 0.25.

set.seed(2026)

# parameters we want to keep from the posterior samples
race_para <- c("beta", "OR", "theta", "gamma", "delta", "mu", "sigma")

# start with fewer iterations to see how things look.
# we can run it longer if the chains arent mixing well
# or we dont have enough effective samples
race_fit <- jags(data = race_jags_data,
  inits = NULL,
  parameters.to.save = race_para,
  model.file = model_subgroup,
  n.chains = 3,
  n.iter = 4000,
  n.burnin = 2000,
  n.thin = 1,
  DIC = FALSE)

print(race_fit, digits = 5)

# save model so we can come back to the posterior samples
# without having to run JAGS again
dir.create("results/models", recursive = TRUE, showWarnings = FALSE)
saveRDS(race_fit, "results/models/race_fit_p90.rds")

# the first run had pretty low ESS for NH Black and Hispanic
# births, so let the chains run longer and see if that helps

race_fit <- update(race_fit, n.iter = 10000, n.thin = 1)
print(race_fit, digits = 5)

# running the chains longer helped quite a bit.
# Rhat is now close to 1 and ESS looks much better.
# the actual estimates barely changed though

# save the updated fit so we don't have to run this again tomorrow
dir.create("results/models", recursive = TRUE, showWarnings = FALSE)
saveRDS(race_fit, "results/models/race_fit_p90.rds")

# pull out the samples for the 3 heat coefficients
# since those are what we're most interested in
race_mcmc <- as.mcmc(race_fit)
race_beta <- race_mcmc[, c("beta[1]", "beta[2]", "beta[3]")]

dir.create("figures", showWarnings = FALSE)

# save the trace plots directly to a pdf because
# RStudio was having issues displaying them
pdf("figures/race_p90_traceplots.pdf", width = 10, height = 6)

for (i in 1:3) {
  coda::traceplot(race_beta[, i, drop = FALSE])}
dev.off()

# do the same for the autocorrelation plots
pdf("figures/race_p90_autocorrelation.pdf", width = 10, height = 6)
for (i in 1:3) {
  coda::autocorr.plot(race_beta[, i, drop = FALSE],
                      auto.layout = FALSE)}
dev.off()

# double check ESS and convergence
coda::effectiveSize(race_beta)
coda::gelman.diag(race_beta)

# pull out the posterior samples for each group's beta
beta_draws <- race_fit$BUGSoutput$sims.list$beta
dim(beta_draws)

# convert the betas to odds ratios so we can actually
# interpret the results. also look at how often beta is
# positive across the posterior samples
race_results <- tibble(group = c("NH White", "NH Black", "Hispanic"),
  mean_beta = colMeans(beta_draws),
  mean_OR = colMeans(exp(beta_draws)),
  lower = apply(exp(beta_draws), 2, quantile, 0.025),
  upper = apply(exp(beta_draws), 2, quantile, 0.975),
  prob_positive = colMeans(beta_draws > 0))

print(race_results, width = Inf)

# all 3 ORs are pretty close to 1, but we still want to
# see if the association with heat differs across groups.
# subtract the betas within each posterior draw to get
# a distribution of the differences
race_diffs <- tibble(black_vs_white = beta_draws[, 2] - beta_draws[, 1],
  hispanic_vs_white = beta_draws[, 3] - beta_draws[, 1],
  black_vs_hispanic = beta_draws[, 2] - beta_draws[, 3])

race_comparison <- race_diffs %>%
  pivot_longer(everything(),
               names_to = "comparison",
               values_to = "difference") %>%
  group_by(comparison) %>%
  summarise(mean_diff = mean(difference),
    lower = quantile(difference, 0.025),
    upper = quantile(difference, 0.975),
    prob_positive = mean(difference > 0),
    .groups = "drop")

print(race_comparison, width = Inf)

# save these for the paper so we don't have to dig
# through all the model output again later
write_csv(race_results, "results/race_results_p90.csv")
write_csv(race_comparison, "results/race_comparison_p90.csv")

# not seeing much of an association between heatwave days
# and preterm birth across any of the 3 groups so far.
# all 3 ORs are very close to 1 and the credible intervals
# include 1, even after running the chains longer.
#
# interesting given how different the overall preterm rates
# were across groups earlier.
#
# still need to see how well the model fits the data and
# whether our results change when we use p95 instead of p90.

# check how well the model actually fits the data.
# the intervals are pretty narrow so we want to make sure
# the model isn't underestimating how much variation there is

# get some additional posterior samples including the
# county intercepts so we can calculate predicted probabilities
ppc_samples <- rjags::coda.samples(
  race_fit$model,
  variable.names = c("alpha", "beta", "theta", "gamma", "delta"),
  n.iter = 1000,
  thin = 10)

ppc_draws <- as.matrix(ppc_samples)
dim(ppc_draws)

# use the same data we passed into JAGS
d <- race_model_data

set.seed(2026)

# use each posterior draw to simulate preterm birth counts
# and compare them to what we actually observed.
# keep the total number of births the same
ppc <- map_dfr(seq_len(nrow(ppc_draws)), function(s) {
  
  eta <- ppc_draws[s, paste0("alpha[", d$county_id, "]")] +
    ppc_draws[s, paste0("theta[", d$group_id, "]")] +
    ppc_draws[s, paste0("beta[", d$group_id, "]")] * d$heat +
    ppc_draws[s, paste0("gamma[", d$month_id, "]")] +
    ppc_draws[s, paste0("delta[", d$year_id, "]")]
  
  p <- plogis(eta)
  
  expected <- d$total * p
  variance <- d$total * p * (1 - p)
  
  simulated <- rbinom(nrow(d), size = d$total, prob = p)
  
  # see how far the observed and simulated counts
  # are from what the model expects
  obs <- (d$preterm - expected)^2 / variance
  rep <- (simulated - expected)^2 / variance
  
  # check this for each group separately too
  # in case the model fits some groups better than others
  tibble(draw = s,
    group = c("Overall", "NH White", "NH Black", "Hispanic"),
    T_obs = c(sum(obs),
              sum(obs[d$group_id == 1]),
              sum(obs[d$group_id == 2]),
              sum(obs[d$group_id == 3])),
    T_rep = c(sum(rep),
              sum(rep[d$group_id == 1]),
              sum(rep[d$group_id == 2]),
              sum(rep[d$group_id == 3])))})

# compare the amount of variation in the actual data
# to what we're getting from the model
ppc_summary <- ppc %>%
  group_by(group) %>%
  summarise(
    mean_observed = mean(T_obs),
    mean_simulated = mean(T_rep),
    dispersion_ratio = median(T_obs / T_rep),
    bayesian_p = mean(T_rep >= T_obs),
    .groups = "drop")

print(ppc_summary, width = Inf)

# if the ratio is close to 1, the model is doing a decent
# job of reproducing this part of the data.
# if it's much higher than 1, we're seeing more variation
# in the actual data than the model accounts for

# plot the observed vs simulated discrepancies
p_ppc <- ggplot(ppc, aes(x = T_obs, y = T_rep)) +
  geom_point(alpha = 0.4, color = "navy") +
  geom_abline(intercept = 0, slope = 1,
              linetype = "dashed", color = "orange") +
  facet_wrap(~group, scales = "free") +
  labs(title = "Posterior predictive check by race",
    subtitle = "p90 heatwave days",
    x = "Observed discrepancy",
    y = "Simulated discrepancy") +
  theme_minimal()

ggsave("figures/race_p90_ppc.pdf", plot = p_ppc, width = 9, height = 7)
ggsave("figures/race_p90_ppc.png", plot = p_ppc, width = 9, height = 7, dpi = 300)

# see how much more or less variation we have in the 
# actual data compared to what the model gives us 
# dashed line at 1 means theyre about the same
p_dispersion <- ppc %>%
  mutate(ratio = T_obs / T_rep) %>%
  ggplot(aes(x = group, y = ratio)) +
  geom_boxplot(fill = "navy") +
  geom_hline(yintercept = 1, linetype = "dashed",
             color = "orange") +
  labs(title = "Observed vs simulated variation by race",
    subtitle = "p90 heatwave days",
    x = NULL,
    y = "Observed / simulated discrepancy") +
  theme_minimal()

ggsave("figures/race_p90_dispersion.pdf", plot = p_dispersion, width = 8, height = 5)
ggsave("figures/race_p90_dispersion.png", plot = p_dispersion, width = 8, height = 5, dpi = 300)

write_csv(ppc_summary, "results/race_p90_ppc.csv")
write_csv(ppc, "results/race_p90_ppc_draws.csv")
saveRDS(ppc_draws, "results/models/race_p90_ppc_draws.rds")

# make sure our files saved
list.files("figures", pattern = "race_p90")
list.files("results", pattern = "race")

# take one last look at the results
print(race_results, width = Inf)
print(race_comparison, width = Inf)
print(ppc_summary, width = Inf)

# chains look fine but we're seeing some overdispersion,
# especially for Hispanic and NH Black births.
# about 27% higher than expected overall.
# could explain why the intervals are so narrow.
# want to see how this compares to Komal's beta-binomial
# model before making any changes here.