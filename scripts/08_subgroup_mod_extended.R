library(tidyverse)
library(rjags)
library(coda)

dir.create("results/models", recursive = TRUE, showWarnings = FALSE)
dir.create("figures", showWarnings = FALSE)

# use the same cleaned files as before
births_race <- read_csv("data/processed/births_heat_race_county_month.csv",
                        col_types = cols(fips = col_character()), show_col_types = FALSE)
births_payer <- read_csv("data/processed/births_heat_payer_county_month.csv",
                         col_types = cols(fips = col_character()), show_col_types = FALSE)

group_levels <- list(race = c("nh_white", "nh_black", "hispanic"),
                     payer = c("private", "medicaid"))
group_labels <- c(nh_white = "NH White", nh_black = "NH Black",
                  hispanic = "Hispanic", private = "Private", medicaid = "Medicaid")

# use the same rows for p90 and p95
# comparing the thresholds
# and not changes in which county-months we included
common_sample <- function(d) {
  d %>% filter(unknown_heatwave_days_p90 == 0,
               unknown_heatwave_days_p95 == 0,
               !is.na(heatwave_days_p90), !is.na(heatwave_days_p95))}

race_common <- common_sample(births_race)
payer_common <- common_sample(births_payer)
print(tibble(data = c("race", "payer"),
             rows_before = c(nrow(births_race), nrow(births_payer)),
             rows_after = c(nrow(race_common), nrow(payer_common))))

# same setup as 07 but as function so no rewriting it
prep_subgroup <- function(d, type, exposure, months = 1:12) {
  d <- d %>% filter(month %in% months, !is.na(.data[[exposure]])) %>%
    mutate(group = factor(as.character(group), levels = group_levels[[type]]),
           group_id = as.integer(group), county_id = as.integer(factor(fips)),
           month_id = as.integer(factor(month)), year_id = as.integer(factor(year)),
           heat = (.data[[exposure]] - mean(.data[[exposure]])) / 5)
  stopifnot(nrow(d) > 0, all(d$included), !anyNA(d[, c("group_id", "county_id", "month_id", "year_id", "heat", "preterm", "total")]),
            all(d$total > 0), all(d$preterm >= 0), all(d$preterm <= d$total),
            all(d$preterm == floor(d$preterm)), all(d$total == floor(d$total)),
            n_distinct(d$group_id) == length(group_levels[[type]]),
            n_distinct(d$month_id) > 1, n_distinct(d$year_id) > 1,
            !anyDuplicated(d[, c("fips", "year", "month", "group")]))
  d}

# keep the same logit model. the beta-binomial adds a layer of
# variation to the preterm probability for each county-month-group
# phi controls that extra variation; let it differ by group
# rho = 1 / (phi + 1), so smaller rho means closer to binomial
# the prior on log(phi) has mean log(1000) and SD 2
# this is just a starting prior, not something estimated from literature
model_text <- function(likelihood) {
  stopifnot(likelihood %in% c("binomial", "beta_binomial"))
  outcome <- if (likelihood == "beta_binomial") {
    "a[i] <- q[i] * phi[group_id[i]]
     b[i] <- (1 - q[i]) * phi[group_id[i]]
     p[i] ~ dbeta(a[i], b[i])
     preterm[i] ~ dbin(p[i], births[i])"
  } else "preterm[i] ~ dbin(q[i], births[i])"
  dispersion <- if (likelihood == "beta_binomial") {
    "log_phi[g] ~ dnorm(6.907755, 0.25)
     phi[g] <- exp(log_phi[g])
     rho[g] <- 1 / (phi[g] + 1)"
  } else ""
  paste0("model {
    for (i in 1:N) {
      logit(q[i]) <- alpha[county_id[i]] + theta[group_id[i]] +
        beta[group_id[i]] * heat[i] + gamma[month_id[i]] + delta[year_id[i]]
      ", outcome, "
    }
    for (j in 1:J) { alpha[j] ~ dnorm(mu, tau) }
    theta[1] <- 0
    for (g in 2:G) { theta[g] ~ dnorm(0, 1) }
    for (g in 1:G) {
      beta[g] ~ dnorm(0, beta_precision)
      ", dispersion, "
    }
    gamma[1] <- 0
    for (m in 2:Kmonth) { gamma[m] ~ dnorm(0, 1) }
    delta[1] <- 0
    for (t in 2:Kyear) { delta[t] ~ dnorm(0, 1) }
    mu ~ dnorm(0, 0.01)
    sigma ~ dunif(0, 1)
    tau <- pow(sigma, -2)
  }")}

# summarize the heat coefficients and compare them within each draw
summarize_heat <- function(draws, labels) {
  b <- draws[, paste0("beta[", seq_along(labels), "]"), drop = FALSE]
  effects <- tibble(group = labels, mean_beta = colMeans(b),
                    mean_OR = colMeans(exp(b)), lower = apply(exp(b), 2, quantile, .025),
                    upper = apply(exp(b), 2, quantile, .975), prob_positive = colMeans(b > 0))
  pairs <- if (length(labels) == 3) list(c(1, 2), c(1, 3), c(3, 2)) else list(c(1, 2))
  comparisons <- map_dfr(pairs, function(pair) {
    x <- b[, pair[2]] - b[, pair[1]]
    tibble(comparison = paste(labels[pair[2]], "vs", labels[pair[1]]),
           mean_diff = mean(x), lower = quantile(x, .025), upper = quantile(x, .975),
           prob_positive = mean(x > 0))})
  list(effects = effects, comparisons = comparisons)}

# same check as 07, except use beta-binomial variance and simulate
# a new probability for each row if we're fitting beta-binomial
# don't reuse the fitted latent p values when simulating new counts
check_fit <- function(draws, d, labels, likelihood) {
  index <- function(name, id) match(paste0(name, "[", id, "]"), colnames(draws))
  ia <- index("alpha", d$county_id); it <- index("theta", d$group_id)
  ib <- index("beta", d$group_id); im <- index("gamma", d$month_id)
  iy <- index("delta", d$year_id)
  ip <- if (likelihood == "beta_binomial") index("phi", d$group_id) else NULL
  stopifnot(!anyNA(c(ia, it, ib, im, iy, ip)))
  map_dfr(seq_len(nrow(draws)), function(s) {
    q <- plogis(draws[s, ia] + draws[s, it] + draws[s, ib] * d$heat +
                  draws[s, im] + draws[s, iy])
    expected <- d$total * q
    variance <- d$total * q * (1 - q)
    if (likelihood == "beta_binomial") {
      phi <- draws[s, ip]
      variance <- variance * (1 + (d$total - 1) / (phi + 1))
      p_rep <- rbeta(nrow(d), q * phi, (1 - q) * phi)
    } else p_rep <- q
    simulated <- rbinom(nrow(d), d$total, p_rep)
    stopifnot(all(is.finite(variance)), all(variance > 0))
    obs <- (d$preterm - expected)^2 / variance
    rep <- (simulated - expected)^2 / variance
    tibble(draw = s, group = c("Overall", labels),
           T_obs = c(sum(obs), map_dbl(seq_along(labels), ~sum(obs[d$group_id == .x]))),
           T_rep = c(sum(rep), map_dbl(seq_along(labels), ~sum(rep[d$group_id == .x]))))
  })}

# fit one model, save its results, then check the next one.
# no plots are sent to the RStudio plot window.
fit_subgroup <- function(d, type, exposure, name, likelihood = "beta_binomial",
                         months = 1:12, beta_sd = .25, n_iter = 10000,
                         burn = 3000, thin = 2, overwrite = FALSE) {
  path <- file.path("results/models", paste0(name, ".rds"))
  if (file.exists(path) && !overwrite) {
    message("already saved: ", name)
    return(invisible(readRDS(path)))
  }
  d <- prep_subgroup(d, type, exposure, months)
  labels <- unname(group_labels[group_levels[[type]]])
  jd <- list(preterm = d$preterm, births = d$total, heat = d$heat,
             county_id = d$county_id, group_id = d$group_id,
             month_id = d$month_id, year_id = d$year_id,
             N = nrow(d), J = n_distinct(d$county_id), G = length(labels),
             Kmonth = n_distinct(d$month_id), Kyear = n_distinct(d$year_id),
             beta_precision = 1 / beta_sd^2)
  message("fitting ", name, " (", nrow(d), " rows)")
  set.seed(2026)
  # start near the observed rates, with slightly different starting chains
  inits <- lapply(1:3, function(k) {
    z <- list(alpha = rep(qlogis(sum(d$preterm) / sum(d$total)) + (k-2)*.1, jd$J),
              beta = rep((k-2)*.02, jd$G), sigma = .3, mu = -2,
              .RNG.name = "base::Mersenne-Twister", .RNG.seed = 2026L + k)
    if (likelihood == "beta_binomial") z$log_phi <- rep(log(1000) + (k-2)*.2, jd$G)
    z
  })
  con <- textConnection(model_text(likelihood))
  on.exit(close(con), add = TRUE)
  model <- jags.model(con, data = jd, inits = inits, n.chains = 3, n.adapt = 1000)
  update(model, n.iter = burn)
  params <- c("beta", "theta", "gamma", "delta", "mu", "sigma")
  if (likelihood == "beta_binomial") params <- c(params, "phi", "rho")
  samples <- coda.samples(model, params, n.iter = n_iter, thin = thin)
  draws <- as.matrix(samples)
  # leave out the reference coefficients (they're fixed at zero)
  keep <- colnames(draws)[apply(draws, 2, sd) > 0]
  diag_samples <- samples[, keep, drop = FALSE]
  rhat <- gelman.diag(diag_samples, autoburnin = FALSE, multivariate = FALSE)$psrf
  ess <- effectiveSize(diag_samples)
  diagnostics <- tibble(parameter = names(ess), ESS = as.numeric(ess),
                        Rhat = rhat[names(ess), 1], Rhat_upper = rhat[names(ess), 2])
  summaries <- summarize_heat(draws, labels)
  meta <- tibble(model = name, type = type, likelihood = likelihood, exposure = exposure,
                 n = nrow(d), counties = jd$J, births = sum(d$total), beta_sd = beta_sd,
                 months = paste(sort(unique(d$month)), collapse = ","),
                 heat_center = mean(d[[exposure]]))
  effects <- bind_cols(meta[rep(1, nrow(summaries$effects)), ], summaries$effects)
  comparisons <- bind_cols(meta[rep(1, nrow(summaries$comparisons)), ], summaries$comparisons)
  # save main draws before the extra sampling for the PPC
  out <- list(meta = meta, effects = effects, comparisons = comparisons,
              samples = samples, diagnostics = diagnostics)
  saveRDS(out, sub("\\.rds$", "_main.rds", path))
  write_csv(effects, paste0("results/", name, "_effects.csv"))
  write_csv(comparisons, paste0("results/", name, "_comparisons.csv"))
  write_csv(diagnostics, paste0("results/", name, "_diagnostics.csv"))
  print(effects %>% select(group, mean_OR, lower, upper, prob_positive), width = Inf)
  print(diagnostics %>% filter(str_detect(parameter, "^beta|^phi|^rho")), n = Inf)
  if (any(diagnostics$Rhat > 1.01 | diagnostics$ESS < 400, na.rm = TRUE))
    warning(name, ": some parameters need more MCMC; check diagnostics before reporting")
  beta_samples <- samples[, paste0("beta[", seq_along(labels), "]"), drop = FALSE]
  pdf(paste0("figures/", name, "_traceplots.pdf"), width = 10, height = 6)
  tryCatch(traceplot(beta_samples), finally = dev.off())
  pdf(paste0("figures/", name, "_autocorrelation.pdf"), width = 10, height = 6)
  tryCatch(autocorr.plot(beta_samples), finally = dev.off())
  # only save a few draws of the county intercepts for the fit check
  pp_params <- c("alpha", "beta", "theta", "gamma", "delta")
  if (likelihood == "beta_binomial") pp_params <- c(pp_params, "phi")
  pp_draws <- as.matrix(coda.samples(model, pp_params, n.iter = 1000, thin = 10))
  saveRDS(pp_draws, paste0("results/models/", name, "_ppc_draws.rds"))
  set.seed(2026)
  ppc <- check_fit(pp_draws, d, labels, likelihood)
  ppc_summary <- ppc %>% group_by(group) %>%
    summarise(mean_observed = mean(T_obs), mean_simulated = mean(T_rep),
              dispersion_ratio = median(T_obs / T_rep),
              bayesian_p = mean(T_rep >= T_obs), .groups = "drop")
  print(ppc_summary, width = Inf)
  write_csv(ppc_summary, paste0("results/", name, "_ppc.csv"))
  write_csv(ppc, paste0("results/", name, "_ppc_draws.csv"))
  p <- ggplot(ppc, aes(group, T_obs / T_rep)) + geom_boxplot(fill = "navy") +
    geom_hline(yintercept = 1, linetype = "dashed", color = "orange") +
    labs(title = "Observed vs simulated variation", x = NULL, y = "Observed / simulated discrepancy") +
    theme_minimal()
  ggsave(paste0("figures/", name, "_dispersion.pdf"), p, width = 8, height = 5)
  out$ppc <- ppc_summary
  saveRDS(out, path)
  invisible(out)}

# start with the race p90 model to see if the extra variation helps.
# change to the other names once you've looked at the first fit.
# to run all four: c("race_p90", "race_p95", "payer_p90", "payer_p95")
if (!isTRUE(getOption("subgroup.helpers_only", FALSE))) {
  models_to_run <- c("race_p90")
  likelihood <- "beta_binomial"
  for (name in models_to_run) {
    type <- if (startsWith(name, "race")) "race" else "payer"
    exposure <- if (endsWith(name, "p90")) "heatwave_days_p90" else "heatwave_days_p95"
    d <- if (type == "race") race_common else payer_common
    fit_subgroup(d, type, exposure, paste0(name, "_", likelihood), likelihood)}}