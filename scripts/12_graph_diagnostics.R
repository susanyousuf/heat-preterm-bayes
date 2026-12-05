# graphical diagnostics and posterior summaries
# run from the project root; use saved draws only

library(coda)

out <- "figures/final_revised/diagnostics"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
chain_col <- c("#0072B2", "#D55E00", "#666666")
blue <- chain_col[1]
orange <- chain_col[2]

load_fit <- function(name) {
  fit <- readRDS(file.path("results/models", paste0(name, ".rds")))
  stopifnot(inherits(fit$samples, "mcmc.list"), length(fit$samples) == 3)
  fit
}

# shortest empirical contiguous interval from the pooled posterior draws
hpd <- function(x) {
  as.numeric(HPDinterval(mcmc(as.numeric(x)), prob = .95)[1, ])
}

# use the actual iteration numbers and keep chains separate
get_chain <- function(fit, parameter) {
  lapply(fit$samples, function(ch) {
    x <- as.matrix(ch)[, parameter]
    # report heat coefficients per day rather than per five days
    if (grepl("^beta\\[", parameter)) x <- x / 5
    list(iteration = as.numeric(time(ch)), value = as.numeric(x))
  })
}

# save each figure as a pdf and a png
save_panel <- function(name, draw, width = 10, height = 8) {
  for (ext in c("pdf", "png")) {
    path <- file.path(out, paste0(name, ".", ext))
    if (ext == "pdf") pdf(path, width = width, height = height)
    else png(path, width = width, height = height, units = "in", res = 300)
    tryCatch(draw(), finally = dev.off())
  }
}

panel_setup <- function(n) {
  layout(
    matrix(seq_len(2 * n), nrow = n, byrow = TRUE),
    widths = c(1.45, 1)
  )
  
  par(
    mar = c(3.5, 6.4, 2.0, 1.0),
    oma = c(2.4, 0, 3.3, 0),
    mgp = c(4.6, 0.65, 0),
    tcl = -.25,
    las = 1,
    cex = .85
  )
}

chain_legend <- function() {
  par(xpd = NA)
  legend("topright", legend = paste("Chain", 1:3), col = chain_col,
         lty = 1, lwd = 1.2, bty = "n", cex = .75)
  par(xpd = FALSE)
}

# trace plots and autocorrelation, following the paired-panel lecture example
trace_acf <- function(fit, params, labels, title) {
  panel_setup(length(params))
  for (i in seq_along(params)) {
    ch <- get_chain(fit, params[i])
    yr <- range(unlist(lapply(ch, function(z) z$value)))
    xr <- range(unlist(lapply(ch, function(z) z$iteration)))
    plot(NA, xlim = xr, ylim = yr, xlab = "Iteration", ylab = labels[i],
         main = if (i == 1) "Trace plots" else "", type = "n")
    for (k in seq_along(ch)) lines(ch[[k]]$iteration, ch[[k]]$value,
                                   col = adjustcolor(chain_col[k], .65), lwd = .65)
    if (i == 1) chain_legend()
    a <- lapply(ch, function(z) as.numeric(acf(z$value, lag.max = 50, plot = FALSE)$acf))
    plot(NA, xlim = c(-.5, 50.5), ylim = c(-1, 1), xlab = "Lag (saved draws)",
         ylab = "Autocorrelation", main = if (i == 1) "Autocorrelations" else "")
    abline(h = 0, col = "gray70")
    for (k in seq_along(a)) {
      lag <- seq_along(a[[k]]) - 1 + (k - 2) * .23
      segments(lag, 0, lag, a[[k]], col = chain_col[k], lwd = .8)
    }
  }
  mtext(title, side = 3, outer = TRUE, line = 1.3, font = 2, cex = 1.1)
  mtext("Post-burn-in draws. Heat coefficients are on the one-day log-odds scale.",
        side = 1, outer = TRUE, line = .4, cex = .78)
}

# cumulative means by chain and pooled posterior densities with 95% HPD intervals
mean_density <- function(fit, params, labels, title) {
  panel_setup(length(params))
  for (i in seq_along(params)) {
    ch <- get_chain(fit, params[i])
    pooled <- unlist(lapply(ch, function(z) z$value))
    rm <- lapply(ch, function(z) cumsum(z$value) / seq_along(z$value))
    xr <- range(unlist(lapply(ch, function(z) z$iteration)))
    plot(NA, xlim = xr, ylim = range(c(unlist(rm), mean(pooled))),
         xlab = "Iteration", ylab = labels[i],
         main = if (i == 1) "Running means" else "")
    abline(h = mean(pooled), lty = 2, col = "gray55")
    for (k in seq_along(ch)) lines(ch[[k]]$iteration, rm[[k]], col = chain_col[k], lwd = .9)
    if (i == 1) chain_legend()
    d <- density(pooled)
    ci <- hpd(pooled)
    plot(d, main = if (i == 1) "Posterior densities" else "", xlab = labels[i],
         ylab = "Density", ylim = c(0, max(d$y) * 1.05), col = blue, lwd = 1.5)
    if (grepl("^beta\\[", params[i])) abline(v = 0, lty = 2, col = "gray60")
    segments(ci[1], 0, ci[2], 0, lwd = 4, col = orange)
    points(mean(pooled), 0, pch = 16, cex = .8, col = blue)
  }
  mtext(title, side = 3, outer = TRUE, line = 1.3, font = 2, cex = 1.1)
  mtext("Dashed horizontal lines: pooled posterior means. Orange segments: 95% HPD intervals.",
        side = 1, outer = TRUE, line = .4, cex = .76)
}

# the prior-sensitivity model from the uploaded graphs, plus the model with most flags
examples <- list(
  list(name = "payer_p90_current_matched_prior010_beta_binomial_collapsed",
       stem = "payer_prior010", title = "Payer model, alternative prior",
       params = c("beta[1]", "beta[2]", "phi[1]", "phi[2]"),
       labels = c("Private beta", "Medicaid beta", "Private phi", "Medicaid phi")),
  list(name = "payer_p90_lag_beta_binomial_collapsed",
       stem = "payer_previous_month", title = "Payer model, previous-month exposure",
       params = c("beta[1]", "beta[2]", "gamma[7]", "delta[6]"),
       labels = c("Private beta", "Medicaid beta", "July effect", "2021 effect")),
  list(name = "race_p90_beta_binomial_long",
       stem = "race_year_round", title = "Race/ethnicity model, year-round",
       params = c("beta[1]", "beta[2]", "beta[3]", "phi[3]"),
       labels = c("NH White beta", "NH Black beta", "Hispanic beta", "Hispanic phi"))
)
for (e in examples) {
  fit <- load_fit(e$name)
  save_panel(paste0(e$stem, "_trace_acf"), function() trace_acf(fit, e$params, e$labels, e$title))
  save_panel(paste0(e$stem, "_mean_density"), function() mean_density(fit, e$params, e$labels, e$title))
}

# compare the actual posterior densities under the two priors on the matched samples
prior_pairs <- list(
  race = c("race_p90_current_matched_beta_binomial_collapsed",
           "race_p90_current_matched_prior010_beta_binomial_collapsed"),
  payer = c("payer_p90_current_matched_beta_binomial_collapsed",
            "payer_p90_current_matched_prior010_beta_binomial_collapsed")
)
group_names <- list(race = c("NH White", "NH Black", "Hispanic"), payer = c("Private", "Medicaid"))
prior_data <- list()
for (type in names(prior_pairs)) {
  fits <- lapply(prior_pairs[[type]], load_fit)
  for (g in seq_along(group_names[[type]])) {
    x <- lapply(fits, function(f) as.matrix(f$samples)[, paste0("beta[", g, "]")] / 5)
    prior_data[[group_names[[type]][g]]] <- x
  }
}
# common x scale and common smoothing bandwidth across all panels
xr <- range(c(0, unlist(prior_data)))
xr <- xr + c(-1, 1) * diff(xr) * .05
bw <- median(unlist(lapply(prior_data, function(pair) sapply(pair, bw.nrd0))))
stopifnot(is.finite(bw), bw > 0)
prior_density <- lapply(prior_data, function(pair) lapply(pair, density, bw = bw, from = xr[1], to = xr[2]))
ymax <- max(unlist(lapply(prior_density, function(pair) sapply(pair, function(d) max(d$y)))))
save_panel("prior_sensitivity_densities", function() {
  par(mfrow = c(2, 3), mar = c(4, 4, 2.5, .8), oma = c(2, 0, 3.5, 0),
      mgp = c(2.4, .7, 0), las = 1, cex = .85)
  for (g in names(prior_density)) {
    d <- prior_density[[g]]
    plot(d[[1]], xlim = xr, ylim = c(0, ymax * 1.05), main = g,
         xlab = "Daily heat coefficient (log odds)", ylab = "Density", col = blue, lwd = 1.8)
    lines(d[[2]], col = orange, lwd = 1.8, lty = 2)
    abline(v = 0, lty = 3, col = "gray60")
  }
  plot.new()
  legend("center", legend = c("Prior SD = 0.25", "Prior SD = 0.10"),
         col = c(blue, orange), lty = c(1, 2), lwd = 2, bty = "n")
  mtext("Sensitivity to prior specification", side = 3, outer = TRUE, line = 1.4, font = 2, cex = 1.15)
  mtext("90th-percentile threshold, birth-month exposure. Prior SDs refer to the fitted five-day coefficients.",
        side = 1, outer = TRUE, line = .4, cex = .75)
}, width = 11, height = 6.5)

# calculate HPD intervals separately from the equal-tailed intervals already reported
# transform the posterior draws before calculating HPD intervals on the odds-ratio scale
model_names <- c(
  "race_p90_beta_binomial_long", "race_p95_beta_binomial_long",
  "race_p90_summer_beta_binomial_collapsed", "race_p95_summer_beta_binomial_collapsed",
  "payer_p90_beta_binomial_collapsed", "payer_p95_beta_binomial_collapsed",
  "payer_p90_summer_beta_binomial_collapsed", "payer_p95_summer_beta_binomial_collapsed",
  "race_p90_current_matched_beta_binomial_collapsed", "race_p90_lag_beta_binomial_collapsed",
  "payer_p90_current_matched_beta_binomial_collapsed", "payer_p90_lag_beta_binomial_collapsed",
  prior_pairs$race[2], prior_pairs$payer[2])
effects_hpd <- list()
contrasts_hpd <- list()
for (m in model_names) {
  fit <- load_fit(m)
  g <- group_names[[if (startsWith(m, "race")) "race" else "payer"]]
  b <- as.matrix(fit$samples)[, paste0("beta[", seq_along(g), "]"), drop = FALSE] / 5
  effects_hpd[[m]] <- do.call(rbind, lapply(seq_along(g), function(i) {
    x <- b[, i]; o <- exp(x); bi <- hpd(x); oi <- hpd(o)
    data.frame(model = m, group = g[i], mean_beta = mean(x), beta_hpd_lower = bi[1],
               beta_hpd_upper = bi[2], mean_OR = mean(o), OR_hpd_lower = oi[1],
               OR_hpd_upper = oi[2], prob_positive = mean(x > 0))
  }))
  # preserve the same subtraction direction as the existing comparison table
  idx <- if (length(g) == 3) list(c(2,1), c(3,1), c(2,3)) else list(c(2,1))
  contrasts_hpd[[m]] <- do.call(rbind, lapply(idx, function(j) {
    x <- b[, j[1]] - b[, j[2]]; ci <- hpd(x)
    data.frame(model = m, comparison = paste(g[j[1]], "vs", g[j[2]]),
               mean_diff = mean(x), hpd_lower = ci[1], hpd_upper = ci[2],
               prob_positive = mean(x > 0), excludes_zero = ci[1] > 0 | ci[2] < 0)
  }))
}
effects_hpd <- do.call(rbind, effects_hpd)
contrasts_hpd <- do.call(rbind, contrasts_hpd)
stopifnot(nrow(effects_hpd) == 35, nrow(contrasts_hpd) == 28)
write.csv(effects_hpd, "results/final_posterior_effects_daily_hpd.csv", row.names = FALSE)
write.csv(contrasts_hpd, "results/final_subgroup_comparisons_daily_hpd.csv", row.names = FALSE)
message("finished: ", normalizePath(out))
print(list.files(out))
