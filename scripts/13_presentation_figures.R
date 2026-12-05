# presentation figures only -- run from the project root
# reads saved results; no JAGS, MCMC, or new predictive simulations
library(tidyverse)
library(coda)

# find the original figure script without assuming its folder
candidates <- c('scripts/11_final_figures_revised.R', '11_final_figures_revised.R')
original <- candidates[file.exists(candidates)][1]
if (is.na(original)) stop('Cannot find 11_final_figures_revised.R. Open the project root first.')
stopifnot(dir.exists('results/models'))

# keep each run separate and never overwrite the paper figures
out <- file.path('figures', paste0('PRESENTATION_', format(Sys.time(), '%Y%m%d_%H%M%S')))
main <- file.path(out, 'MAIN')
backup <- file.path(out, 'BACKUP')
paper <- file.path(out, 'PAPER')
for (d in c(main, backup, paper)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

# reuse the original plot-building code, but skip its file writes
# stop before the optional outcome simulation section
lines <- readLines(original, warn = FALSE)
end <- grep('^# observed versus replicated outcomes, in addition to discrepancy statistics', lines)
if (length(end) != 1L) stop('Original script differs from the reviewed version; check the outcome section marker.')
expr <- parse(text = lines[seq_len(end - 1L)])
e <- new.env(parent = globalenv())
for (x in expr) {
  if (is.call(x)) {
    head <- as.character(x[[1]])[1]
    if (head %in% c('save_figure', 'write_csv', 'write.csv', 'dir.create')) next
  }
  eval(x, envir = e)
}

# remove titles and captions for slides, retain specification subtitles
# paper versions keep titles off but use external manuscript captions
export_plot <- function(p, stem, dir, w, h, slide = TRUE) {
  p <- p + labs(title = NULL, caption = NULL) +
    theme(plot.title = element_blank(), plot.caption = element_blank(),
          axis.text = element_text(size = if (slide) 15 else 12),
          axis.title = element_text(size = if (slide) 16 else 13),
          strip.text = element_text(size = if (slide) 16 else 13),
          legend.text = element_text(size = if (slide) 15 else 12),
          plot.subtitle = element_text(size = if (slide) 14 else 12))
  for (ext in c('png','pdf')) {
    ggsave(file.path(dir, paste0(stem, '.', ext)), p, width = w, height = h,
           units = 'in', dpi = 400, bg = 'white')
  }
  message('saved: ', stem)
}

# numbered in presentation order; text-only slides have no image
spec <- list(
  c('p_ratio','03_model_development', '12','6'),
  c('p2','07_race_results','12','6'),
  c('p3','08_payer_results','12','6'),
  c('p_density','09_payer_contrast_densities','11','7'),
  c('p5','10a_exposure_timing','9','7'),
  c('prior','10b_prior_sensitivity','9','7'),
  c('p6','11_predictive_adequacy','11','5.8'))
for (s in spec) export_plot(e[[s[1]]], s[2], main, as.numeric(s[3]), as.numeric(s[4]))
extras <- list(c('p4','A01_payer_contrasts','10','6'),
               c('p4_race','A02_race_contrasts','9','10.5'),
               c('p_ppc_race','A03_race_ppc','11','8.4'),
               c('p_ppc_payer','A04_payer_ppc','11','8.4'))
for (s in extras) export_plot(e[[s[1]]], s[2], backup, as.numeric(s[3]), as.numeric(s[4]))

# paper figures: use external captions in the manuscript
for (s in c(spec, extras[1:2])) export_plot(e[[s[1]]], s[2], paper, as.numeric(s[3]), as.numeric(s[4]), FALSE)

# reuse the saved outcome CDF summaries if they exist; do not simulate again
for (type in c('race','payer')) {
  path <- paste0('results/final_', type, '_outcome_ppc.csv')
  if (!file.exists(path)) { message('Skipping optional CDF; missing ', path); next }
  d <- read_csv(path, show_col_types = FALSE)
  p <- ggplot(d, aes(rate)) +
    geom_ribbon(aes(ymin = lo, ymax = hi), fill = '#D55E00', alpha = .22) +
    geom_line(aes(y = replicated, color = 'Replicated'), linewidth = .9) +
    geom_line(aes(y = observed, color = 'Observed'), linewidth = .9) +
    facet_wrap(~group, ncol = 2) +
    scale_color_manual(values = c(Observed = '#0072B2', Replicated = '#D55E00')) +
    scale_x_continuous(labels = scales::label_percent()) +
    scale_y_continuous(labels = scales::label_percent()) +
    coord_cartesian(xlim = c(0,.30)) +
    labs(subtitle = 'P90, year-round', x = 'County-month preterm birth proportion',
         y = 'Cumulative proportion of observations') + e$fig_theme
  export_plot(p, paste0('A05_', type, '_outcomes'), backup, 11, 7)
  export_plot(p, paste0('A05_', type, '_outcomes'), paper, 11, 7, FALSE)
}


# paired diagnostics from saved chains
chain_col <- c("#0072B2", "#D55E00", "#666666")

load_fit <- function(name) {
  path <- file.path("results/models", paste0(name, ".rds"))
  if (!file.exists(path)) stop("Missing saved fit: ", path)
  fit <- readRDS(path)
  stopifnot(inherits(fit$samples, "mcmc.list"), length(fit$samples) == 3)
  fit
}

get_chain <- function(fit, parameter) {
  lapply(fit$samples, function(ch) {
    mat <- as.matrix(ch)
    if (!parameter %in% colnames(mat)) stop("Missing parameter: ", parameter)
    x <- mat[, parameter]
    # the fitted beta is per five days; show log odds per day
    if (grepl("^beta\\[", parameter)) x <- x / 5
    list(iteration = as.numeric(time(ch)), value = as.numeric(x))
  })
}

trace_acf <- function(fit, params, labels, title) {
  layout(matrix(seq_len(2 * length(params)), ncol = 2, byrow = TRUE),
         widths = c(1.55, 1))
  par(mar = c(2.8, 5.2, 1.9, 1), oma = c(2, 0, 3.5, 0),
      mgp = c(2.3, .7, 0), tcl = -.25, las = 1,
      cex = 1, cex.axis = .9, cex.lab = .92, cex.main = 1)
  for (i in seq_along(params)) {
    ch <- get_chain(fit, params[i])
    yr <- range(unlist(lapply(ch, function(z) z$value)))
    xr <- range(unlist(lapply(ch, function(z) z$iteration)))
    plot(NA, xlim = xr, ylim = yr, type = "n", xlab = "Iteration",
         ylab = "", main = if (i == 1) "Trace plots" else "")
    mtext(labels[i], side = 2, line = 3.8, las = 0, cex = .83)
    for (k in seq_along(ch)) {
      lines(ch[[k]]$iteration, ch[[k]]$value,
            col = adjustcolor(chain_col[k], alpha.f = .6), lwd = .6)
    }
    if (i == 1) legend("topright", legend = paste("Chain", 1:3),
                       col = chain_col, lty = 1, lwd = 1.3,
                       cex = .72, bty = "n")
    
    # calculate each chain's acf separately, without thinning or pooling
    a <- lapply(ch, function(z) {
      as.numeric(acf(z$value, lag.max = 50, plot = FALSE)$acf)
    })
    plot(NA, xlim = c(-.5, 50.5), ylim = c(-1, 1),
         xlab = "Lag (saved draws)", ylab = "Autocorrelation",
         main = if (i == 1) "Autocorrelation functions" else "")
    abline(h = 0, col = "gray70")
    for (k in seq_along(a)) {
      lag <- seq_along(a[[k]]) - 1 + (k - 2) * .23
      segments(lag, 0, lag, a[[k]], col = chain_col[k], lwd = .9)
    }
  }
  mtext(title, side = 3, outer = TRUE, line = 1.4, font = 2, cex = 1.15)
  
}

save_panel <- function(stem, fit, params, labels, title) {
  for (ext in c("png", "pdf")) {
    path <- file.path(out, paste0(stem, "_trace_acf.", ext))
    if (ext == "png") {
      png(path, width = 12, height = 8, units = "in", res = 400, bg = "white")
    } else {
      pdf(path, width = 12, height = 8, bg = "white")
    }
    tryCatch(trace_acf(fit, params, labels, title), finally = dev.off())
    message("saved: ", path)
  }
}

# same model names and parameter labels as 12_graphical_diagnostics.R
examples <- list(
  list(name = "race_p90_beta_binomial_long",
       stem = "race_year_round", title = "Race/ethnicity: P90, year-round",
       params = c("beta[1]", "beta[2]", "beta[3]", "phi[3]"),
       labels = c("NH White beta", "NH Black beta", "Hispanic beta", "Hispanic phi")),
  list(name = "payer_p90_lag_beta_binomial_collapsed",
       stem = "payer_previous_month", title = "Insurance payer: P90, previous month",
       params = c("beta[1]", "beta[2]", "gamma[7]", "delta[6]"),
       labels = c("Private beta", "Medicaid beta", "July effect", "2021 effect")),
  list(name = "payer_p90_current_matched_prior010_beta_binomial_collapsed",
       stem = "payer_prior010", title = "Insurance payer: P90, alternative prior",
       params = c("beta[1]", "beta[2]", "phi[1]", "phi[2]"),
       labels = c("Private beta", "Medicaid beta", "Private phi", "Medicaid phi"))
)

# make the race panel first; the other two are backup examples
for (e in examples) {
  fit <- load_fit(e$name)
  out <- if (e$stem == "race_year_round") main else backup
  stem <- if (e$stem == "race_year_round") "05_race_year_round" else e$stem
  save_panel(stem, fit, e$params, e$labels, e$title)
  if (e$stem == "race_year_round") {
    out <- paper
    save_panel(stem, fit, e$params, e$labels, e$title)
  }
  rm(fit)
}
message("Finished. Open: ", normalizePath(dirname(main)))
print(list.files(dirname(main), recursive = TRUE))
