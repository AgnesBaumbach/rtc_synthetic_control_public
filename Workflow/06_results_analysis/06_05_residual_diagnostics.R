################################################################################
# 06_05_residual_diagnostics.R
#
# Exploratory diagnostics of pre-treatment residual autocorrelation
# for conventional SCM and Ridge ASCM.
#
# State-specific sample ACF (lags 1–5) and Ljung–Box test (lag 2,
# fitdf = 0). State averages assign equal weight to each state.
#
# Main comparison: 31 baseline and 36 extended treated states.
# Corresponds to Section 5.4.1 and Appendix A.4.1 of the master's thesis.
#
# Run from the project root using saved model estimates and final
# pointwise inference summaries. No models are re-estimated.
# The residual export is the input for 06_06_stationarity_diagnostics.R.
################################################################################

ROOT <- "."
OUT <- file.path(ROOT, "Output/Comparison/conformal_inference/residual_diagnostics")
MAX_LAG <- 5L
LB_LAG <- 2L   # Same specification as the original residual diagnostics
METHODS <- c("SCM", "Ridge ASCM")

specs <- list(
  baseline = list(
    analysis = "main_specification",
    summary = "Output/Conformal/baseline_final/conformal_summary.csv",
    expected_n = 33L
  ),
  extended = list(
    analysis = "extended_2024",
    summary = "Output/Conformal/extended_2024/grid_corrected/conformal_summary.csv",
    expected_n = 36L
  )
)

model_paths <- function(analysis) {
  setNames(file.path(ROOT, c(
    file.path("Output/Synth/SCM_results", analysis, "scm_results_complete.rds"),
    file.path("Output/AugSynth/ASCM_results", analysis, "ascm_results_complete.rds")
  )), METHODS)
}

required <- unlist(lapply(specs, function(s)
  c(model_paths(s$analysis), file.path(ROOT, s$summary))), use.names = FALSE)
if (!all(file.exists(required))) {
  stop("Run from the project root. Missing files:\n",
       paste(required[!file.exists(required)], collapse = "\n"))
}

# 1. Identify the exact state sample used in the final pointwise analysis.
# Confidence levels are not separate residual series.
get_sample <- function(s) {
  ci <- read.csv(file.path(ROOT, s$summary), stringsAsFactors = FALSE)
  stopifnot(all(c("method", "state", "event_time", "year",
                  "treatment_year", "confidence_level") %in% names(ci)))
  ci$method <- tolower(ci$method)
  stopifnot(setequal(unique(ci$method), c("scm", "ascm")),
            !anyNA(ci[c("method", "state", "event_time", "year",
                        "treatment_year", "confidence_level")]))
  stopifnot(setequal(unique(ci$confidence_level), c(0.90, 0.95)),
            !anyDuplicated(ci[c("method", "state", "event_time", "confidence_level")]))
  keys <- c("state", "year", "treatment_year", "event_time")
  scm <- unique(ci[ci$method == "scm", keys])
  ascm <- unique(ci[ci$method == "ascm", keys])
  pairs <- merge(scm, ascm, by = keys)
  stopifnot(nrow(pairs) == nrow(scm), nrow(pairs) == nrow(ascm),
            all(pairs$event_time == pairs$year - pairs$treatment_year),
            all(pairs$event_time %in% 0:10))
  states <- sort(unique(pairs$state))
  stopifnot(length(states) == s$expected_n)
  full <- states[vapply(states, function(st)
    setequal(pairs$event_time[pairs$state == st], 0:10), logical(1))]
  list(states = states, full = full, pairs = pairs)
}

samples <- lapply(specs, get_sample)
stopifnot(length(samples$baseline$full) == 31L,
          length(samples$extended$full) == 36L,
          all(samples$baseline$states %in% samples$extended$states))

sample_groups <- list(
  baseline_full = list(period = "baseline", states = samples$baseline$full),
  baseline_all = list(period = "baseline", states = samples$baseline$states),
  extended_all = list(period = "extended", states = samples$extended$states),
  extended_common31 = list(period = "extended", states = samples$baseline$full)
)
sample_labels <- c(
  baseline_full = "Baseline (31, full horizon)",
  baseline_all = "Baseline (all 33)",
  extended_all = "Extended (36)",
  extended_common31 = "Extended (common 31)"
)

# 2. Extract ORIGINAL fitted pre-treatment gaps, not null-adjusted residuals.
# Each state-method series must use exactly its model's pre-treatment years.
extract_pre <- function(r, st, method, period) {
  if (is.null(r) || !is.null(r$error) || !is.data.frame(r$plot_df))
    stop("Missing or failed model: ", period, " / ", method, " / ", st)
  p <- r$plot_df
  stopifnot(all(c("year", "gap", "treated", "synthetic") %in% names(p)),
            length(r$treatment_year) == 1L, is.finite(r$treatment_year),
            !anyDuplicated(p$year))
  pre <- sort(as.integer(r$pre_years))
  stopifnot(length(pre) >= MAX_LAG + 1L, !anyNA(pre),
            !anyDuplicated(pre), all(diff(pre) == 1L),
            max(pre) == r$treatment_year - 1L,
            all(pre %in% p$year))
  p <- p[match(pre, p$year), , drop = FALSE]
  stopifnot(all(p$year == pre),
            all(is.finite(p$gap)), all(is.finite(p$treated)),
            all(is.finite(p$synthetic)),
            isTRUE(all.equal(as.numeric(p$gap),
                             as.numeric(p$treated - p$synthetic),
                             tolerance = 1e-8)))
  data.frame(period = period, state = st, method = method,
             treatment_year = r$treatment_year, year = pre,
             treated = p$treated, residual = p$gap)
}

residual_rows <- list()
for (period in names(specs)) {
  models <- lapply(model_paths(specs[[period]]$analysis), readRDS)
  for (st in samples[[period]]$states) {
    s <- extract_pre(models[["SCM"]][[st]], st, "SCM", period)
    a <- extract_pre(models[["Ridge ASCM"]][[st]], st, "Ridge ASCM", period)
    stopifnot(identical(s$year, a$year),
              isTRUE(all.equal(s$treatment_year, a$treatment_year)),
              isTRUE(all.equal(s$treated, a$treated, tolerance = 1e-8)),
              setequal(models[["SCM"]][[st]]$donor_states_balanced,
                       models[["Ridge ASCM"]][[st]]$donor_states_balanced))
    yr <- unique(samples[[period]]$pairs$treatment_year[
      samples[[period]]$pairs$state == st])
    stopifnot(length(yr) == 1L, yr == s$treatment_year)
    residual_rows[[length(residual_rows) + 1L]] <- rbind(s, a)
  }
  rm(models)
}
residuals <- do.call(rbind, residual_rows)
stopifnot(!anyDuplicated(residuals[c("period", "state", "method", "year")]))

# 3. State-specific sample ACF and Ljung-Box Q(2).
# stats::acf uses demeaning and incorporates the finite-sample normalisation.
# A constant residual path has undefined autocorrelation, not zero ACF.
series <- split(residuals, list(residuals$period, residuals$state, residuals$method),
                drop = TRUE)
diagnostics <- lapply(series, function(d) {
  d <- d[order(d$year), ]
  u <- d$residual
  n <- length(u)
  valid <- is.finite(sd(u)) && sd(u) > 0
  ac <- rep(NA_real_, MAX_LAG)
  q <- p <- NA_real_
  if (valid) {
    ac <- as.numeric(stats::acf(u, lag.max = MAX_LAG,
                                plot = FALSE, demean = TRUE)$acf)[-1L]
    lb <- stats::Box.test(u, lag = LB_LAG, type = "Ljung-Box", fitdf = 0)
    q <- unname(lb$statistic)
    p <- lb$p.value
  }
  row <- data.frame(period = d$period[1], state = d$state[1],
                    method = d$method[1], treatment_year = d$treatment_year[1],
                    T0 = n, valid_acf = valid,
                    pre_rmspe = sqrt(mean(u^2)),
                    ljung_box_lag = LB_LAG, ljung_box_statistic = q,
                    ljung_box_p = p,
                    ljung_box_reject_05 = p < 0.05,
                    ljung_box_reject_10 = p < 0.10)
  for (k in seq_len(MAX_LAG)) row[[paste0("acf_lag", k)]] <- ac[k]
  row
})
state_stats <- do.call(rbind, diagnostics)
rownames(state_stats) <- NULL
state_stats <- state_stats[order(state_stats$period, state_stats$state,
                                 match(state_stats$method, METHODS)), ]
stopifnot(nrow(state_stats) == 2L * (33L + 36L))

# 4. Aggregate across states (equal state weights, not pooled time series).
group_data <- function(x, id) {
  g <- sample_groups[[id]]
  x[x$period == g$period & x$state %in% g$states, , drop = FALSE]
}
safe_mean <- function(x) if (any(is.finite(x))) mean(x, na.rm = TRUE) else NA_real_
safe_median <- function(x) if (any(is.finite(x))) median(x, na.rm = TRUE) else NA_real_

aggregate_rows <- list()
lag_rows <- list()
for (id in names(sample_groups)) {
  d <- group_data(state_stats, id)
  for (m in METHODS) {
    z <- d[d$method == m, ]
    stopifnot(nrow(z) == length(sample_groups[[id]]$states))
    a <- z$acf_lag1
    aggregate_rows[[length(aggregate_rows) + 1L]] <- data.frame(
      sample = id, sample_label = unname(sample_labels[id]), method = m,
      n_states = nrow(z), n_valid = sum(z$valid_acf),
      n_residuals = sum(z$T0), min_T0 = min(z$T0), max_T0 = max(z$T0),
      mean_acf_lag1 = safe_mean(a), median_acf_lag1 = safe_median(a),
      mean_absolute_acf_lag1 = safe_mean(abs(a)),
      median_absolute_acf_lag1 = safe_median(abs(a)),
      mean_acf_lag2 = safe_mean(z$acf_lag2),
      median_acf_lag2 = safe_median(z$acf_lag2),
      positive_acf = sum(a > 0, na.rm = TRUE),
      negative_acf = sum(a < 0, na.rm = TRUE),
      absolute_acf_above_05 = sum(abs(a) > 0.5, na.rm = TRUE),
      n_valid_ljung_box = sum(is.finite(z$ljung_box_p)),
      ljung_box_significant_05 = sum(z$ljung_box_reject_05, na.rm = TRUE),
      ljung_box_significant_10 = sum(z$ljung_box_reject_10, na.rm = TRUE)
    )
    for (k in seq_len(MAX_LAG)) {
      v <- z[[paste0("acf_lag", k)]]
      lag_rows[[length(lag_rows) + 1L]] <- data.frame(
        sample = id, method = m, lag = k, n_valid = sum(is.finite(v)),
        mean_acf = safe_mean(v), median_acf = safe_median(v))
    }
  }
}
aggregate_stats <- do.call(rbind, aggregate_rows)
lag_stats <- do.call(rbind, lag_rows)

# 5. Paired method comparison and common-state stability across samples.
keys <- c("period", "state", "treatment_year", "T0")
pair_stats <- merge(state_stats[state_stats$method == "SCM", ],
                    state_stats[state_stats$method == "Ridge ASCM", ],
                    by = keys, suffixes = c("_scm", "_ascm"))
stopifnot(nrow(pair_stats) == 69L)
pair_stats$acf_lag1_difference <- pair_stats$acf_lag1_ascm - pair_stats$acf_lag1_scm
pair_stats$pre_rmspe_difference <- pair_stats$pre_rmspe_ascm - pair_stats$pre_rmspe_scm

b <- group_data(state_stats, "baseline_full")
e <- group_data(state_stats, "extended_common31")
common <- merge(b, e, by = c("state", "method"),
                suffixes = c("_baseline", "_extended"))
stopifnot(nrow(common) == 62L)
common$acf_lag1_difference <- common$acf_lag1_extended - common$acf_lag1_baseline
common$acf_lag2_difference <- common$acf_lag2_extended - common$acf_lag2_baseline

# 6. Write tables, keeping original result files untouched.
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(OUT, "plots"), showWarnings = FALSE)
save_csv <- function(d, name) write.csv(d, file.path(OUT, name), row.names = FALSE)
save_csv(residuals, "pre_treatment_residuals.csv")
save_csv(state_stats, "state_autocorrelation_diagnostics.csv")
save_csv(aggregate_stats, "aggregate_autocorrelation.csv")
save_csv(lag_stats, "acf_by_lag.csv")
save_csv(pair_stats, "paired_estimator_diagnostics.csv")
save_csv(common, "common_state_acf_comparison.csv")
save_csv(data.frame(file = required, md5 = unname(tools::md5sum(required))),
         "input_hashes.csv")
saveRDS(list(residuals = residuals, state_stats = state_stats,
             aggregate_stats = aggregate_stats, lag_stats = lag_stats,
             samples = sample_groups), file.path(OUT, "residual_diagnostics.rds"))

# 7. Mean residual autocorrelation by lag (Figure 9).

library(ggplot2)

plot_data <- lag_stats[lag_stats$sample %in% c("baseline_full", "extended_all"), ]

plot_data$sample <- factor(
  plot_data$sample,
  levels = c("baseline_full", "extended_all"),
  labels = c("Baseline (31 states)", "Extended (36 states)")
)

plot_data$method <- factor(plot_data$method, levels = METHODS)

p_acf <- ggplot(plot_data,
                aes(lag, mean_acf, colour = method, linetype = method,
                    group = method)) +
  geom_hline(yintercept = 0, colour = "grey50", linetype = "dotted",
             linewidth = 0.5) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 2.5) +
  facet_wrap(~sample, ncol = 2) +
  scale_colour_manual(values = c("SCM" = "#D55E00", "Ridge ASCM" = "#0072B2")) +
  scale_linetype_manual(values = c("SCM" = "dashed", "Ridge ASCM" = "dotdash")) +
  scale_x_continuous(breaks = 1:5) +
  scale_y_continuous(breaks = seq(-0.2, 0.8, by = 0.2)) +
  coord_cartesian(ylim = c(-0.2, 0.8)) +
  labs(x = "Lag (years)", y = "Mean residual autocorrelation",
       colour = NULL, linetype = NULL) +
  theme_minimal(base_size = 13) +
  theme(
    panel.background = element_blank(),
    plot.background = element_rect(fill = "white", colour = NA),
    panel.grid.major = element_line(colour = "grey90", linewidth = 0.4),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(colour = "grey50", fill = NA, linewidth = 0.5),
    strip.background = element_blank(),
    strip.text = element_text(size = 13, face = "plain", colour = "black"),
    axis.title = element_text(size = 13, colour = "black"),
    axis.text = element_text(size = 11, colour = "black"),
    legend.position = "bottom",
    legend.text = element_text(size = 12),
    legend.key.width = grid::unit(1.3, "cm"),
    panel.spacing = grid::unit(1, "cm"),
    plot.margin = margin(10, 10, 10, 10)
  )

ggsave(file.path(OUT, "plots", "mean_acf_by_lag.pdf"),
       p_acf, width = 8.5, height = 4.5, units = "in", bg = "white")

# 8. Report reproducibility and interpretation.
# The historical values below were obtained with lag 2 on 31 baseline states.
old <- data.frame(method = METHODS, old_mean_acf_lag1 = c(0.5585, 0.6071),
                  old_positive = c(29L, 31L), old_ljung_box_05 = c(19L, 22L))
check <- merge(old, aggregate_stats[aggregate_stats$sample == "baseline_full", ],
               by = "method")
check$matches_reference <- abs(check$mean_acf_lag1 - check$old_mean_acf_lag1) <= 0.00005 &
  check$positive_acf == check$old_positive &
  check$ljung_box_significant_05 == check$old_ljung_box_05
save_csv(check, "baseline_reference_check.csv")

report <- capture.output({
  cat("PRE-TREATMENT RESIDUAL DIAGNOSTICS\n")
  cat("ACF lags 1-", MAX_LAG, "; Ljung-Box lag ", LB_LAG, ", fitdf = 0\n", sep = "")
  cat("Residual definition: observed outcome minus original fitted synthetic outcome.\n")
  cat("Tests are descriptive, unadjusted, and use an approximate reference distribution.\n")
  cat("They motivate block permutations but do not establish stationarity, weak dependence,\n")
  cat("exchangeability, or the validity of the conformal test.\n")
  cat("State-specific length T0 determines precision; state averages are unweighted.\n")
  cat("\n--- SAMPLE AND AUTOCORRELATION ---\n")
  print(aggregate_stats[c("sample_label", "method", "n_states", "n_valid",
                          "n_residuals", "mean_acf_lag1", "mean_acf_lag2",
                          "positive_acf", "ljung_box_significant_05")],
        row.names = FALSE, digits = 4)
  cat("\n--- BASELINE REFERENCE CHECK ---\n")
  print(check[c("method", "old_mean_acf_lag1", "mean_acf_lag1",
                "old_positive", "positive_acf", "old_ljung_box_05",
                "ljung_box_significant_05", "matches_reference")],
        row.names = FALSE, digits = 5)
  cat("\n--- MEAN ACF BY LAG ---\n")
  print(lag_stats, row.names = FALSE, digits = 4)
  cat("\n--- COMMON 31 BASELINE VS EXTENDED ---\n")
  for (m in METHODS) {
    z <- common[common$method == m, ]
    v <- abs(z$acf_lag1_difference)
    cat(m, ": maximum absolute lag-1 ACF difference = ",
        if (any(is.finite(v))) max(v, na.rm = TRUE) else NA_real_, "\n", sep = "")
  }
  if (any(!check$matches_reference))
    cat("\nNOTE: Historical baseline diagnostics not reproduced exactly; inspect inputs.\n")
  cat("\n--- SESSION INFO ---\n")
  print(sessionInfo())
  cat("\nRESULTS SAVED TO: ", OUT, "\n", sep = "")
  cat("All original model and inference files were left unchanged.\n")
})
writeLines(report, file.path(OUT, "diagnostic_summary.txt"))
cat(paste(report, collapse = "\n"), "\n")
