################################################################################
# 06_04_conformal_inference_results.R
#
# Analysis of pointwise and joint conformal inference for conventional
# SCM and Ridge ASCM.
#
# Baseline: 1977–2014 (33 treated states; 357 state-year combinations).
# Extended: 1977–2024 (36 treated states; 396 state-year combinations).
#
# State-specific additive treatment effects in violent crimes per
# 100,000 inhabitants.
#
# Attainable p-values, rejection counts, confidence set properties,
# grid diagnostics and numerical reproducibility.
#
# Corresponds to Sections 5.4.2–5.4.4 and Appendix A.4.2–A.4.3.
# Run from the project root after finalising the inference results
# (including 05_10 and 05_11) and copying the LRZ outputs locally.
# Reads saved results only; no models are re-estimated.
################################################################################

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(ggplot2)
})

ROOT <- "."
CI <- file.path(ROOT, "Output", "Conformal")
OUT <- file.path(ROOT, "Output", "Comparison", "conformal_inference", "section_5_4")
tol <- 1e-8

paths <- c(
  baseline = file.path(CI, "baseline_final", "conformal_summary.rds"),
  extended = file.path(CI, "extended_2024", "grid_corrected", "conformal_summary.rds"),
  joint = file.path(CI, "joint_lrz", "extended_2024", "joint_summary.csv"),
  grid = file.path(CI, "extended_2024", "grid_corrected", "grid_diagnostics.csv"),
  grid_comparison = file.path(CI, "extended_2024", "grid_corrected", "grid_boundary_comparison.csv"),
  baseline_mac = file.path(CI, "main_specification", "conformal_summary.rds"),
  baseline_lrz = file.path(CI, "baseline_lrz_scm", "final", "conformal_summary.rds"),
  joint_mac = file.path(CI, "joint", "extended_2024", "joint_summary.csv")
)
if (!all(file.exists(paths))) {
  stop("Run from project root. Missing: ", paste(paths[!file.exists(paths)], collapse = "; "))
}
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

save_table <- function(x, name) {
  write.csv(x, file.path(OUT, paste0(name, ".csv")), row.names = FALSE, na = "")
}
report <- function(x, name) {
  cat("\n--- ", name, " ---\n", sep = "")
  print(as_tibble(x), n = Inf, width = Inf)
  save_table(x, name)
}
label_method <- function(x) {
  case_when(tolower(x) == "scm" ~ "SCM",
            tolower(x) == "ascm" ~ "Ridge ASCM",
            TRUE ~ NA_character_)
}
read_point <- function(path) {
  as_tibble(readRDS(path)) %>%
    mutate(method = label_method(method),
           alpha = round(1 - confidence_level, 10))
}
read_joint <- function(path) {
  as_tibble(read.csv(path, stringsAsFactors = FALSE)) %>%
    mutate(method = label_method(method))
}

b <- read_point(paths[["baseline"]])
e <- read_point(paths[["extended"]])
j <- read_joint(paths[["joint"]])
keys <- c("method", "state", "year", "event_time", "confidence_level")

################################################################################
# 1. Validate final results and construct comparable samples
################################################################################
check_point <- function(x, n, ns, require_full_horizon = FALSE) {
  required <- c(keys, "treatment_year", "theta_hat", "ci_lower", "ci_upper",
                "p_value_zero", "reject_zero", "T0", "min_p_value",
                "full_set", "empty_set", "disconnected", "grid_boundary",
                "n_failed_theta", "incomplete_set", "alpha")
  stopifnot(all(required %in% names(x)), nrow(x) == n,
            n_distinct(x$state) == ns, !anyDuplicated(x[keys]),
            !anyNA(x[setdiff(required, c("ci_lower", "ci_upper"))]),
            setequal(x$method, c("SCM", "Ridge ASCM")),
            setequal(x$confidence_level, c(.90, .95)),
            all(x$event_time == x$year - x$treatment_year),
            all(x$event_time %in% 0:10),
            all(abs(x$min_p_value - 1/(x$T0+1)) < tol),
            all(x$p_value_zero >= x$min_p_value - tol),
            all(x$p_value_zero <= 1 + tol),
            all(x$reject_zero == (x$p_value_zero <= x$alpha + 1e-12)),
            !any(x$incomplete_set), !any(x$grid_boundary),
            all(x$n_failed_theta == 0),
            all(x$ci_lower[x$full_set] == -Inf),
            all(x$ci_upper[x$full_set] == Inf))
  counts <- x %>% count(method, state, confidence_level, name = "n_years")
  stopifnot(nrow(counts) == 4L * ns)
  if (require_full_horizon) stopifnot(all(counts$n_years == 11L))
}
check_point(b, 1428L, 33L)
check_point(e, 1584L, 36L, TRUE)

b10 <- b %>% group_by(state) %>% filter(all(0:10 %in% event_time)) %>% ungroup()
stopifnot(n_distinct(b10$state) == 31L, nrow(b10) == 31L * 11L * 4L)
common <- sort(unique(b10$state))
stopifnot(all(common %in% e$state))

# Different samples are explicitly labelled; do not contrast raw counts
# as if the number of eligible states were the same.
point <- bind_rows(
  mutate(b, sample = "Baseline (all 33)"),
  mutate(b10, sample = "Baseline (31, full horizon)"),
  mutate(e, sample = "Extended (36)"),
  mutate(filter(e, state %in% common), sample = "Extended (common 31)")
) %>%
  mutate(can_reject = min_p_value <= alpha + 1e-12,
         informative = !full_set & !empty_set & !grid_boundary & !incomplete_set &
           is.finite(ci_lower) & is.finite(ci_upper),
         span = if_else(informative, ci_upper - ci_lower, NA_real_))

stopifnot(all(point$span[point$informative] >= 0))
report(point %>% group_by(sample, method) %>%
         summarise(n_states = n_distinct(state),
                   state_years = n()/2L, confidence_sets = n(), .groups = "drop"),
       "sample_overview")

################################################################################
# 2. Attainable p-values (state-level, NOT state-year counts)
################################################################################

floor_table <- point %>%
  distinct(sample, method, state, T0, confidence_level, can_reject) %>%
  group_by(sample, method, confidence_level) %>%
  summarise(n_states = n(), n_can_reject = sum(can_reject),
            cannot_reject = sum(!can_reject),
            min_T0 = min(T0), max_T0 = max(T0), .groups = "drop")
report(floor_table, "pointwise_attainable_p_values")
save_table(point %>%
             distinct(sample, method, state, treatment_year, T0,
                      min_p_value, confidence_level, can_reject),
           "pointwise_attainable_p_values_by_state")

################################################################################
# 3. Pointwise rejection patterns
# Counts refer to individual tests; no adjustment for multiple testing.
################################################################################
by_time <- point %>%
  group_by(sample, method, confidence_level, event_time) %>%
  summarise(n_tests = n(), n_can_reject = sum(can_reject),
            n_reject = sum(reject_zero),
            reject_pct = 100 * n_reject / n_tests,
            reject_pct_eligible = if_else(n_can_reject > 0,
                                          100 * n_reject/n_can_reject, NA_real_),
            .groups = "drop")
save_table(by_time, "pointwise_rejections_by_event_time")
report(filter(by_time, event_time %in% c(0, 5, 10)),
       "pointwise_rejections_selected_years")

overall <- point %>%
  group_by(sample, method, confidence_level) %>%
  summarise(n_tests = n(), n_can_reject = sum(can_reject),
            n_reject = sum(reject_zero), reject_pct = 100 * n_reject/n_tests,
            reject_zero_positive_point_estimate = sum(reject_zero & theta_hat > 0),
            reject_zero_negative_point_estimate = sum(reject_zero & theta_hat < 0),
            .groups = "drop")
report(overall, "pointwise_rejections_overall")

ever <- point %>%
  group_by(sample, method, confidence_level, state) %>%
  summarise(n_years = n(), n_reject = sum(reject_zero),
            any_reject = any(reject_zero), .groups = "drop")
report(ever %>% group_by(sample, method, confidence_level) %>%
         summarise(n_states = n(), n_states_any_rejection = sum(any_reject),
                   .groups = "drop"),
       "pointwise_states_with_any_rejection")
save_table(ever, "pointwise_rejections_by_state")

# This is a list of zero-null rejections, not a simultaneous significance claim.
save_table(point %>% filter(reject_zero) %>%
             select(sample, method, state, treatment_year, year, event_time,
                    confidence_level, theta_hat, p_value_zero,
                    ci_lower, ci_upper, disconnected),
           "pointwise_significant_state_years")

################################################################################
# 4. Confidence sets: finite-grid spans, not widths of disconnected sets
################################################################################
safe_mean <- function(x) if (length(x[is.finite(x)])) mean(x[is.finite(x)]) else NA_real_
safe_med <- function(x) if (length(x[is.finite(x)])) median(x[is.finite(x)]) else NA_real_
set_summary <- point %>%
  group_by(sample, method, confidence_level) %>%
  summarise(n_sets = n(), n_full = sum(full_set),
            n_empty = sum(empty_set), n_grid_boundary = sum(grid_boundary),
            n_incomplete = sum(incomplete_set),
            n_informative_finite_span = sum(informative),
            n_disconnected = sum(disconnected),
            n_disconnected_informative = sum(disconnected & informative),
            pct_full = 100*n_full/n_sets,
            mean_span = safe_mean(span), median_span = safe_med(span),
            mean_span_connected = safe_mean(span[!disconnected]),
            median_span_connected = safe_med(span[!disconnected]),
            .groups = "drop")
report(set_summary, "confidence_set_summary")

save_table(point %>% select(sample, all_of(keys), T0, theta_hat,
                            p_value_zero, reject_zero, full_set, empty_set,
                            disconnected, informative, ci_lower, ci_upper, span),
           "pointwise_confidence_sets_appendix")

################################################################################
# 5. Paired SCM/ASCM comparisons
################################################################################

paired_keys <- c("sample", "state", "year", "event_time", "confidence_level")
paired <- point %>%
  select(all_of(paired_keys), method, reject_zero, informative, span,
         disconnected, p_value_zero) %>%
  pivot_wider(names_from = method,
              values_from = c(reject_zero, informative, span, disconnected, p_value_zero),
              names_sep = "_") %>%
  rename(scm_reject = reject_zero_SCM, ascm_reject = `reject_zero_Ridge ASCM`,
         scm_info = informative_SCM, ascm_info = `informative_Ridge ASCM`,
         scm_span = span_SCM, ascm_span = `span_Ridge ASCM`,
         scm_disconnected = disconnected_SCM,
         ascm_disconnected = `disconnected_Ridge ASCM`) %>%
  mutate(both_informative = scm_info & ascm_info)
stopifnot(!anyNA(paired[c("scm_reject", "ascm_reject", "scm_info", "ascm_info")]))
report(paired %>% group_by(sample, confidence_level) %>%
         summarise(n_pairs = n(), both_reject = sum(scm_reject & ascm_reject),
                   scm_only = sum(scm_reject & !ascm_reject),
                   ascm_only = sum(!scm_reject & ascm_reject),
                   neither = sum(!scm_reject & !ascm_reject),
                   n_both_informative = sum(both_informative),
                   narrower_ascm = sum(both_informative & ascm_span < scm_span, na.rm = TRUE),
                   narrower_scm = sum(both_informative & scm_span < ascm_span, na.rm = TRUE),
                   equal_span = sum(both_informative & ascm_span == scm_span, na.rm = TRUE),
                   median_span_difference_ascm_minus_scm =
                     safe_med((ascm_span-scm_span)[both_informative]),
                   .groups = "drop"),
       "paired_estimator_comparison")
save_table(paired, "paired_estimator_state_years")

################################################################################
# 6. Grid extension (two North Dakota cases)
################################################################################
g <- as_tibble(read.csv(paths[["grid"]])) %>%
  mutate(method = label_method(method))
gc <- as_tibble(read.csv(paths[["grid_comparison"]])) %>%
  mutate(method = label_method(method))
stopifnot(nrow(gc) == 2L, !any(gc$grid_boundary))
report(gc, "north_dakota_grid_correction")
save_table(g, "north_dakota_p_value_grid")

################################################################################
# 7. Joint inference, separate null hypothesis across event times 0:10
################################################################################
stopifnot(nrow(j) == 72L, n_distinct(j$state) == 36L,
          !anyDuplicated(j[c("method", "state")]),
          !anyNA(j[c("method", "state", "p_value", "reject_05", "reject_10",
                     "completed", "T0", "T1", "min_p_value", "n_permutations")]),
          all(j$completed), all(j$T1 == 11L),
          all(j$n_permutations == j$T0+j$T1),
          all(abs(j$min_p_value - 1/j$n_permutations) < tol),
          all(j$p_value >= j$min_p_value - tol),
          all(j$p_value <= 1 + tol),
          all(j$reject_05 == (j$p_value <= .05 + 1e-12)),
          all(j$reject_10 == (j$p_value <= .10 + 1e-12)))
report(j %>% group_by(method) %>%
         summarise(n_states = n(), can_reject_05 = sum(can_reject_05),
                   can_reject_10 = sum(can_reject_10),
                   n_reject_05 = sum(reject_05), n_reject_10 = sum(reject_10),
                   .groups = "drop"),
       "joint_inference_summary")
report(j %>% filter(reject_10) %>%
         select(method, state, treatment_year, T0, T1, statistic, p_value,
                reject_05, reject_10) %>% arrange(method, p_value),
       "joint_significant_states")
save_table(j, "joint_state_results_appendix")
capacity <- point %>%
  filter(sample == "Extended (36)", confidence_level == .95) %>%
  distinct(method, state, pointwise_can_reject_05 = can_reject) %>%
  inner_join(j %>% select(method, state, can_reject_05), by = c("method", "state"))
stopifnot(nrow(capacity) == 72L)
report(capacity %>% group_by(method) %>%
         summarise(n_states = n(),
                   pointwise_can_reject_05 = sum(pointwise_can_reject_05),
                   joint_can_reject_05 = sum(can_reject_05),
                   .groups = "drop"), "pointwise_vs_joint_attainable_05")


joint_pairs <- j %>%
  select(method, state, reject_05, reject_10) %>%
  pivot_longer(starts_with("reject"), names_to = "level", values_to = "reject") %>%
  pivot_wider(names_from = method, values_from = reject) %>%
  rename(scm = SCM, ascm = `Ridge ASCM`)
report(joint_pairs %>% group_by(level) %>%
         summarise(both = sum(scm & ascm), scm_only = sum(scm & !ascm),
                   ascm_only = sum(!scm & ascm), neither = sum(!scm & !ascm),
                   .groups = "drop"), "joint_estimator_agreement")

################################################################################
# 8. Numerical reproducibility across computational environments
################################################################################
equal_num <- function(x, y) {
  (is.na(x) & is.na(y)) |
    (!is.na(x) & !is.na(y) &
       ((x == y) | (is.finite(x) & is.finite(y) & abs(x-y) < tol)))
}
bm <- read_point(paths[["baseline_mac"]]) %>% filter(method == "SCM")
bl <- read_point(paths[["baseline_lrz"]])
stopifnot(nrow(bm) == 714L, nrow(bl) == 714L,
          !anyDuplicated(bm[keys]), !anyDuplicated(bl[keys]))
bp <- inner_join(bm, bl, by = keys, suffix = c("_mac", "_lrz"))
stopifnot(nrow(bp) == 714L)
bp <- bp %>% mutate(p_diff = p_value_zero_lrz-p_value_zero_mac,
                    same_p = equal_num(p_value_zero_mac, p_value_zero_lrz),
                    same_lower = equal_num(ci_lower_mac, ci_lower_lrz),
                    same_upper = equal_num(ci_upper_mac, ci_upper_lrz),
                    same_reject = reject_zero_mac == reject_zero_lrz,
                    same_disconnected = disconnected_mac == disconnected_lrz)
report(bp %>% group_by(confidence_level) %>%
         summarise(n = n(), different_p_values = sum(!same_p),
                   different_lower = sum(!same_lower), different_upper = sum(!same_upper),
                   different_disconnected = sum(!same_disconnected),
                   different_rejections = sum(!same_reject),
                   max_abs_p_difference = max(abs(p_diff)), .groups = "drop"),
       "baseline_scm_platform_comparison")
save_table(bp %>% filter(!same_p | !same_lower | !same_upper | !same_reject),
           "baseline_scm_platform_differences")

jm <- read_joint(paths[["joint_mac"]])
stopifnot(nrow(jm) == 72L, !anyDuplicated(jm[c("method", "state")]),
          all(jm$completed))
jp <- inner_join(jm, j, by = c("method", "state"), suffix = c("_mac", "_lrz"))
stopifnot(nrow(jp) == 72L)
jp <- jp %>% mutate(p_diff = p_value_lrz-p_value_mac,
                    same_p = equal_num(p_value_mac, p_value_lrz),
                    same_statistic = equal_num(statistic_mac, statistic_lrz),
                    same_reject_05 = reject_05_mac == reject_05_lrz,
                    same_reject_10 = reject_10_mac == reject_10_lrz)
report(jp %>% group_by(method) %>%
         summarise(n_states = n(), different_p_values = sum(!same_p),
                   different_statistics = sum(!same_statistic),
                   different_rejections_05 = sum(!same_reject_05),
                   different_rejections_10 = sum(!same_reject_10),
                   max_abs_p_difference = max(abs(p_diff)),
                   mean_abs_p_difference = mean(abs(p_diff)), .groups = "drop"),
       "joint_platform_comparison")
save_table(jp %>% filter(!same_p | !same_statistic |
                           !same_reject_05 | !same_reject_10),
           "joint_platform_differences")

# Final pointwise results on common state-years (not a platform comparison).
be <- inner_join(b, e, by = keys, suffix = c("_baseline", "_extended"))
stopifnot(nrow(be) == nrow(b))
report(be %>% group_by(method, confidence_level) %>%
         summarise(n = n(), different_p =
                     sum(!equal_num(p_value_zero_baseline, p_value_zero_extended)),
                   different_lower = sum(!equal_num(ci_lower_baseline, ci_lower_extended)),
                   different_upper = sum(!equal_num(ci_upper_baseline, ci_upper_extended)),
                   different_rejections = sum(reject_zero_baseline != reject_zero_extended),
                   .groups = "drop"), "final_baseline_extended_comparison")

################################################################################
# 9. Pointwise rejection counts by event time (Figure 10)
################################################################################
p1 <- by_time %>% filter(sample == "Extended (36)") %>%
  mutate(level = paste0(round(100 * confidence_level), "% confidence level"),
         method = factor(method, levels = c("SCM", "Ridge ASCM"))) %>%
  ggplot(aes(event_time, n_reject, colour = method, linetype = method)) +
  geom_line(linewidth = .9) + geom_point(size = 2.4) +
  facet_wrap(~level, nrow = 1) +
  scale_colour_manual(values = c("SCM" = "#D55E00", "Ridge ASCM" = "#0072B2")) +
  scale_linetype_manual(values = c("SCM" = "dashed", "Ridge ASCM" = "dotdash")) +
  scale_x_continuous(breaks = 0:10) +
  scale_y_continuous(limits = c(0, 14), breaks = seq(0, 14, 2)) +
  labs(x = "Years since RTC adoption", y = "Number of states rejecting the null",
       colour = NULL, linetype = NULL) +
  theme_minimal(base_size = 13) +
  theme(panel.grid.major = element_line(colour = "grey90", linewidth = .4),
        panel.grid.minor = element_blank(),
        panel.border = element_rect(colour = "grey50", fill = NA, linewidth = .5),
        panel.spacing = grid::unit(1.2, "lines"),
        strip.background = element_blank(),
        strip.text = element_text(size = 13, face = "plain", colour = "black"),
        axis.title = element_text(size = 14),
        axis.text = element_text(size = 12, colour = "grey20"),
        legend.position = "bottom",
        legend.text = element_text(size = 13),
        legend.key.width = grid::unit(1.5, "cm"),
        plot.background = element_rect(fill = "white", colour = NA))

print(p1)

ggsave(file.path(OUT, "pointwise_rejections_by_event_time.pdf"),
       p1, width = 9, height = 4.6, bg = "white")

writeLines(c("Final input files:", paste(names(paths), paths, sep = ": "),
             "", capture.output(sessionInfo())),
           file.path(OUT, "analysis_provenance.txt"))

cat("\nSECTION 5.4 RESULTS SAVED TO: ", OUT, "\n", sep = "")
cat("All original inference outputs were left unchanged.\n")
