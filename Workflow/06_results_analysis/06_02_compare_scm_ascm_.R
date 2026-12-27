################################################################################
# 06_02_compare_scm_ascm.R
#
# Methodological comparison of conventional SCM and Ridge ASCM.
# Analysis period: 1977–2014
# Sample: 31 treated states with a complete ten-year evaluation horizon.
#
# Six estimator specifications (A–F): predictor-weight optimisation,
# auxiliary covariates and ridge augmentation.
# Pre-treatment outcome fit, donor weights, extrapolation and
# adoption-year-adjusted effect estimates (percentage points).
#
# Corresponds to Section 5.2 and Appendix A.3 of the master's thesis.
# Run from the project root after 03_02 and 04_02.
#
# Default: reproduce the complete comparison from the saved SCM and
# ASCM estimation objects. Set REUSE_EXISTING_RESULTS <- TRUE to run
# only the additional diagnostics using previously verified CSV files.
################################################################################

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
  library(tibble)
  library(ggplot2)
})

ROOT <- "."
REUSE_EXISTING_RESULTS <- FALSE
S <- file.path(ROOT, "Output/Synth/SCM_results/main_specification")
A <- file.path(ROOT, "Output/AugSynth/ASCM_results/main_specification")
OUT <- file.path(ROOT, "Output/Comparison/scm_ascm_1977_2014/section_5_2_final")
HORIZON <- 10L
START <- 1977L
END <- 2014L
EXPECTED_N <- 31L
WEIGHT_TOL <- 1e-4
set.seed(123)

save_csv <- function(x, name) readr::write_csv(x, file.path(OUT, name))

# Full estimator comparison (skipped only in reuse mode).
if (!REUSE_EXISTING_RESULTS) {
  suppressPackageStartupMessages({
    library(Synth)
    library(augsynth)
  })
  
  input_s <- file.path(S, "scm_results_complete.rds")
  input_a <- file.path(A, "ascm_results_complete.rds")
  if (!all(file.exists(c(input_s, input_a)))) {
    stop("Main-specification RDS files not found. Run from project root or adjust ROOT.")
  }
  dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
  scm <- readRDS(input_s)
  ascm <- readRDS(input_a)
  stopifnot(is.list(scm), is.list(ascm), !is.null(names(scm)), !is.null(names(ascm)),
            !anyDuplicated(names(scm)), !anyDuplicated(names(ascm)))
  eq <- function(x, y, tol = 1e-8)
    isTRUE(all.equal(x, y, tolerance = tol, check.attributes = FALSE))
  maxdiff <- function(x, y) {
    stopifnot(length(x) == length(y), length(x) > 0L)
    max(abs(as.numeric(x) - as.numeric(y)))
  }
  ok <- function(x) !is.null(x) && is.null(x$error) && is.data.frame(x$plot_df)
  scalar <- function(x) if (length(x) == 1L) as.numeric(x) else NA_real_
  
  ################################################################################
  # 1. Common sample, identical inputs and complete ten-year horizon
  ################################################################################
  covars <- c("police_per_100k_lag", "incarceration_per_100k_lag", "ethanol_pc14",
              "poverty_rate", "unemp_rate", "msa_share", "pcpi_real",
              "white_male_15_19", "white_male_20_39", "black_male_15_19",
              "black_male_20_39", "other_male_15_19", "other_male_20_39")
  cols <- c("state", "year", "outcome", covars)
  all_states <- sort(union(names(scm), names(ascm)))
  
  sample_check <- bind_rows(lapply(all_states, function(st) {
    x <- scm[[st]]; z <- ascm[[st]]
    base <- tibble(state = st, scm_success = ok(x), ascm_success = ok(z),
                   treatment_year_scm = scalar(x$treatment_year),
                   treatment_year_ascm = scalar(z$treatment_year),
                   horizon_scm = if (ok(x)) max(x$plot_df$year) - x$treatment_year else NA_real_,
                   horizon_ascm = if (ok(z)) max(z$plot_df$year) - z$treatment_year else NA_real_)
    if (!ok(x) || !ok(z)) return(mutate(base, eligible = FALSE, reason = "Missing/failed model"))
    ps <- x$panel_sc %>% select(all_of(cols)) %>% arrange(state, year)
    pa <- z$panel_ascm %>% select(all_of(cols)) %>% arrange(state, year)
    px <- arrange(x$plot_df, year); pz <- arrange(z$plot_df, year)
    same_t0 <- eq(x$treatment_year, z$treatment_year)
    same_years <- eq(px$year, pz$year)
    same_treated <- eq(px$treated, pz$treated)
    same_donors <- setequal(x$donor_states_balanced, z$donor_states_balanced)
    same_panel <- eq(as.data.frame(ps), as.data.frame(pa))
    full <- same_t0 && eq(px$year, seq.int(START, x$treatment_year + HORIZON)) &&
      max(px$year) <= END && same_years
    eligible <- full && same_treated && same_donors && same_panel
    mutate(base, same_t0 = same_t0, same_years = same_years,
           same_treated = same_treated, same_donors = same_donors,
           same_panel = same_panel, n_donors = length(x$donor_states_balanced),
           eligible = eligible,
           reason = if (eligible) "Included" else if (!full) "Incomplete/common horizon" else "Different input data")
  }))
  save_csv(sample_check, "sample_check.csv")
  states <- sample_check$state[sample_check$eligible]
  if (length(states) != EXPECTED_N) stop("Expected 31 common ten-year states; found ",
                                         length(states), ". Inspect sample_check.csv.")
  message("Common ten-year sample: ", length(states), " states.")
  
  ################################################################################
  # 2. Specifications A-F
  ################################################################################
  specifications <- tibble(
    specification = LETTERS[1:6],
    implementation = c("Synth", "augsynth", "augsynth", "augsynth", "augsynth", "Synth"),
    label = c("Conventional SCM", "Internal SCM", "Ridge ASCM",
              "Internal SCM without covariates", "Ridge ASCM without covariates",
              "SCM with fixed V"),
    covariates = c(TRUE, TRUE, TRUE, FALSE, FALSE, TRUE),
    optimized_V = c(TRUE, FALSE, FALSE, FALSE, FALSE, FALSE),
    ridge = c(FALSE, FALSE, TRUE, FALSE, TRUE, FALSE)
  )
  save_csv(specifications, "estimator_specifications.csv")
  
  # Fit F exactly as baseline Synth, except for the fixed equal predictor weights.
  # Synth internally scales predictors; custom.v bypasses outer V optimisation.
  fixed_v <- function(x) {
    pre <- x$pre_years
    special <- c(lapply(pre, function(y) list("outcome", y, "mean")),
                 list(list("police_per_100k_lag", x$police_lag_years, "mean"),
                      list("incarceration_per_100k_lag", x$incarceration_lag_years, "mean")),
                 lapply(covars[-c(1,2)], function(v) list(v, pre, "mean")))
    ids <- x$id_map
    dp <- Synth::dataprep(foo = as.data.frame(x$panel_sc), predictors = c(),
                          predictors.op = "mean", time.predictors.prior = pre, special.predictors = special,
                          dependent = "outcome", unit.variable = "state_id", time.variable = "year",
                          treatment.identifier = ids$state_id[ids$state == x$treat_state],
                          controls.identifier = ids$state_id[ids$state %in% x$donor_states_balanced],
                          time.optimize.ssr = pre, time.plot = x$plot_years)
    stopifnot(eq(as.numeric(dp$Y1plot), x$plot_df$treated))
    f <- Synth::synth(dp, custom.v = rep(1, nrow(dp$X0)), nested = FALSE, verbose = FALSE)
    as.numeric(dp$Y0plot %*% f$solution.w)
  }
  
  # The package stores the pre- and post-treatment outcome matrices in common
  # row order; the weight vectors align with the untreated rows, not the
  # sorted exported weight table.
  raw_path <- function(fit, w) {
    Y <- cbind(fit$data$X, fit$data$y)
    trt <- as.vector(fit$data$trt)
    stopifnot(nrow(Y) == length(trt), sum(trt == 1) == 1L,
              all(trt %in% 0:1), length(w) == sum(trt == 0), all(is.finite(w)))
    as.numeric(crossprod(as.numeric(w), Y[trt == 0, , drop = FALSE]))
  }
  same_fit_data <- function(f, ref) {
    eq(f$data$X, ref$data$X) && eq(f$data$y, ref$data$y) &&
      eq(as.vector(f$data$trt), as.vector(ref$data$trt)) &&
      identical(rownames(f$data$X), rownames(ref$data$X)) &&
      identical(rownames(f$data$y), rownames(ref$data$y))
  }
  make_path <- function(st, spec, t0, years, y, yhat) {
    stopifnot(length(y) == length(yhat), all(is.finite(y)), all(is.finite(yhat)),
              length(years) == length(y), sum(years == t0) == 1L)
    gap <- y - yhat
    pct <- ifelse(yhat > 0, 100 * gap / yhat, NA_real_)
    tibble(state = st, specification = spec, treatment_year = t0, year = years,
           event_time = years - t0, treated = y, synthetic = yhat, gap = gap,
           pct_gap = pct, effect_pp = ifelse(years >= t0, pct - pct[years == t0], NA_real_))
  }
  
  run_state <- function(st) {
    x <- scm[[st]]; z <- ascm[[st]]
    f <- z$fit; p <- z$plot_df
    years <- p$year; y <- p$treated; t0 <- z$treatment_year
    stopifnot(eq(years, seq.int(START, t0 + HORIZON)),
              eq(x$plot_df$year, years), !isTRUE(f$fixedeff),
              !is.null(f$data$Z), ncol(f$data$Z) == length(covars))
    # B = exact stored internal SCM underlying C.
    yB <- raw_path(f, f$synw)
    yC <- raw_path(f, f$weights)
    errC <- maxdiff(yC, p$synthetic)
    stopifnot(errC < 1e-6, maxdiff(y - as.numeric(predict(f, att = TRUE)), p$synthetic) < 1e-6,
              all(as.numeric(f$synw) >= -1e-5), abs(sum(f$synw) - 1) < 1e-5)
    
    # E = outcome-only ridge fit, D = its exact stored internal SCM.
    # Neither changes observation years, outcome values or donor availability.
    e <- augsynth::augsynth(outcome ~ treated, unit = state_id, time = year,
                            t_int = t0, data = as.data.frame(z$panel_ascm), progfunc = "Ridge",
                            scm = TRUE, fixedeff = FALSE, residualize = FALSE)
    stopifnot(same_fit_data(e, f), is.null(e$data$Z),
              all(as.numeric(e$synw) >= -1e-5), abs(sum(e$synw) - 1) < 1e-5)
    yD <- raw_path(e, e$synw)
    yE <- y - as.numeric(predict(e, att = TRUE))
    errE <- maxdiff(raw_path(e, e$weights), yE)
    stopifnot(errE < 1e-6)
    yF <- fixed_v(x)
    
    # A and C use the exact saved paths (not the rounded SCM weights).
    paths <- bind_rows(Map(function(k, path) make_path(st, k, t0, years, y, path),
                           LETTERS[1:6], list(x$plot_df$synthetic, yB, p$synthetic, yD, yE, yF)))
    fit <- paths %>% group_by(state, specification, treatment_year) %>%
      summarise(pre_rmspe = sqrt(mean(gap[event_time < 0]^2)),
                cvrmspe = pre_rmspe / mean(treated[event_time < 0]),
                effect_pp = effect_pp[event_time == HORIZON], .groups = "drop")
    stopifnot(all(is.finite(fit$cvrmspe)),
              eq(fit$cvrmspe[fit$specification == "A"], x$cvrmspe),
              eq(fit$cvrmspe[fit$specification == "C"], z$cvrmspe),
              eq(fit$effect_pp[fit$specification == "A"], x$effect_pct),
              eq(fit$effect_pp[fit$specification == "C"], z$effect_pct))
    
    # Resolve B/C donor IDs using the original named augmented weight vector.
    # Validate every row against original donor outcomes; do not assume the
    # alphabetical or sorted-by-weight export order.
    ids <- suppressWarnings(as.numeric(rownames(f$weights)))
    if (length(ids) != length(f$weights)) {
      ids <- suppressWarnings(as.numeric(names(f$weights)))
    }
    donors <- z$id_map$state[match(ids, z$id_map$state_id)]
    stopifnot(length(donors) == length(f$weights), !anyNA(donors), !anyDuplicated(donors),
              setequal(donors, z$donor_states_balanced), !anyDuplicated(x$weights$state),
              setequal(donors, x$weights$state), setequal(donors, z$weights$state))
    Y0 <- cbind(f$data$X, f$data$y)[as.vector(f$data$trt) == 0, , drop = FALSE]
    donor_paths <- t(vapply(ids, function(id) {
      q <- z$panel_ascm %>% filter(state_id == id) %>% arrange(year)
      stopifnot(eq(q$year, years))
      as.numeric(q$outcome)
    }, numeric(length(years))))
    stopifnot(maxdiff(Y0, donor_paths) < 1e-6)
    wA <- x$weights$w.weights[match(donors, x$weights$state)]
    wB <- as.numeric(f$synw)
    wC <- as.numeric(f$weights)
    stopifnot(all(is.finite(c(wA, wB, wC))),
              maxdiff(wC, z$weights$weight[match(donors, z$weights$state)]) < 1e-6)
    weights <- tibble(state = st, donor_state = donors, weight_A = as.numeric(wA),
                      weight_B = wB, weight_C = wC)
    validation <- tibble(state = st, reconstruction_error_C = errC,
                         reconstruction_error_E = errE, donor_order_verified = TRUE,
                         saved_fit_and_effect_verified = TRUE)
    list(paths = paths, fit = fit, weights = weights, validation = validation)
  }
  
  # Never silently lose a state in diagnostic estimations.
  results <- setNames(vector("list", length(states)), states)
  for (st in states) {
    message("Section 5.2: ", st, " (", match(st, states), "/", length(states), ")")
    results[[st]] <- tryCatch(run_state(st), error = function(e) list(error = conditionMessage(e)))
  }
  status <- tibble(state = states, error = vapply(results, function(r)
    if (is.null(r$error)) NA_character_ else r$error, character(1)))
  save_csv(status, "state_status.csv")
  if (any(!is.na(status$error))) {
    print(filter(status, !is.na(error)), n = Inf, width = Inf)
    stop("At least one diagnostic failed. Inspect state_status.csv; no incomplete aggregate is reported.")
  }
  paths <- bind_rows(lapply(results, function(r) r$paths))
  fit <- bind_rows(lapply(results, function(r) r$fit))
  weights <- bind_rows(lapply(results, function(r) r$weights))
  validation <- bind_rows(lapply(results, function(r) r$validation))
  save_csv(paths, "annual_trajectories_all_specifications.csv")
  save_csv(fit, "state_fit_and_effect_all_specifications.csv")
  save_csv(weights, "paired_donor_weights.csv")
  save_csv(validation, "validation.csv")
  
  ################################################################################
  # 3. Sections 5.2.1 and 5.2.2: Pre-treatment fit, predictor weighting
  ################################################################################
  comparison_six <- fit %>% select(state, specification, cvrmspe) %>%
    pivot_wider(names_from = specification, values_from = cvrmspe, names_prefix = "cvrmspe_") %>%
    arrange(state)
  stopifnot(nrow(comparison_six) == EXPECTED_N)
  aggregate_fit <- fit %>% group_by(specification) %>% summarise(
    n_states = n(), mean_cvrmspe = mean(cvrmspe), median_cvrmspe = median(cvrmspe),
    mean_excluding_ND = mean(cvrmspe[state != "north dakota"]), .groups = "drop") %>%
    left_join(specifications %>% select(specification, label), by = "specification") %>%
    select(specification, label, everything())
  fit_counts <- comparison_six %>% summarise(
    n_states = n(), C_better_than_A = sum(cvrmspe_C < cvrmspe_A),
    B_worse_than_A = sum(cvrmspe_B > cvrmspe_A),
    ridge_improves_with_covariates = sum(cvrmspe_C < cvrmspe_B),
    ridge_improves_without_covariates = sum(cvrmspe_E < cvrmspe_D),
    removing_covariates_improves_SCM = sum(cvrmspe_D < cvrmspe_B),
    removing_covariates_improves_ASCM = sum(cvrmspe_E < cvrmspe_C),
    optimized_V_improves_Synth = sum(cvrmspe_A < cvrmspe_F),
    # Strict inequalities match the thesis; quantify near-zero D/E changes too.
    outcome_only_ridge_improvement_at_most_1e_minus4 =
      sum(cvrmspe_D - cvrmspe_E > 0 & cvrmspe_D - cvrmspe_E <= 1e-4))
  save_csv(comparison_six, "appendix_state_specific_cvrmspe.csv")
  save_csv(aggregate_fit, "table_six_specifications_fit.csv")
  save_csv(fit_counts, "fit_improvement_counts.csv")
  
  ################################################################################
  # 4. Section 5.2.3: Donor weights and extrapolation
  ################################################################################
  weight_counts <- weights %>% pivot_longer(c(weight_A, weight_C),
                                            names_to = "method", values_to = "weight") %>%
    mutate(method = recode(method, weight_A = "SCM", weight_C = "Ridge ASCM")) %>%
    group_by(state, method) %>% summarise(n_donors = n(),
                                          n_nonzero = sum(abs(weight) > WEIGHT_TOL), n_negative = sum(weight < -WEIGHT_TOL),
                                          sum_weights = sum(weight), .groups = "drop")
  weight_distribution <- weight_counts %>% group_by(method) %>% summarise(
    n_states = n(), mean_nonzero = mean(n_nonzero), median_nonzero = median(n_nonzero),
    states_with_negative_weights = sum(n_negative > 0), median_negative = median(n_negative),
    .groups = "drop")
  weight_distances <- weights %>% group_by(state) %>% summarise(n_donors = n(),
                                                                distance_AC = sqrt(mean((weight_A - weight_C)^2)),
                                                                distance_BC = sqrt(mean((weight_B - weight_C)^2)), .groups = "drop") %>%
    left_join(comparison_six %>% select(state, cvrmspe_A, cvrmspe_B, cvrmspe_C), by = "state") %>%
    mutate(fit_improvement = cvrmspe_B - cvrmspe_C, ridge_improves_fit = fit_improvement > 0)
  aggregate_distances <- weight_distances %>%
    pivot_longer(c(distance_AC, distance_BC), names_to = "comparison", values_to = "distance") %>%
    group_by(comparison) %>% summarise(n_states = n(), mean = mean(distance),
                                       median = median(distance), minimum = min(distance), maximum = max(distance), .groups = "drop")
  distance_fit_groups <- weight_distances %>% group_by(ridge_improves_fit) %>%
    summarise(n_states = n(), mean_distance = mean(distance_BC), median_distance = median(distance_BC),
              .groups = "drop")
  save_csv(weight_counts, "state_donor_weight_counts.csv")
  save_csv(weight_distribution, "table_donor_weight_comparison.csv")
  save_csv(weight_distances, "appendix_state_weight_distances.csv")
  save_csv(aggregate_distances, "table_donor_weight_distance.csv")
  save_csv(distance_fit_groups, "weight_distance_fit_groups.csv")
  save_csv(arrange(weight_distances, desc(distance_BC)), "largest_ridge_adjustments.csv")
  
  ################################################################################
  # 5. Section 5.2.4: Treatment effects, constant sample of 31 states
  ################################################################################
  main_paths <- paths %>% filter(specification %in% c("A", "C")) %>%
    mutate(method = recode(specification, A = "SCM", C = "Ridge ASCM"))
  post <- main_paths %>% filter(event_time >= 0)
  stopifnot(all(is.finite(post$effect_pp)),
            all(count(post, method, event_time)$n == EXPECTED_N))
  annual <- post %>% group_by(method, event_time) %>%
    summarise(n_states = n(), mean_effect_pp = mean(effect_pp),
              median_effect_pp = median(effect_pp), .groups = "drop")
  effects <- fit %>% filter(specification %in% c("A", "C")) %>%
    select(state, treatment_year, specification, cvrmspe, effect_pp) %>%
    pivot_wider(names_from = specification, values_from = c(cvrmspe, effect_pp)) %>%
    mutate(difference_C_minus_A = effect_pp_C - effect_pp_A,
           abs_difference = abs(difference_C_minus_A),
           same_sign = sign(effect_pp_A) == sign(effect_pp_C)) %>% arrange(state)
  effect_table <- post %>% filter(event_time == HORIZON) %>% group_by(method) %>%
    summarise(n_states = n(), mean_effect_pp = mean(effect_pp), median_effect_pp = median(effect_pp),
              positive = sum(effect_pp > 0), negative = sum(effect_pp < 0), zero = sum(effect_pp == 0),
              .groups = "drop")
  effect_agreement <- effects %>% summarise(
    n_states = n(), mean_A = mean(effect_pp_A), mean_C = mean(effect_pp_C),
    mean_A_minus_C_pp = mean_A - mean_C,
    relative_reduction_percent = 100 * (mean_A - mean_C) / mean_A,
    same_sign = sum(same_sign),
    different_sign = n_states - same_sign,
    both_positive = sum(effect_pp_A > 0 & effect_pp_C > 0),
    both_negative = sum(effect_pp_A < 0 & effect_pp_C < 0),
    pearson_correlation = cor(effect_pp_A, effect_pp_C),
    median_absolute_difference_pp = median(abs_difference),
    mean_absolute_difference_pp = mean(abs_difference))
  annual_wide <- annual %>% select(method, event_time, mean_effect_pp) %>%
    pivot_wider(names_from = method, values_from = mean_effect_pp) %>%
    mutate(SCM_minus_ASCM_pp = SCM - `Ridge ASCM`)
  save_csv(main_paths, "annual_trajectories.csv")
  save_csv(annual, "annual_aggregate_effects.csv")
  save_csv(annual_wide, "annual_effect_comparison.csv")
  save_csv(effect_table, "table_aggregate_effect_comparison.csv")
  save_csv(effect_agreement, "effect_agreement.csv")
  save_csv(effects, "appendix_state_treatment_effects.csv")
  
  p <- ggplot(annual, aes(event_time, mean_effect_pp, colour = method)) +
    geom_hline(yintercept = 0, colour = "grey70") + geom_line(linewidth = .8) +
    geom_point(size = 1.5) + scale_x_continuous(breaks = 0:10) +
    scale_colour_discrete(breaks = c("SCM", "Ridge ASCM")) +
    labs(x = "Years since RTC adoption", y = "Mean adoption-year-adjusted effect (pp)",
         colour = NULL) +
    theme_classic() + theme(legend.position = "bottom")
  ggsave(file.path(OUT, "annual_aggregate_effects.pdf"), p, width = 7, height = 4.5)
  
  cases <- c("north dakota", "maine", "mississippi", "pennsylvania")
  stopifnot(all(cases %in% states))
  selected <- effects %>% filter(state %in% cases) %>%
    arrange(match(state, cases)) %>% select(state, treatment_year, cvrmspe_A, cvrmspe_C, effect_pp_A, effect_pp_C)
  save_csv(selected, "table_selected_state_comparison.csv")
  pcase <- main_paths %>% filter(state %in% cases)
  pcase <- bind_rows(
    pcase %>% filter(method == "SCM") %>% transmute(state, year, treatment_year, series = "Observed", value = treated),
    pcase %>% transmute(state, year, treatment_year, series = method, value = synthetic)) %>%
    mutate(state = factor(state, levels = sort(cases),
                          labels = tools::toTitleCase(sort(cases))),
           series = factor(series, levels = c("Observed", "SCM", "Ridge ASCM")))
  vlines <- distinct(pcase, state, treatment_year)
  p <- ggplot(pcase, aes(year, value, colour = series, linetype = series)) +
    geom_line(linewidth = .65) +
    geom_vline(data = vlines, aes(xintercept = treatment_year), inherit.aes = FALSE, linetype = 3) +
    facet_wrap(~state, scales = "free_y") +
    labs(x = "Year", y = "Violent crimes per 100,000 inhabitants", colour = NULL, linetype = NULL) +
    theme_classic() + theme(legend.position = "bottom")
  ggsave(file.path(OUT, "selected_state_trajectories.pdf"), p, width = 8, height = 6)
  
  ################################################################################
  # 6. Full-precision audit and concise console/text report for chapter 5.2
  ################################################################################
  # Compare newly generated statistics with the values previously verified in
  # the thesis workflow. These reference values are NOT used to calculate results.
  reference <- tibble(specification = LETTERS[1:6],
                      reference_mean = c(.185575, .268584, .157768, .175143, .057847, .258497),
                      reference_median = c(.086293, .134383, .132447, .080044, .047770, .128509),
                      reference_mean_excluding_ND = c(.123648, .203221, .154419, .112868, .052561, .192507))
  audit <- aggregate_fit %>% left_join(reference, by = "specification") %>%
    mutate(mean_diff = mean_cvrmspe - reference_mean,
           median_diff = median_cvrmspe - reference_median,
           mean_excluding_ND_diff = mean_excluding_ND - reference_mean_excluding_ND,
           matches_previous_run = abs(mean_diff) < 5e-6 & abs(median_diff) < 5e-6 &
             abs(mean_excluding_ND_diff) < 5e-6)
  save_csv(audit, "reproducibility_check.csv")
  if (any(!audit$matches_previous_run)) warning("Some CVRMSPE values differ from the previously verified run; see reproducibility_check.csv.")
  
  report <- capture.output({
    options(pillar.sigfig = 8)
    show <- function(label, data) {
      cat("\n--- ", label, " ---\n", sep = "")
      print(data, n = Inf, width = Inf)
    }
    cat("SECTION 5.2: SCM AND RIDGE ASCM (1977-2014)\n")
    cat("Synth:", as.character(packageVersion("Synth")), "(reference 1.1.9)\n")
    cat("augsynth:", as.character(packageVersion("augsynth")), "(reference 0.2.0)\n")
    cat("Fixed sample:", length(states), "states with ten post-treatment years.\n")
    cat("Effect unit: percentage points of the adoption-year-adjusted percentage gap.\n")
    cat("A/C weight distances are approximate, using exported rounded Synth weights.\n")
    show("Sample and exclusions", sample_check %>% select(state, horizon_scm, horizon_ascm, eligible, reason))
    show("5.2.1-5.2.2: Specifications", specifications)
    show("Aggregate pre-treatment fit", aggregate_fit)
    show("Fit improvement counts", fit_counts)
    show("State-specific CVRMSPE (Appendix)", comparison_six)
    show("5.2.3: Donor weight distribution", weight_distribution)
    show("Root mean square weight distances", aggregate_distances)
    show("State-specific weight distances (Appendix)", weight_distances)
    show("Largest ridge adjustments", weight_distances %>% arrange(desc(distance_BC)) %>% slice_head(n = 10))
    show("Weight distance by fit improvement C vs B", distance_fit_groups)
    show("5.2.4: Annual effects", annual_wide)
    show("Ten-year effect table", effect_table)
    show("State-level agreement and effect differences", effect_agreement)
    show("State-specific ten-year effects", effects)
    show("Selected state comparisons", selected)
    show("Reconstruction and alignment checks", validation)
    show("Comparison with previously verified CVRMSPE", audit)
    cat("\n--- SESSION INFO ---\n")
    print(sessionInfo())
  })
  writeLines(report, file.path(OUT, "section_5_2_summary.txt"))
  cat(paste(report, collapse = "\n"), "\n")
  cat("\nDone. Output directory: ", normalizePath(OUT), "\n", sep = "")
}

################################################################################
# 7. Additional Section 5.2 diagnostics: empirical value of ridge augmentation
#
# Reuses the verified six-specification outcomes and aligned A/B/C weights.
# No refitting here, regardless of REUSE_EXISTING_RESULTS.
# Only new, separately named outputs are written; original tables remain intact
# in reuse mode. All improvements refer to in-sample pre-treatment fit.
################################################################################

required <- c("appendix_state_specific_cvrmspe.csv",
              "state_fit_and_effect_all_specifications.csv",
              "paired_donor_weights.csv", "sample_check.csv",
              "validation.csv", "reproducibility_check.csv",
              "estimator_specifications.csv")
missing <- required[!file.exists(file.path(OUT, required))]
if (length(missing)) {
  stop("Missing saved Section 5.2 files: ", paste(missing, collapse = ", "),
       ". Set REUSE_EXISTING_RESULTS <- FALSE for a full run.")
}
read_saved <- function(name) readr::read_csv(file.path(OUT, name),
                                             show_col_types = FALSE)
sf <- read_saved("appendix_state_specific_cvrmspe.csv")
sf_long <- read_saved("state_fit_and_effect_all_specifications.csv")
sw <- read_saved("paired_donor_weights.csv")
ss <- read_saved("sample_check.csv")
sv <- read_saved("validation.csv")
saudit <- read_saved("reproducibility_check.csv")
s_specs <- read_saved("estimator_specifications.csv")

# Validate consistency of the already verified exports. This is not a new
# comparison against the original RDS files in reuse mode.
stopifnot(nrow(sf) == EXPECTED_N, !anyDuplicated(sf$state),
          setequal(sf$state, ss$state[ss$eligible %in% TRUE]),
          nrow(sv) == EXPECTED_N, !anyDuplicated(sv$state),
          setequal(sv$state, sf$state),
          all(sv$donor_order_verified %in% TRUE),
          all(sv$saved_fit_and_effect_verified %in% TRUE),
          all(is.finite(sv$reconstruction_error_C)),
          all(is.finite(sv$reconstruction_error_E)),
          all(sv$reconstruction_error_C < 1e-6),
          all(sv$reconstruction_error_E < 1e-6),
          nrow(saudit) == 6L, setequal(saudit$specification, LETTERS[1:6]),
          !anyDuplicated(saudit$specification),
          all(saudit$matches_previous_run %in% TRUE),
          nrow(s_specs) == 6L,
          setequal(s_specs$specification, LETTERS[1:6]),
          !anyDuplicated(s_specs$specification),
          nrow(sf_long) == 6L * EXPECTED_N,
          !anyDuplicated(sf_long[c("state", "specification")]),
          setequal(sf_long$state, sf$state),
          setequal(sf_long$specification, LETTERS[1:6]),
          all(is.finite(sf_long$cvrmspe)), all(sf_long$cvrmspe >= 0),
          all(is.finite(sf_long$pre_rmspe)), all(sf_long$pre_rmspe >= 0))
stopifnot(identical(s_specs$ridge[match(LETTERS[1:6], s_specs$specification)],
                    c(FALSE, FALSE, TRUE, FALSE, TRUE, FALSE)),
          identical(s_specs$covariates[match(LETTERS[1:6], s_specs$specification)],
                    c(TRUE, TRUE, TRUE, FALSE, FALSE, TRUE)))

for (k in LETTERS[1:6]) {
  q <- sf_long[sf_long$specification == k, ]
  v <- sf[[paste0("cvrmspe_", k)]]
  stopifnot(length(v) == EXPECTED_N,
            all(is.finite(v)), all(v >= 0),
            isTRUE(all.equal(v, q$cvrmspe[match(sf$state, q$state)],
                             tolerance = 1e-10)),
            abs(mean(v) - saudit$reference_mean[match(k, saudit$specification)]) < 5e-6)
}

# 7.1 State-specific absolute and relative fit improvement.
# A -> C is a joint comparison of the two main estimators, not an isolated
# ridge effect. B -> C and D -> E are within-augsynth ridge comparisons.
# F -> A isolates the change from fixed to optimised V within Synth.
# B -> D and C -> E describe removing the auxiliary covariates.
contrasts <- tibble(
  contrast = c("A_C", "B_C", "D_E", "F_A", "B_D", "C_E"),
  from = c("A", "B", "D", "F", "B", "C"),
  to = c("C", "C", "E", "A", "D", "E"),
  comparison_label = c("A to C: main estimators", "B to C: ridge, with covariates",
                       "D to E: ridge, outcome only", "F to A: optimized V",
                       "B to D: remove covariates (SCM)",
                       "C to E: remove covariates (ridge)")
)
FIT_TOL <- 1e-4 # descriptive near-zero absolute CVRMSPE change, not a significance threshold
nd <- "north dakota"
stopifnot(nd %in% sf$state)
spec_lookup <- function(k) sf_long[sf_long$specification == k, ][
  match(sf$state, sf_long$state[sf_long$specification == k]), , drop = FALSE]

improvements <- bind_rows(lapply(seq_len(nrow(contrasts)), function(i) {
  a <- spec_lookup(contrasts$from[i])
  b <- spec_lookup(contrasts$to[i])
  stopifnot(identical(a$state, b$state),
            identical(a$state, sf$state),
            all(a$treatment_year == b$treatment_year))
  delta <- a$cvrmspe - b$cvrmspe
  tibble(state = a$state, treatment_year = a$treatment_year,
         contrast = contrasts$contrast[i],
         comparison_label = contrasts$comparison_label[i],
         from = contrasts$from[i], to = contrasts$to[i],
         initial_cvrmspe = a$cvrmspe, new_cvrmspe = b$cvrmspe,
         absolute_improvement = delta,
         relative_improvement_pct = ifelse(a$cvrmspe > 0, 100 * delta / a$cvrmspe, NA_real_),
         initial_rmspe = a$pre_rmspe, new_rmspe = b$pre_rmspe,
         rmspe_improvement = a$pre_rmspe - b$pre_rmspe,
         initial_effect_pp = a$effect_pp, new_effect_pp = b$effect_pp,
         effect_change_pp = b$effect_pp - a$effect_pp,
         improved = delta > 0,
         near_zero_change = abs(delta) <= FIT_TOL)
}))
stopifnot(nrow(improvements) == 6L * EXPECTED_N,
          !anyDuplicated(improvements[c("state", "contrast")]))
save_csv(improvements, "ridge_fit_improvement_by_state.csv")

subset_improvements <- bind_rows(
  mutate(improvements, sample = "All 31 states"),
  mutate(filter(improvements, state != nd), sample = "Excluding North Dakota"))
safe_median <- function(x) if (any(is.finite(x))) median(x[is.finite(x)]) else NA_real_
safe_mean <- function(x) if (any(is.finite(x))) mean(x[is.finite(x)]) else NA_real_
safe_spearman <- function(x, y) {
  ok <- is.finite(x) & is.finite(y)
  if (sum(ok) < 3L || length(unique(x[ok])) < 2L || length(unique(y[ok])) < 2L)
    return(NA_real_)
  cor(x[ok], y[ok], method = "spearman")
}
improvement_summary <- subset_improvements %>%
  group_by(contrast, comparison_label, sample) %>% summarise(
    n_states = n(),
    n_improved = sum(absolute_improvement > 0),
    n_worsened = sum(absolute_improvement < 0),
    n_unchanged = sum(absolute_improvement == 0),
    n_improved_above_tolerance = sum(absolute_improvement > FIT_TOL),
    n_positive_near_zero = sum(absolute_improvement > 0 & absolute_improvement <= FIT_TOL),
    mean_initial = mean(initial_cvrmspe), mean_new = mean(new_cvrmspe),
    median_initial = median(initial_cvrmspe), median_new = median(new_cvrmspe),
    reduction_of_mean_pct = ifelse(mean_initial > 0, 100 * (mean_initial - mean_new) / mean_initial, NA_real_),
    mean_state_relative_improvement_pct = safe_mean(relative_improvement_pct),
    median_state_relative_improvement_pct = safe_median(relative_improvement_pct),
    median_absolute_improvement = median(absolute_improvement),
    .groups = "drop")
save_csv(improvement_summary, "ridge_fit_improvement_summary.csv")

# Descriptive association only: initial fit enters both improvement measures,
# so these coefficients are mathematically coupled, not independent evidence
# of a causal or predictive relationship.
fit_association <- subset_improvements %>%
  filter(contrast %in% c("A_C", "B_C", "D_E")) %>%
  group_by(contrast, comparison_label, sample) %>% summarise(
    n_states = n(),
    n_relative_valid = sum(is.finite(relative_improvement_pct)),
    spearman_initial_vs_relative = safe_spearman(initial_cvrmspe, relative_improvement_pct),
    spearman_initial_vs_absolute = safe_spearman(initial_cvrmspe, absolute_improvement),
    .groups = "drop")
save_csv(fit_association, "ridge_initial_fit_association.csv")

# 7.2 State-specific CVRMSPE comparisons (Figure 4).
plot_contrasts <- c("A_C", "B_C", "D_E")

ridge_plot_data <- improvements %>%
  filter(contrast %in% plot_contrasts) %>%
  mutate(
    panel = factor(contrast, levels = plot_contrasts,
                   labels = c("A vs. C: Main estimators",
                              "B vs. C: With covariates",
                              "D vs. E: Without covariates")),
    result = case_when(
      absolute_improvement > FIT_TOL ~ "Improved fit",
      absolute_improvement < -FIT_TOL ~ "Poorer fit",
      TRUE ~ "Negligible change"
    ),
    result = factor(result, levels = c("Improved fit", "Negligible change",
                                       "Poorer fit"))
  )

pal <- c("Improved fit" = "#24756D",
         "Negligible change" = "#777777",
         "Poorer fit" = "#A55530")

p_pair <- ggplot(ridge_plot_data,
                 aes(initial_cvrmspe, new_cvrmspe, colour = result)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed",
              colour = "grey50", linewidth = 0.5) +
  geom_point(size = 2.2, alpha = 0.85) +
  facet_wrap(~panel, ncol = 1) +
  scale_colour_manual(values = pal, drop = FALSE) +
  labs(x = "CVRMSPE (first specification)",
       y = "CVRMSPE (second specification)", colour = NULL) +
  theme_classic(base_size = 12) +
  theme(legend.position = "bottom",
        strip.text = element_text(size = 12, face = "plain"),
        panel.spacing = grid::unit(0.7, "lines"),
        aspect.ratio = 0.4,
        plot.margin = margin(5, 10, 5, 5))

# Use identical axis limits and breaks, retaining every observation.
fit_range <- range(c(ridge_plot_data$initial_cvrmspe,
                     ridge_plot_data$new_cvrmspe))
if (all(fit_range > 0)) {
  fit_breaks <- c(0.01, 0.03, 0.10, 0.30, 1, 3)
  fit_limits <- range(c(fit_range, fit_breaks))
  p_pair <- p_pair +
    scale_x_log10(limits = fit_limits, breaks = fit_breaks,
                  labels = function(x) sprintf("%.2f", x)) +
    scale_y_log10(limits = fit_limits, breaks = fit_breaks,
                  labels = function(x) sprintf("%.2f", x))
} else {
  p_pair <- p_pair +
    scale_x_continuous(limits = fit_range) +
    scale_y_continuous(limits = fit_range)
}

ggsave(file.path(OUT, "ridge_paired_fit_scatter.pdf"),
       p_pair, width = 7, height = 8, units = "in", bg = "white")

# 7.3 Extrapolation: continuous weight mass, not just counts.
# A uses rounded exported Synth weights, so its values are approximate.
# B/C are the original aligned weights underlying the augmented fit.
stopifnot(setequal(sw$state, sf$state),
          !anyDuplicated(sw[c("state", "donor_state")]), !anyNA(sw$donor_state),
          all(is.finite(as.matrix(sw[c("weight_A", "weight_B", "weight_C")]))))
pool_sizes <- sw %>% count(state, name = "saved_donors")
pool_check <- pool_sizes %>% left_join(
  ss %>% filter(eligible %in% TRUE) %>% select(state, n_donors), by = "state")
stopifnot(all(pool_check$saved_donors == pool_check$n_donors))
wm <- sw %>% pivot_longer(c(weight_A, weight_B, weight_C),
                          names_to = "specification", values_to = "weight") %>%
  mutate(specification = sub("weight_", "", specification)) %>%
  group_by(state, specification) %>% summarise(
    net_weight = sum(weight),
    l1_weight = sum(abs(weight)),
    negative_mass = sum(pmax(-weight, 0)),
    positive_mass = sum(pmax(weight, 0)),
    max_absolute_weight = max(abs(weight)),
    n_negative_above_tolerance = sum(weight < -WEIGHT_TOL),
    .groups = "drop") %>%
  mutate(net_weight_deviation = abs(net_weight - 1),
         precision_note = if_else(specification == "A", "Rounded exported weights", "Stored fit weights"))
stopifnot(nrow(wm) == 3L * EXPECTED_N,
          all(abs(wm$l1_weight - wm$net_weight - 2 * wm$negative_mass) < 1e-9))
save_csv(wm, "ridge_weight_mass_by_state.csv")
weight_mass_summary <- wm %>% group_by(specification, precision_note) %>% summarise(
  n_states = n(), mean_l1 = mean(l1_weight), median_l1 = median(l1_weight),
  mean_negative_mass = mean(negative_mass), median_negative_mass = median(negative_mass),
  max_negative_mass = max(negative_mass),
  max_net_weight_deviation = max(net_weight_deviation), .groups = "drop")
save_csv(weight_mass_summary, "ridge_weight_mass_summary.csv")

# D/E weight vectors were not saved by the original workflow. Do not infer
# their weight mass from fitted paths; this diagnostic compares A/B/C only.
wm_wide <- wm %>% select(state, specification, l1_weight, negative_mass, net_weight) %>%
  pivot_wider(names_from = specification, values_from = c(l1_weight, negative_mass, net_weight))
tradeoff <- improvements %>% filter(contrast == "B_C") %>%
  left_join(wm_wide, by = "state") %>%
  mutate(l1_change_B_to_C = l1_weight_C - l1_weight_B,
         negative_mass_change_B_to_C = negative_mass_C - negative_mass_B)
stopifnot(nrow(tradeoff) == EXPECTED_N, all(is.finite(tradeoff$negative_mass_C)))
save_csv(tradeoff, "ridge_fit_extrapolation_tradeoff.csv")
# 7.4 Additional report. Keep the original chapter summary intact in reuse mode.
extra_report <- capture.output({
  show_extra <- function(title, x) {
    cat("\n--- ", title, " ---\n", sep = "")
    print(as_tibble(x), n = Inf, width = Inf)
  }
  cat("SECTION 5.2: ADDITIONAL RIDGE FIT AND EXTRAPOLATION DIAGNOSTICS\n")
  cat("Mode: ", if (REUSE_EXISTING_RESULTS) "Reuse verified CSVs" else "Full original workflow plus diagnostics", "\n", sep = "")
  cat("No new fitting in this diagnostic section. CVRMSPE is normalized in-sample RMSPE, not cross-validation error.\n")
  cat("A to C compares main estimators; B to C and D to E compare ridge augmentation within augsynth.\n")
  cat("Positive changes mean improved fit. Near-zero absolute CVRMSPE changes: <= ", FIT_TOL, ".\n", sep = "")
  cat("Associations are descriptive and mathematically coupled to initial fit.\n")
  cat("Weight mass uses A (rounded), B and C only; D/E weights were not exported.\n")
  cat("Better in-sample fit does not establish improved out-of-sample prediction or causal validity.\n")
  show_extra("FIT IMPROVEMENT SUMMARY", improvement_summary)
  show_extra("INITIAL FIT ASSOCIATION", fit_association)
  show_extra("STATES WHERE MAIN RIDGE ASCM IMPROVES ON CONVENTIONAL SCM",
             improvements %>% filter(contrast == "A_C", improved) %>%
               arrange(desc(relative_improvement_pct)) %>%
               select(state, initial_cvrmspe, new_cvrmspe, relative_improvement_pct))
  show_extra("WEIGHT MASS SUMMARY", weight_mass_summary)
  show_extra("RIDGE FIT AND EXTRAPOLATION BY STATE", tradeoff %>%
               select(state, initial_cvrmspe, new_cvrmspe, absolute_improvement,
                      relative_improvement_pct, negative_mass_C, l1_weight_C) %>%
               arrange(desc(absolute_improvement)))
  cat("\n--- INPUT HASHES (CURRENT CSV EXPORTS) ---\n")
  print(tools::md5sum(file.path(OUT, required)))
  cat("\n--- SESSION INFO ---\n")
  print(sessionInfo())
  cat("\nADDITIONAL RESULTS SAVED TO: ", normalizePath(OUT), "\n", sep = "")
})
writeLines(extra_report, file.path(OUT, "ridge_diagnostics_summary.txt"))
cat(paste(extra_report, collapse = "\n"), "\n")
