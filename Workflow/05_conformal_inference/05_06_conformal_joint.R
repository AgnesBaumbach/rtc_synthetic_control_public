################################################################################
# 05_06_conformal_joint.R
# Joint zero-effect test using CWZ circular moving-block permutations.
# Extended RTC analysis; event times 0:10 (11 annual observations).
# Uses original SCM and Ridge ASCM estimators; no pointwise files are modified.
################################################################################


suppressPackageStartupMessages({
    library(dplyr)
    library(tibble)
})

analysis_name <- "extended_2024"
event_times <- 0:10
alpha_levels <- c(0.10, 0.05)
methods <- c("scm", "ascm")
expected_n_states <- 36L

# Run from the project root.
workflow_dir <- file.path("Workflow", "05_conformal_inference")
estimator_path <- file.path(workflow_dir, "05_02_conformal_estimators.R")
scm_path <- file.path("Output", "Synth", "SCM_results", analysis_name,
                      "scm_results_complete.rds")
ascm_path <- file.path("Output", "AugSynth", "ASCM_results", analysis_name,
                       "ascm_results_complete.rds")
required_paths <- c(estimator_path, scm_path, ascm_path)
if (!all(file.exists(required_paths))) {
    stop("Missing input(s): ", paste(required_paths[!file.exists(required_paths)],
                                      collapse = ", "),
         "\nRun this script from the rtc_synthetic_control project root.")
}
source(estimator_path)
stopifnot(is.function(sc_synth), is.function(sc_augsynth))

results <- list(scm = readRDS(scm_path), ascm = readRDS(ascm_path))

successful <- function(x) {
    !is.null(x) && is.null(x$error) && !is.null(x$plot_df)
}

common_states <- sort(intersect(names(results$scm), names(results$ascm)))
common_states <- common_states[vapply(common_states, function(st) {
    successful(results$scm[[st]]) && successful(results$ascm[[st]])
}, logical(1))]

eligible <- function(r) {
    all((r$treatment_year + event_times) %in% r$plot_years)
}
states <- common_states[vapply(common_states, function(st) {
    eligible(results$scm[[st]]) && eligible(results$ascm[[st]])
}, logical(1))]

if (length(states) != expected_n_states) {
    stop("Expected ", expected_n_states, " common states with event times 0:10; found ",
         length(states), ". Check the estimation inputs before continuing.")
}

# Match the original comparison sample before any computation.
for (st in states) {
    a <- results$scm[[st]]
    b <- results$ascm[[st]]
    stopifnot(isTRUE(all.equal(a$treatment_year, b$treatment_year)),
              identical(as.integer(a$pre_years), as.integer(b$pre_years)),
              identical(as.integer(a$plot_years), as.integer(b$plot_years)),
              setequal(a$donor_states_balanced, b$donor_states_balanced))
    for (r in list(a, b)) {
        fy <- c(as.integer(r$pre_years),
                as.integer(r$treatment_year + event_times))
        stopifnot(!anyDuplicated(fy), all(diff(fy) == 1L),
                  all(fy %in% r$plot_years),
                  max(r$pre_years) == r$treatment_year - 1L)
    }
}

# Separate output directory, never share the pointwise checkpoint.
out_dir <- file.path("Output", "Conformal", "joint", analysis_name)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
checkpoint_path <- file.path(out_dir, "joint_checkpoint.rds")

# Strict resume checks. Change version when changing this algorithm.
settings <- list(
    algorithm_version = "CWZ_joint_circular_S1_v1",
    analysis_name = analysis_name,
    event_times = event_times,
    alpha_levels = alpha_levels,
    methods = methods,
    states = states,
    input_hashes = setNames(unname(tools::md5sum(required_paths)), required_paths),
    R_version = as.character(getRversion()),
    synth_version = as.character(packageVersion("Synth")),
    augsynth_version = as.character(packageVersion("augsynth"))
)

atomic_rds <- function(x, path) {
    tmp <- paste0(path, ".tmp")
    saveRDS(x, tmp)
    if (!file.rename(tmp, path)) stop("Cannot replace checkpoint: ", path)
}

if (file.exists(checkpoint_path)) {
    cp <- readRDS(checkpoint_path)
    if (!identical(cp$settings, settings)) {
        stop("Joint checkpoint settings differ. Do not mix runs. Archive the joint ",
             "output directory before starting a changed analysis.")
    }
} else {
    cp <- list(settings = settings,
               results = setNames(vector("list", length(methods)), methods))
}

# CWZ S_1: sum of absolute residuals in the tested block / sqrt(T1).
# The observed ordering is the identity shift (shift = 0).
# Exactly T circular shifts. One refit under H0, not one refit per shift.
moving_block_test <- function(u, T1) {
    T <- length(u)
    stopifnot(T1 >= 1L, T1 < T, all(is.finite(u)))
    post_idx <- seq.int(T - T1 + 1L, T)
    shifts <- 0:(T - 1L)
    stats <- vapply(shifts, function(j) {
        idx <- ((post_idx - 1L + j) %% T) + 1L
        sum(abs(u[idx])) / sqrt(T1)
    }, numeric(1))

    observed <- stats[1L]
    # Count numerical ties conservatively.
    tol <- 64 * .Machine$double.eps * max(1, max(abs(stats)))
    n_ge <- sum(stats >= observed - tol)
    stopifnot(n_ge >= 1L, n_ge <= T)

    list(statistic = observed, permutation_statistics = stats,
         shifts = shifts, n_ge = n_ge,
         n_permutations = T, p_value = n_ge / T,
         min_p_value = 1 / T)
}

# Basic test of the permutation calculation:
# with one test year the circular result must equal the pointwise rank p-value.
u_test <- c(1, -3, 2, 4)
stopifnot(isTRUE(all.equal(
    moving_block_test(u_test, 1L)$p_value,
    mean(abs(u_test) >= abs(tail(u_test, 1L)))
)))
stopifnot(moving_block_test(rep(1, 8), 3L)$p_value == 1)

run_one <- function(result, method) {
    pre_years <- as.integer(result$pre_years)
    post_years <- as.integer(result$treatment_year + event_times)
    fit_years <- c(pre_years, post_years)
    T0 <- length(pre_years)
    T1 <- length(post_years)

    # Joint H0: theta_t = 0 in EVERY selected post-treatment year.
    # No adoption-adjustment, no grid, no inversion of confidence sets.
    # ASCM's existing helper handles the all-period refit via a technical
    # dummy period, excluded by that helper from the returned actual years.
    fit <- if (method == "scm") {
        sc_synth(scm_result = result, fit_years = fit_years,
                 test_years = post_years, theta0 = rep(0, T1))
    } else {
        sc_augsynth(ascm_result = result, fit_years = fit_years,
                    test_years = post_years, theta0 = rep(0, T1))
    }

    stopifnot(!anyDuplicated(fit$years), all(fit_years %in% fit$years))
    u <- as.numeric(fit$u.hat[match(fit_years, fit$years)])
    stopifnot(length(u) == T0 + T1, all(is.finite(u)))

    test <- moving_block_test(u, T1)
    c(list(treatment_year = result$treatment_year,
           T0 = T0, T1 = T1, years = fit_years, residuals = u),
      test)
}

# A successful state-method fit is checkpointed immediately.
# Failed fits are logged, and a later rerun retries them automatically.
errors <- list()
cat("\nJoint conformal inference |", analysis_name, "\n")
cat("States:", length(states), "| Tasks:", length(states) * length(methods), "\n")
cat("Output:", out_dir, "\n")

for (i in seq_along(states)) {
    st <- states[i]
    for (m in seq_along(methods)) {
        M <- methods[m]
        if (!is.null(cp$results[[M]][[st]])) {
            cat("Already completed:", M, st, "\n")
            next
        }
        cat("\nRunning:", M, st, "|", format(Sys.time()), "\n")
        # A fixed task seed also permits reproducible restart.
        set.seed(10000L + i * 10L + m)
        start <- Sys.time()
        fit <- tryCatch(run_one(results[[M]][[st]], M),
                        error = function(e) e)
        if (inherits(fit, "error")) {
            msg <- conditionMessage(fit)
            message("FAILED: ", M, " | ", st, " | ", msg)
            errors[[length(errors) + 1L]] <- tibble(method = M, state = st,
                                                       error = msg)
            next
        }
        fit$elapsed_seconds <- as.numeric(difftime(Sys.time(), start, units = "secs"))
        cp$results[[M]][[st]] <- fit
        atomic_rds(cp, checkpoint_path)
        cat("Finished:", M, st, "| p =", round(fit$p_value, 6),
            "| seconds =", round(fit$elapsed_seconds, 1), "\n")
    }
}

# Explicitly include failed tasks in the summary, never treat failures as
# non-rejections. Only completed tasks have a p-value.
rows <- list()
for (M in methods) {
    for (st in states) {
        a <- cp$results[[M]][[st]]
        r <- results[[M]][[st]]
        T0 <- length(r$pre_years)
        T1 <- length(event_times)
        ok <- !is.null(a)
        p <- if (ok) a$p_value else NA_real_
        rows[[length(rows) + 1L]] <- tibble(
            method = toupper(M), state = st,
            treatment_year = r$treatment_year,
            first_test_year = r$treatment_year + min(event_times),
            last_test_year = r$treatment_year + max(event_times),
            T0 = T0, T1 = T1, n_permutations = T0 + T1,
            min_p_value = 1 / (T0 + T1),
            statistic = if (ok) a$statistic else NA_real_,
            n_ge = if (ok) a$n_ge else NA_integer_,
            p_value = p, reject_05 = p <= 0.05, reject_10 = p <= 0.10,
            can_reject_05 = 1 / (T0 + T1) <= 0.05,
            can_reject_10 = 1 / (T0 + T1) <= 0.10,
            completed = ok,
            elapsed_seconds = if (ok) a$elapsed_seconds else NA_real_
        )
    }
}
joint_summary <- bind_rows(rows)
error_log <- if (length(errors)) bind_rows(errors) else
    tibble(method = character(), state = character(), error = character())

aggregate <- joint_summary %>%
    group_by(method) %>%
    summarise(n_states = n(),
              n_completed = sum(completed),
              n_failed = sum(!completed),
              n_can_reject_05 = sum(can_reject_05),
              n_can_reject_10 = sum(can_reject_10),
              n_reject_05 = sum(reject_05, na.rm = TRUE),
              n_reject_10 = sum(reject_10, na.rm = TRUE),
              .groups = "drop")

write.csv(joint_summary, file.path(out_dir, "joint_summary.csv"), row.names = FALSE)
write.csv(aggregate, file.path(out_dir, "joint_aggregate.csv"), row.names = FALSE)
write.csv(error_log, file.path(out_dir, "joint_errors.csv"), row.names = FALSE)
atomic_rds(joint_summary, file.path(out_dir, "joint_summary.rds"))
# Raw residuals and complete permutation distributions remain in checkpoint.
if (all(joint_summary$completed)) {
    atomic_rds(cp, file.path(out_dir, "joint_results_complete.rds"))
}

cat("\n--- STATE-SPECIFIC JOINT TESTS ---\n")
print(joint_summary, n = Inf, width = Inf)
cat("\n--- AGGREGATE JOINT TESTS ---\n")
print(aggregate, width = Inf)
if (nrow(error_log)) print(error_log, n = Inf, width = Inf)
cat("\nSaved:", out_dir, "\n")
if (!all(joint_summary$completed)) {
    stop("Incomplete joint run. Successful tasks are saved; inspect joint_errors.csv ",
         "and rerun after resolving errors.")
}
cat("All joint tests completed.\n")
