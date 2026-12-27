################################################################################
# 05_04_conformal_main_baseline_lrz.R
# Pointwise conformal inference (Chernozhukov, Wuthrich and Zhu, 2021)
# Classical SCM and Ridge ASCM; confidence sets via test inversion.
################################################################################

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(here)
})

path <- here("Workflow", "05_conformal_inference")
source(file.path(path, "05_02_conformal_estimators.R"))
source(file.path(path, "05_03_conformal_functions.R"))

################################################################################
# 1. Analysis settings
################################################################################

analysis_name <- "main_specification"
methods <- "scm"
confidence_levels <- c(0.90, 0.95)
grid_step <- 10
grid_width <- 500

# Both analyses: all available event times from 0 to 10.
selected_event_times <- 0:10
selected_states <- NULL

################################################################################
# 2. Load original estimation results
################################################################################

scm_path <- here("Output", "Synth", "SCM_results", analysis_name,
                 "scm_results_complete.rds")
ascm_path <- here("Output", "AugSynth", "ASCM_results", analysis_name,
                  "ascm_results_complete.rds")

scm_results <- readRDS(scm_path)
ascm_results <- readRDS(ascm_path)
results <- list(scm = scm_results, ascm = ascm_results)

successful <- function(x) {
  !is.null(x) && is.null(x$error) && !is.null(x$plot_df)
}

common_states <- intersect(names(scm_results), names(ascm_results))
common_states <- common_states[vapply(common_states, function(s) {
  successful(scm_results[[s]]) && successful(ascm_results[[s]])
}, logical(1))]

if (is.null(selected_states)) selected_states <- common_states
stopifnot(length(selected_states) > 0L,
          !anyDuplicated(selected_states),
          all(selected_states %in% common_states))

# Compare the sample before starting the expensive inference calculations.
for (s in selected_states) {
  a <- scm_results[[s]]
  b <- ascm_results[[s]]
  if (!isTRUE(all.equal(a$treatment_year, b$treatment_year)) ||
      !identical(a$pre_years, b$pre_years) ||
      !identical(a$plot_years, b$plot_years) ||
      !setequal(a$donor_states_balanced, b$donor_states_balanced)) {
    stop("SCM and ASCM samples differ for ", s)
  }
}

################################################################################
# 3. Output directory and checkpoint
################################################################################

output_dir <- here("Output", "Conformal", analysis_name)
# Keep restricted test runs separate from the main output files.
default_event_times <- 0:10
if (!setequal(selected_states, common_states) ||
    !identical(selected_event_times, default_event_times) ||
    !identical(methods, c("scm", "ascm")) ||
    grid_step != 10 || grid_width != 500 ||
    !identical(confidence_levels, c(0.90, 0.95))) {
  output_dir <- file.path(output_dir, "restricted_run")
}
output_dir <- here("Output", "Conformal", "baseline_lrz_scm")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

checkpoint_path <- file.path(output_dir, "conformal_checkpoint.rds")

# A checkpoint can only be resumed with the same inputs and settings.
input_paths <- c(scm_path, ascm_path,
                 file.path(path, "05_02_conformal_estimators.R"),
                 file.path(path, "05_03_conformal_functions.R"),
                 file.path(path, "05_04_conformal_main_baseline_lrz.R"))
run_settings <- list(
  analysis_name = analysis_name,
  methods = methods,
  confidence_levels = confidence_levels,
  grid_step = grid_step,
  grid_width = grid_width,
  selected_states = selected_states,
  selected_event_times = selected_event_times,
  input_hashes = unname(tools::md5sum(input_paths)),
  synth_version = as.character(packageVersion("Synth")),
  augsynth_version = as.character(packageVersion("augsynth"))
)

save_checkpoint <- function(x) {
  tmp <- paste0(checkpoint_path, ".tmp")
  saveRDS(list(settings = run_settings, results = x), tmp)
  if (!file.rename(tmp, checkpoint_path)) {
    stop("Could not save checkpoint: ", checkpoint_path)
  }
}

if (file.exists(checkpoint_path)) {
  checkpoint <- readRDS(checkpoint_path)
  if (!identical(checkpoint$settings, run_settings)) {
    stop("Checkpoint settings differ. Archive the checkpoint before starting a new run.")
  }
  conformal_results <- checkpoint$results
} else {
  conformal_results <- setNames(vector("list", length(methods)), methods)
}

################################################################################
# 4. Pointwise conformal inference
################################################################################

for (M in methods) {
  for (state in selected_states) {
    result <- results[[M]][[state]]
    post_years <- setdiff(result$plot_years, result$pre_years)
    if (!is.null(selected_event_times)) {
      post_years <- post_years[(post_years - result$treatment_year) %in% selected_event_times]
    }

    for (test_year in post_years) {
      year_key <- as.character(test_year)
      if (!is.null(conformal_results[[M]][[state]][[year_key]])) next

      message(toupper(M), " | ", state, " | ", test_year)

      theta_hat <- result$plot_df$gap[match(test_year, result$plot_df$year)]
      stopifnot(length(theta_hat) == 1L, is.finite(theta_hat))

      thetagrid <- sort(unique(c(
        seq(floor((theta_hat - grid_width) / grid_step) * grid_step,
            ceiling((theta_hat + grid_width) / grid_step) * grid_step,
            by = grid_step),
        0
      )))

      # Compute p-values once; reuse them for both confidence levels.
      fit <- ci_rtc(result = result, test_year = test_year, M = M,
                    alpha = round(1 - max(confidence_levels), 10),
                    thetagrid = thetagrid)

      conformal_results[[M]][[state]][[year_key]] <- fit
      save_checkpoint(conformal_results)
    }
  }
}

################################################################################
# 5. Confidence sets and result summary
################################################################################

conformal_summary <- list()

for (M in methods) {
  for (state in selected_states) {
    result <- results[[M]][[state]]
    for (year_key in names(conformal_results[[M]][[state]])) {
      test_year <- as.integer(year_key)
      fit <- conformal_results[[M]][[state]][[year_key]]
      theta_hat <- result$plot_df$gap[match(test_year, result$plot_df$year)]
      p_zero <- fit$p.vec[match(0, fit$thetagrid)]
      T0 <- length(result$pre_years)
      min_p <- 1 / (T0 + 1L)
      n_failed_theta <- sum(is.na(fit$p.vec))
      incomplete_set <- n_failed_theta > 0L

      for (level in confidence_levels) {
        alpha <- round(1 - level, 10)
        accepted_indices <- which(fit$p.vec > alpha)
        confidence_set <- fit$thetagrid[accepted_indices]

        # A failed fit is unknown, not a rejection. Do not report a
        # definitive confidence set or bounds when any grid fit failed.
        full_set <- if (incomplete_set) NA else min_p > alpha
        empty_set <- if (incomplete_set) NA else length(confidence_set) == 0L
        disconnected <- if (incomplete_set) NA else any(diff(accepted_indices) > 1L)
        grid_boundary <- if (incomplete_set) NA else !full_set &&
          any(c(min(fit$thetagrid), max(fit$thetagrid)) %in% confidence_set)

        ci_lower <- if (incomplete_set) NA_real_ else if (full_set) -Inf else
          if (length(confidence_set)) min(confidence_set) else NA_real_
        ci_upper <- if (incomplete_set) NA_real_ else if (full_set) Inf else
          if (length(confidence_set)) max(confidence_set) else NA_real_

        conformal_summary[[length(conformal_summary) + 1L]] <- tibble(
          method = M,
          state = state,
          treatment_year = result$treatment_year,
          year = test_year,
          event_time = test_year - result$treatment_year,
          theta_hat = theta_hat,
          confidence_level = level,
          ci_lower = ci_lower,
          ci_upper = ci_upper,
          p_value_zero = p_zero,
          reject_zero = p_zero <= alpha,
          T0 = T0,
          min_p_value = min_p,
          full_set = full_set,
          empty_set = empty_set,
          disconnected = disconnected,
          grid_boundary = grid_boundary,
          n_failed_theta = n_failed_theta,
          incomplete_set = incomplete_set
        )
      }
    }
  }
}

################################################################################
# 6. Save results
################################################################################

conformal_summary <- bind_rows(conformal_summary)
saveRDS(conformal_results, file.path(output_dir, "conformal_results_complete.rds"))
saveRDS(conformal_summary, file.path(output_dir, "conformal_summary.rds"))
write.csv(conformal_summary, file.path(output_dir, "conformal_summary.csv"),
          row.names = FALSE)
