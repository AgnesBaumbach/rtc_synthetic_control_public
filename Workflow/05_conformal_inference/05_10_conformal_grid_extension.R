################################################################################
# 05_10_conformal_grid_extension.R
#
# Extension of pointwise conformal confidence sets
# for cases with accepted hypotheses at the grid boundaries.
#
# Original results are preserved.
################################################################################

suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
})


################################################################################
# 1. Settings
################################################################################

analysis_name <- "extended_2024"

grid_step <- 10
extension_width <- 500
max_extensions <- 4L

confidence_levels <- c(0.90, 0.95)


################################################################################
# 2. Load original functions
################################################################################

workflow_dir <- file.path("Workflow", "05_conformal_inference")

source(file.path(workflow_dir, "05_02_conformal_estimators.R"))
source(file.path(workflow_dir, "05_03_conformal_functions.R"))


################################################################################
# 3. Load original inference results
################################################################################

base_dir <- file.path("Output", "Conformal", analysis_name)

# Different storage structure on LRZ and MacBook.

input_dir <- file.path(base_dir, "parallel_resume", "final")

if (!dir.exists(input_dir)) {
  input_dir <- file.path(base_dir, "final")
}

conformal_results <- readRDS(
  file.path(input_dir, "conformal_results_complete.rds")
)

conformal_summary <- as_tibble(
  readRDS(file.path(input_dir, "conformal_summary.rds"))
)

original_summary <- conformal_summary


################################################################################
# 4. Load original estimation results
################################################################################

results <- list(
  scm = readRDS(file.path(
    "Output", "Synth", "SCM_results",
    analysis_name, "scm_results_complete.rds"
  )),
  
  ascm = readRDS(file.path(
    "Output", "AugSynth", "ASCM_results",
    analysis_name, "ascm_results_complete.rds"
  ))
)


################################################################################
# 5. Identify affected state-year combinations
################################################################################

affected_cases <- conformal_summary %>%
  filter(
    grid_boundary %in% TRUE,
    !full_set,
    !incomplete_set
  ) %>%
  distinct(method, state, year, event_time)

cat("\n--- AFFECTED CASES ---\n")
print(affected_cases, n = Inf, width = Inf)

# Verify the expected two cases.

stopifnot(
  nrow(affected_cases) == 2L,
  all(affected_cases$method == "ascm"),
  all(affected_cases$state == "north dakota"),
  setequal(affected_cases$year, c(1991, 1992))
)


################################################################################
# 6. Extend the affected grids
################################################################################

extension_log <- list()
grid_diagnostics <- list()

for (i in seq_len(nrow(affected_cases))) {
  
  M <- affected_cases$method[i]
  st <- affected_cases$state[i]
  yr <- affected_cases$year[i]
  
  year_key <- as.character(yr)
  
  result <- results[[M]][[st]]
  fit <- conformal_results[[M]][[st]][[year_key]]
  
  original_grid <- fit$thetagrid
  original_p <- fit$p.vec
  
  # Verify numerical agreement between MacBook and LRZ.
  
  local_check <- ci_rtc(
    result = result,
    test_year = yr,
    M = M,
    alpha = 0.05,
    thetagrid = original_grid
  )
  
  stopifnot(
    identical(local_check$thetagrid, original_grid),
    length(local_check$p.vec) == length(original_p),
    !anyNA(local_check$p.vec),
    !anyNA(original_p)
  )
  
  max_p_difference <- max(abs(local_check$p.vec - original_p))
  
  cat(
    "\n--- MACBOOK VS. LRZ VALIDATION ---\n",
    "State:", st, "\n",
    "Year:", yr, "\n",
    "Maximum p-value difference:", max_p_difference, "\n"
  )
  
  if (max_p_difference > 1e-12) {
    stop("MacBook and LRZ p-values differ. Do not combine the results.")
  }
  
  cat("Validation successful.\n")
  
  stopifnot(
    length(original_grid) == length(original_p),
    !anyNA(original_p),
    !anyDuplicated(original_grid)
  )
  
  T0 <- length(result$pre_years)
  min_p <- 1 / (T0 + 1L)
  
  cat("\nProcessing:", M, st, yr, "\n")
  cat("Original grid:", min(original_grid), "to", max(original_grid), "\n")
  
  # Identify confidence levels for which rejection is theoretically possible.
  
  alphas <- round(1 - confidence_levels, 10)
  informative_alphas <- alphas[min_p <= alphas]
  
  stopifnot(length(informative_alphas) > 0L)
  
  # Extend whenever a boundary remains accepted
  # at any informative confidence level.
  
  for (iteration in seq_len(max_extensions)) {
    
    lower_index <- which.min(fit$thetagrid)
    upper_index <- which.max(fit$thetagrid)
    
    extend_lower <- any(fit$p.vec[lower_index] > informative_alphas)
    extend_upper <- any(fit$p.vec[upper_index] > informative_alphas)
    
    if (!extend_lower && !extend_upper) {
      break
    }
    
    additional_grid <- numeric(0)
    
    if (extend_lower) {
      additional_grid <- c(
        additional_grid,
        seq(
          min(fit$thetagrid) - extension_width,
          min(fit$thetagrid) - grid_step,
          by = grid_step
        )
      )
    }
    
    if (extend_upper) {
      additional_grid <- c(
        additional_grid,
        seq(
          max(fit$thetagrid) + grid_step,
          max(fit$thetagrid) + extension_width,
          by = grid_step
        )
      )
    }
    
    additional_grid <- setdiff(additional_grid, fit$thetagrid)
    
    cat("Additional hypotheses:", length(additional_grid), "\n")
    
    additional_fit <- ci_rtc(
      result = result,
      test_year = yr,
      M = M,
      alpha = 0.05,
      thetagrid = additional_grid
    )
    
    if (anyNA(additional_fit$p.vec)) {
      stop("Failed additional hypotheses: ", M, " | ", st, " | ", yr)
    }
    
    fit$thetagrid <- c(fit$thetagrid, additional_fit$thetagrid)
    fit$p.vec <- c(fit$p.vec, additional_fit$p.vec)
    
    ordering <- order(fit$thetagrid)
    
    fit$thetagrid <- fit$thetagrid[ordering]
    fit$p.vec <- fit$p.vec[ordering]
    
    stopifnot(!anyDuplicated(fit$thetagrid))
  }
  
  # Confirm that original p-values remain unchanged.
  
  stopifnot(
    identical(
      fit$p.vec[match(original_grid, fit$thetagrid)],
      original_p
    )
  )
  
  fit$ci <- fit$thetagrid[fit$p.vec > 0.05]
  fit$failed_theta <- numeric(0)
  
  conformal_results[[M]][[st]][[year_key]] <- fit
  
  
  ##############################################################################
  # 7. Update confidence-set summary
  ##############################################################################
  
  affected_rows <- which(
    conformal_summary$method == M &
      conformal_summary$state == st &
      conformal_summary$year == yr
  )
  
  for (j in affected_rows) {
    
    level <- conformal_summary$confidence_level[j]
    alpha <- round(1 - level, 10)
    
    accepted_indices <- which(fit$p.vec > alpha)
    confidence_set <- fit$thetagrid[accepted_indices]
    
    full_set <- min_p > alpha
    empty_set <- length(confidence_set) == 0L
    disconnected <- any(diff(accepted_indices) > 1L)
    
    grid_boundary <- !full_set &&
      any(c(min(fit$thetagrid), max(fit$thetagrid)) %in% confidence_set)
    
    ci_lower <- if (full_set) {
      -Inf
    } else if (empty_set) {
      NA_real_
    } else {
      min(confidence_set)
    }
    
    ci_upper <- if (full_set) {
      Inf
    } else if (empty_set) {
      NA_real_
    } else {
      max(confidence_set)
    }
    
    conformal_summary$ci_lower[j] <- ci_lower
    conformal_summary$ci_upper[j] <- ci_upper
    conformal_summary$full_set[j] <- full_set
    conformal_summary$empty_set[j] <- empty_set
    conformal_summary$disconnected[j] <- disconnected
    conformal_summary$grid_boundary[j] <- grid_boundary
    conformal_summary$n_failed_theta[j] <- 0L
    conformal_summary$incomplete_set[j] <- FALSE
  }
  
  extension_log[[i]] <- tibble(
    method = M,
    state = st,
    year = yr,
    original_grid_lower = min(original_grid),
    original_grid_upper = max(original_grid),
    extended_grid_lower = min(fit$thetagrid),
    extended_grid_upper = max(fit$thetagrid),
    original_n = length(original_grid),
    extended_n = length(fit$thetagrid),
    additional_n = length(fit$thetagrid) - length(original_grid)
  )
  
  grid_diagnostics[[i]] <- tibble(
    method = M,
    state = st,
    year = yr,
    theta = fit$thetagrid,
    p_value = fit$p.vec,
    grid = ifelse(fit$thetagrid %in% original_grid, "Original", "Extended")
  )
}


################################################################################
# 8. Validate updated results
################################################################################

stopifnot(
  nrow(conformal_summary) == nrow(original_summary),
  identical(conformal_summary$p_value_zero, original_summary$p_value_zero),
  identical(conformal_summary$theta_hat, original_summary$theta_hat),
  identical(conformal_summary$reject_zero, original_summary$reject_zero)
)

if (any(conformal_summary$grid_boundary %in% TRUE)) {
  stop("Grid boundaries remain. Further diagnostic extension is required.")
}


################################################################################
# 9. Comparison of original and updated bounds
################################################################################

keys <- c("method", "state", "year", "confidence_level")

comparison <- original_summary %>%
  filter(grid_boundary %in% TRUE) %>%
  select(all_of(keys), ci_lower, ci_upper) %>%
  inner_join(
    conformal_summary %>%
      select(all_of(keys), ci_lower, ci_upper, grid_boundary, disconnected),
    by = keys,
    suffix = c("_original", "_extended")
  )

extension_log <- bind_rows(extension_log)
grid_diagnostics <- bind_rows(grid_diagnostics)

cat("\n--- GRID EXTENSION ---\n")
print(extension_log, width = Inf)

cat("\n--- UPDATED CONFIDENCE SETS ---\n")
print(comparison, width = Inf)

cat("\n--- REMAINING GRID BOUNDARIES ---\n")
print(sum(conformal_summary$grid_boundary %in% TRUE))


################################################################################
# 10. Save corrected results separately
################################################################################

output_dir <- file.path(base_dir, "grid_corrected")

if (dir.exists(output_dir)) {
  stop("Output directory already exists. Archive existing results before replacing them.")
}

dir.create(output_dir, recursive = TRUE)

saveRDS(
  conformal_results,
  file.path(output_dir, "conformal_results_complete.rds")
)

saveRDS(
  conformal_summary,
  file.path(output_dir, "conformal_summary.rds")
)

write.csv(
  conformal_summary,
  file.path(output_dir, "conformal_summary.csv"),
  row.names = FALSE
)

write.csv(
  comparison,
  file.path(output_dir, "grid_boundary_comparison.csv"),
  row.names = FALSE
)

write.csv(
  extension_log,
  file.path(output_dir, "grid_extension_log.csv"),
  row.names = FALSE
)

write.csv(
  grid_diagnostics,
  file.path(output_dir, "grid_diagnostics.csv"),
  row.names = FALSE
)

writeLines(
  capture.output(sessionInfo()),
  file.path(output_dir, "session_info.txt")
)

cat("\nResults saved to:", output_dir, "\n")
cat("\nGRID EXTENSION COMPLETED SUCCESSFULLY\n")