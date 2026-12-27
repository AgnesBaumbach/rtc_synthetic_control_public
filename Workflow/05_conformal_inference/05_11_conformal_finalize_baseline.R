################################################################################
# 05_11_conformal_finalize_baseline.R
#
# Combine final baseline SCM and Ridge ASCM inference results.
# Integrate the validated grid extension for North Dakota.
# Preserve all original output files.
################################################################################

suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
})


################################################################################
# 1. Input directories
################################################################################

base_dir <- "Output/Conformal"

mac_dir <- file.path(base_dir, "main_specification")
lrz_dir <- file.path(base_dir, "baseline_lrz_scm", "final")
extended_dir <- file.path(base_dir, "extended_2024", "grid_corrected")


################################################################################
# 2. Load raw conformal inference results
################################################################################

mac_raw <- readRDS(file.path(mac_dir, "conformal_results_complete.rds"))

lrz_raw <- readRDS(file.path(lrz_dir, "conformal_results_complete.rds"))

extended_raw <- readRDS(
  file.path(extended_dir, "conformal_results_complete.rds")
)


################################################################################
# 3. Load summary files
################################################################################

mac_summary <- as_tibble(
  readRDS(file.path(mac_dir, "conformal_summary.rds"))
)

lrz_summary <- as_tibble(
  readRDS(file.path(lrz_dir, "conformal_summary.rds"))
)

extended_summary <- as_tibble(
  readRDS(file.path(extended_dir, "conformal_summary.rds"))
)


################################################################################
# 4. Validate ASCM estimation inputs
################################################################################

baseline_ascm <- readRDS(
  "Output/AugSynth/ASCM_results/main_specification/ascm_results_complete.rds"
)

extended_ascm <- readRDS(
  "Output/AugSynth/ASCM_results/extended_2024/ascm_results_complete.rds"
)

b <- baseline_ascm[["north dakota"]]
e <- extended_ascm[["north dakota"]]

fields <- c(
  "treat_state",
  "treatment_year",
  "pre_years",
  "plot_years",
  "donor_states_balanced",
  "panel_ascm"
)

cat("\n--- ESTIMATION INPUT VALIDATION ---\n")

for (field in fields) {
  
  stopifnot(
    field %in% names(b),
    field %in% names(e)
  )
  
  # RTC adoption years were updated in the extended analysis.
  # Donor pools and treatment years are checked separately.
  # rtc_year is not used in the conformal ASCM refit.
  
  if (field == "panel_ascm") {
    
    same <- isTRUE(all.equal(
      b[[field]] %>% select(-rtc_year),
      e[[field]] %>% select(-rtc_year),
      tolerance = 1e-12
    ))
    
  } else {
    
    same <- isTRUE(all.equal(
      b[[field]],
      e[[field]],
      tolerance = 1e-12
    ))
  }
  
  cat(field, ":", same, "\n")
  
  if (!same) {
    stop("Estimation inputs differ: ", field)
  }
}


################################################################################
# 5. Combine final baseline results
################################################################################

final_raw <- list(
  scm = lrz_raw$scm,
  ascm = mac_raw$ascm
)

final_summary <- bind_rows(
  lrz_summary %>% filter(method == "scm"),
  mac_summary %>% filter(method == "ascm")
)

original_summary <- final_summary


################################################################################
# 6. Integrate the North Dakota grid extension
################################################################################

state <- "north dakota"
years <- c(1991L, 1992L)

for (yr in years) {
  
  year_key <- as.character(yr)
  
  original_fit <- final_raw$ascm[[state]][[year_key]]
  corrected_fit <- extended_raw$ascm[[state]][[year_key]]
  
  original_indices <- match(
    original_fit$thetagrid,
    corrected_fit$thetagrid
  )
  
  stopifnot(
    !anyNA(original_indices),
    !anyNA(original_fit$p.vec),
    !anyNA(corrected_fit$p.vec)
  )
  
  max_p_difference <- max(abs(
    original_fit$p.vec - corrected_fit$p.vec[original_indices]
  ))
  
  stopifnot(max_p_difference <= 1e-12)
  
  final_raw$ascm[[state]][[year_key]] <- corrected_fit
  
  for (level in c(0.90, 0.95)) {
    
    idx <- which(
      final_summary$method == "ascm" &
        final_summary$state == state &
        final_summary$year == yr &
        final_summary$confidence_level == level
    )
    
    corrected_row <- extended_summary %>%
      filter(
        method == "ascm",
        state == "north dakota",
        year == yr,
        confidence_level == level
      )
    
    stopifnot(
      length(idx) == 1L,
      nrow(corrected_row) == 1L
    )
    
    stopifnot(isTRUE(all.equal(
      final_summary$p_value_zero[idx],
      corrected_row$p_value_zero,
      tolerance = 1e-12
    )))
    
    columns_to_update <- c(
      "ci_lower",
      "ci_upper",
      "full_set",
      "empty_set",
      "disconnected",
      "grid_boundary",
      "n_failed_theta",
      "incomplete_set"
    )
    
    final_summary[idx, columns_to_update] <-
      corrected_row[, columns_to_update]
  }
  
  cat("\nGrid correction integrated:", state, yr, "\n")
}


################################################################################
# 7. Validate final baseline results
################################################################################

keys <- c("method", "state", "year", "event_time", "confidence_level")

stopifnot(
  nrow(final_summary) == 1428L,
  n_distinct(final_summary$state) == 33L,
  !anyDuplicated(final_summary[keys]),
  !anyNA(final_summary$p_value_zero),
  !any(final_summary$incomplete_set),
  identical(final_summary$p_value_zero, original_summary$p_value_zero),
  identical(final_summary$theta_hat, original_summary$theta_hat),
  identical(final_summary$reject_zero, original_summary$reject_zero)
)

cat("\n--- FINAL BASELINE SAMPLE ---\n")
print(table(final_summary$method, final_summary$confidence_level))

cat("\n--- REMAINING GRID BOUNDARIES ---\n")
print(sum(final_summary$grid_boundary %in% TRUE))

stopifnot(!any(final_summary$grid_boundary %in% TRUE))

cat("\n--- CORRECTED NORTH DAKOTA RESULTS ---\n")

final_summary %>%
  filter(
    method == "ascm",
    state == "north dakota",
    year %in% years
  ) %>%
  select(
    state,
    year,
    event_time,
    confidence_level,
    ci_lower,
    ci_upper,
    p_value_zero,
    disconnected,
    grid_boundary
  ) %>%
  print(n = Inf, width = Inf)


################################################################################
# 8. Save final baseline results separately
################################################################################

output_dir <- file.path(base_dir, "baseline_final")

if (dir.exists(output_dir)) {
  stop("Output directory already exists.")
}

dir.create(output_dir, recursive = TRUE)

saveRDS(
  final_raw,
  file.path(output_dir, "conformal_results_complete.rds")
)

saveRDS(
  final_summary,
  file.path(output_dir, "conformal_summary.rds")
)

write.csv(
  final_summary,
  file.path(output_dir, "conformal_summary.csv"),
  row.names = FALSE
)

writeLines(
  c(
    "Baseline SCM: LRZ",
    "Baseline Ridge ASCM: MacBook",
    "North Dakota grid extension: validated MacBook calculation",
    "",
    capture.output(sessionInfo())
  ),
  file.path(output_dir, "session_info.txt")
)

cat("\nFINAL BASELINE RESULTS SAVED TO:\n")
cat(output_dir, "\n")