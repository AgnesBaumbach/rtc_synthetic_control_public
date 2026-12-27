################################################################################
# 02_smoothing.R
################################################################################

################################################################################
# loading packages
################################################################################

suppressPackageStartupMessages({
  library(dplyr)
  library(here)
})

################################################################################
# paths
################################################################################

PATH_PANEL_RAW <- here(
  "Data",
  "panel_full_raw.rds"
)

panel_full_raw <- readRDS(PATH_PANEL_RAW)

# Crime estimates come from state-level CORGIS/FBI data and must not
# depend on agency-level UCR coverage or any smoothing specification.
crime_columns <- c(
  "state", "year", "crime_source", "fbi_population",
  "violent", "property", "murder",
  "violent_rate", "property_rate", "murder_rate"
)

stopifnot(
  all(crime_columns %in% names(panel_full_raw)),
  !anyDuplicated(panel_full_raw[c("state", "year")]),
  all(is.finite(panel_full_raw$fbi_population)),
  all(panel_full_raw$fbi_population > 0),
  all(is.finite(panel_full_raw$violent_rate)),
  all(is.finite(panel_full_raw$property_rate)),
  all(is.finite(panel_full_raw$murder_rate))
)

crime_reference <- panel_full_raw %>%
  arrange(state, year) %>%
  select(all_of(crime_columns))


################################################################################
# smoothing settings
################################################################################

MA_K <- 3
MA_MIN_NON_MISSING <- 3
MAX_CONSECUTIVE_SMOOTHING_YEARS <- 3

HARD_THRESHOLD <- 0.50

# Reporting population falls below 75% of previous year's reporting population,
# corresponding to a drop of more than 25%.
DROP_THRESHOLD <- 0.75


################################################################################
# helpers
################################################################################

safe_rate <- function(num, denom, scale = 1) {
  dplyr::if_else(
    !is.na(denom) & denom > 0,
    num / denom * scale,
    NA_real_
  )
}


################################################################################
# Smoothing specifications:
#
# Specification 1a: coverage only; non-recursive; 60% threshold
# Specification 1b: coverage only; non-recursive; 70% threshold
# Specification 1c: coverage only; non-recursive; 80% threshold
# Specification 2:  coverage only; recursive; 60% threshold
# Specification 3:  coverage and covariates; non-recursive; 60% threshold
# Specification 4:  coverage and covariates; recursive; 60% threshold
#
# Agency-level UCR-dependent variables:
# msa_share, ucr_population
#
# State-level crime counts, rates, population and source remain unchanged
# in all six specifications.
#
# LEOKA-dependent variables:
# police_per_100k, officers_per_100k, leoka_population
################################################################################

################################################################################
# identify problematic reporting years
################################################################################

flag_problematic_years <- function(data, warning_threshold) {
  
  data %>%
    arrange(state, year) %>%
    group_by(state) %>%
    mutate(
      
      # Agency-level UCR coverage (MSA only)
      ucr_coverage_ratio =
        ucr_population / total_pop_demo,
      
      ucr_ratio_to_lag =
        ucr_population / lag(ucr_population),
      
      bad_ucr_year =
        is.na(ucr_population) |
        ucr_coverage_ratio < HARD_THRESHOLD |
        (
          ucr_coverage_ratio < warning_threshold &
            ucr_ratio_to_lag < DROP_THRESHOLD
        ),

      
      # LEOKA
      leoka_coverage_ratio =
        leoka_population / total_pop_demo,
      
      leoka_ratio_to_lag =
        leoka_population / lag(leoka_population),
      
      bad_leoka_year =
        is.na(leoka_population) |
        leoka_coverage_ratio < HARD_THRESHOLD |
        (
          leoka_coverage_ratio < warning_threshold &
            leoka_ratio_to_lag < DROP_THRESHOLD
        )
    ) %>%
    ungroup()
}


################################################################################
# identify consecutive problematic years
################################################################################

consecutive_true_run_length <- function(x) {
  
  x <- ifelse(is.na(x), FALSE, x)
  
  if (length(x) == 0) {
    return(integer())
  }
  
  r <- rle(x)
  
  rep(
    ifelse(r$values, r$lengths, 0L),
    r$lengths
  )
}


################################################################################
# non-recursive smoothing of coverage denominators
################################################################################

smooth_coverage_nonrecursive <- function(
    denominator,
    state_population,
    bad_year,
    k = MA_K,
    min_non_missing = MA_MIN_NON_MISSING,
    max_consecutive = MAX_CONSECUTIVE_SMOOTHING_YEARS) {
  
  bad_year <- ifelse(is.na(bad_year), FALSE, bad_year)
  
  run_length <-
    consecutive_true_run_length(bad_year)
  
  allowed_smoothing <-
    bad_year &
    run_length <= max_consecutive
  
  # Original coverage shares are retained separately.
  # These are always used for the moving average.
  coverage_original <-
    denominator / state_population
  
  # Start with original denominator.
  # If smoothing cannot be performed, the original value remains unchanged.
  out <- denominator
  
  for (i in seq_along(out)) {
    
    if (!allowed_smoothing[[i]]) {
      next
    }
    
    idx <- (i - k):(i - 1)
    idx <- idx[idx >= 1]
    
    vals <- coverage_original[idx]
    vals <- vals[!is.na(vals)]
    
    if (length(vals) >= min_non_missing) {
      
      smoothed_coverage <- mean(vals)
      
      out[[i]] <-
        smoothed_coverage * state_population[[i]]
    }
  }
  
  out
}


################################################################################
# recursive smoothing of coverage denominators
################################################################################

smooth_coverage_recursive <- function(
    denominator,
    state_population,
    bad_year,
    k = MA_K,
    min_non_missing = MA_MIN_NON_MISSING,
    max_consecutive = MAX_CONSECUTIVE_SMOOTHING_YEARS) {
  
  bad_year <- ifelse(is.na(bad_year), FALSE, bad_year)
  
  run_length <-
    consecutive_true_run_length(bad_year)
  
  allowed_smoothing <-
    bad_year &
    run_length <= max_consecutive
  
# Start with original coverage shares.
# Successfully smoothed values replace them and can subsequently enter
# later moving averages.
  coverage_out <-
    denominator / state_population
  
  for (i in seq_along(coverage_out)) {
    
    if (!allowed_smoothing[[i]]) {
      next
    }
    
    idx <- (i - k):(i - 1)
    idx <- idx[idx >= 1]
    
    vals <- coverage_out[idx]
    vals <- vals[!is.na(vals)]
    
    if (length(vals) >= min_non_missing) {
      coverage_out[[i]] <- mean(vals)
    }
  }
  
  out <-
    coverage_out * state_population
  
  out
}


################################################################################
# non-recursive smoothing of reporting-dependent variables
################################################################################

smooth_variable_nonrecursive <- function(
    x,
    bad_year,
    k = MA_K,
    min_non_missing = MA_MIN_NON_MISSING,
    max_consecutive = MAX_CONSECUTIVE_SMOOTHING_YEARS) {
  
  bad_year <- ifelse(is.na(bad_year), FALSE, bad_year)
  
  run_length <-
    consecutive_true_run_length(bad_year)
  
  allowed_smoothing <-
    bad_year &
    run_length <= max_consecutive
  
# Keep an unchanged copy of the original variable.
  original <- x
  
# Start with original values.
# If smoothing cannot be performed, the original value remains unchanged.
  out <- x
  
  for (i in seq_along(out)) {
    
    if (!allowed_smoothing[[i]]) {
      next
    }
    
    idx <- (i - k):(i - 1)
    idx <- idx[idx >= 1]
    
# Non-recursive:
# always use the original historical values.
    vals <- original[idx]
    vals <- vals[!is.na(vals)]
    
    if (length(vals) >= min_non_missing) {
      out[[i]] <- mean(vals)
    }
  }
  
  out
}


################################################################################
# recursive smoothing of reporting-dependent variables
################################################################################

smooth_variable_recursive <- function(
    x,
    bad_year,
    k = MA_K,
    min_non_missing = MA_MIN_NON_MISSING,
    max_consecutive = MAX_CONSECUTIVE_SMOOTHING_YEARS) {
  
  bad_year <- ifelse(is.na(bad_year), FALSE, bad_year)
  
  run_length <-
    consecutive_true_run_length(bad_year)
  
  allowed_smoothing <-
    bad_year &
    run_length <= max_consecutive
  
# Start with original values.
# Successfully smoothed values replace them and can subsequently enter
# later moving averages.
  out <- x
  
  for (i in seq_along(out)) {
    
    if (!allowed_smoothing[[i]]) {
      next
    }
    
    idx <- (i - k):(i - 1)
    idx <- idx[idx >= 1]
    
# Recursive:
# use the current output, including previously smoothed values.
    vals <- out[idx]
    vals <- vals[!is.na(vals)]
    
    if (length(vals) >= min_non_missing) {
      out[[i]] <- mean(vals)
    }
  }
  
  out
}


################################################################################
# apply a smoothing specification
################################################################################

apply_smoothing <- function(data, warning_threshold, recursive = FALSE,
                            smooth_rates = FALSE) {

  smooth_coverage <- if (recursive) {
    smooth_coverage_recursive
  } else {
    smooth_coverage_nonrecursive
  }

  smooth_variable <- if (recursive) {
    smooth_variable_recursive
  } else {
    smooth_variable_nonrecursive
  }

  if (!smooth_rates) {
# Coverage only: recompute MSA share and police rates using adjusted denominators.
    flag_problematic_years(
      data = data,
      warning_threshold = warning_threshold
    ) %>%
      arrange(state, year) %>%
      group_by(state) %>%
      mutate(

        ucr_population = smooth_coverage(
          denominator = ucr_population,
          state_population = total_pop_demo,
          bad_year = bad_ucr_year
        ),

        leoka_population = smooth_coverage(
          denominator = leoka_population,
          state_population = total_pop_demo,
          bad_year = bad_leoka_year
        ),

# Recompute agency-dependent covariates, not state-level crime rates.
        msa_share =
          safe_rate(msa_population_ucr, ucr_population, 100),

        police_per_100k =
          safe_rate(police_employees, leoka_population, 100000),

        officers_per_100k =
          safe_rate(officers, leoka_population, 100000)
      ) %>%
      ungroup()
  } else {
# Direct smoothing of agency-dependent covariates and coverage denominators.
    flag_problematic_years(
      data = data,
      warning_threshold = warning_threshold
    ) %>%
      arrange(state, year) %>%
      group_by(state) %>%
      mutate(

        # UCR coverage denominator
        ucr_population = smooth_coverage(
          denominator = ucr_population,
          state_population = total_pop_demo,
          bad_year = bad_ucr_year
        ),

        # Agency-level UCR-dependent covariate
        msa_share = smooth_variable(
          x = msa_share,
          bad_year = bad_ucr_year
        ),

        # LEOKA coverage denominator
        leoka_population = smooth_coverage(
          denominator = leoka_population,
          state_population = total_pop_demo,
          bad_year = bad_leoka_year
        ),

        # LEOKA-dependent variables
        police_per_100k = smooth_variable(
          x = police_per_100k,
          bad_year = bad_leoka_year
        ),

        officers_per_100k = smooth_variable(
          x = officers_per_100k,
          bad_year = bad_leoka_year
        )
      ) %>%
      ungroup()
  }
}

################################################################################
# smoothing specifications
################################################################################

specifications <- tibble::tribble(
  ~specification, ~warning_threshold, ~recursive, ~smooth_rates,
  "spec_1a",       0.60,               FALSE,      FALSE,
  "spec_1b",       0.70,               FALSE,      FALSE,
  "spec_1c",       0.80,               FALSE,      FALSE,
  "spec_2",        0.60,               TRUE,       FALSE,
  "spec_3",        0.60,               FALSE,      TRUE,
  "spec_4",        0.60,               TRUE,       TRUE
)

################################################################################
# generate smoothed panels and recompute the police lag
################################################################################

panels <- setNames(vector("list", nrow(specifications)),
                   specifications$specification)

for (i in seq_len(nrow(specifications))) {
  spec <- specifications[i, ]

  panels[[spec$specification]] <- apply_smoothing(
    data = panel_full_raw,
    warning_threshold = spec$warning_threshold,
    recursive = spec$recursive,
    smooth_rates = spec$smooth_rates
  ) %>%
    arrange(state, year) %>%
    group_by(state) %>%
    mutate(police_per_100k_lag = lag(police_per_100k, 1)) %>%
    ungroup()
}

################################################################################
# verify that no state-level crime data have changed
################################################################################

for (spec_name in names(panels)) {
  crime_check <- panels[[spec_name]] %>%
    arrange(state, year) %>%
    select(all_of(crime_columns))

  if (!identical(crime_check, crime_reference)) {
    stop("State-level crime data changed in ", spec_name)
  }
}

################################################################################
# save smoothed panels
################################################################################

for (spec_name in names(panels)) {
  saveRDS(
    panels[[spec_name]],
    here("Data", paste0("panel_", spec_name, ".rds"))
  )
}
