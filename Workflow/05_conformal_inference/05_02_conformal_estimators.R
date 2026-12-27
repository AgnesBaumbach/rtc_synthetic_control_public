################################################################################
# 05_02_conformal_estimators.R
#
# Estimators:
# - Classical Synthetic Control (Synth)
# - Ridge Augmented Synthetic Control (augsynth)
#
# The original RTC samples and covariate specifications are preserved.
################################################################################

################################################################################
# loading packages
################################################################################

suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
  library(Synth)
  library(augsynth)
})


################################################################################
# helper: validate estimation and test periods
################################################################################

validate_periods <- function(result, fit_years, test_years){
  
  stopifnot(
    length(fit_years) >= 3L,
    !anyDuplicated(fit_years),
    all(fit_years %in% result$plot_years),
    all(test_years %in% result$plot_years),
    all(test_years >= result$treatment_year)
  )
}


################################################################################
# helper: prepare outcome data under the null hypothesis
################################################################################

prepare_null_panel <- function(panel, treat_state, test_years, theta0){
  
  if (length(theta0) == 1L){
    theta0 <- rep(theta0, length(test_years))
  }
  
  stopifnot(
    length(theta0) == length(test_years),
    !anyDuplicated(test_years),
    all(is.finite(theta0))
  )
  
  panel_null <- panel
  
  for (i in seq_along(test_years)){
    
    idx <- panel_null$state == treat_state &
      panel_null$year == test_years[i]
    
    if (sum(idx) != 1L){
      stop("Expected exactly one treated observation.")
    }
    
    panel_null$outcome[idx] <- panel_null$outcome[idx] - theta0[i]
  }
  
  return(panel_null)
}


################################################################################
# Classical Synthetic Control estimator
################################################################################

sc_synth <- function(scm_result, fit_years,
                     test_years = integer(0), theta0 = 0){
  
  # Retrieve original sample and time periods
  
  treat_state <- scm_result$treat_state
  pre_years <- scm_result$pre_years
  plot_years <- scm_result$plot_years
  panel_sc <- scm_result$panel_sc
  
  validate_periods(scm_result, fit_years, test_years)
  
  
  # Retrieve original treated and donor IDs
  
  treat_id <- unique(panel_sc$state_id[panel_sc$state == treat_state])
  
  control_ids <- sort(unique(
    panel_sc$state_id[panel_sc$state %in% scm_result$donor_states_balanced]
  ))
  
  stopifnot(length(treat_id) == 1L, length(control_ids) >= 2L)
  
  
  # Adjust outcomes under the null hypothesis
  
  panel_null <- prepare_null_panel(
    panel_sc, treat_state, test_years, theta0
  )
  
  
  # Outcome predictors for all estimation periods
  
  outcome_predictors <- lapply(
    fit_years, function(y) list("outcome", y, "mean")
  )
  
  
  # DAW covariates with original pre-treatment aggregation periods
  
  daw_predictors <- list(
    list("police_per_100k_lag", scm_result$police_lag_years, "mean"),
    list("incarceration_per_100k_lag", scm_result$incarceration_lag_years, "mean"),
    list("ethanol_pc14", pre_years, "mean"),
    list("poverty_rate", pre_years, "mean"),
    list("unemp_rate", pre_years, "mean"),
    list("msa_share", pre_years, "mean"),
    list("pcpi_real", pre_years, "mean"),
    list("white_male_15_19", pre_years, "mean"),
    list("white_male_20_39", pre_years, "mean"),
    list("black_male_15_19", pre_years, "mean"),
    list("black_male_20_39", pre_years, "mean"),
    list("other_male_15_19", pre_years, "mean"),
    list("other_male_20_39", pre_years, "mean")
  )
  
  
  # Prepare data and estimate predictor and donor weights
  
  dp_out <- Synth::dataprep(
    foo = as.data.frame(panel_null),
    predictors = c(),
    predictors.op = "mean",
    time.predictors.prior = pre_years,
    special.predictors = c(outcome_predictors, daw_predictors),
    dependent = "outcome",
    unit.variable = "state_id",
    time.variable = "year",
    treatment.identifier = treat_id,
    controls.identifier = control_ids,
    time.optimize.ssr = fit_years,
    time.plot = plot_years
  )
  
  # Estimate SCM with alternative optimizers in case of numerical failure
  sc_out <- tryCatch(
    Synth::synth(dp_out, nested = TRUE, verbose = FALSE),
    error = function(e){
      message("SCM optimization failed. Trying alternative optimizers.")
      
      Synth::synth(
        dp_out,
        nested = TRUE,
        optimxmethod = c("BFGS", "CG", "nlminb"),
        verbose = FALSE
      )
    }
  )
  
  
  # Counterfactual and residuals
  
  y_treated <- as.numeric(dp_out$Y1plot)
  y_synthetic <- as.numeric(dp_out$Y0plot %*% sc_out$solution.w)
  
  return(list(
    u.hat = y_treated - y_synthetic,
    w.hat = sc_out$solution.w,
    v.hat = sc_out$solution.v,
    y_treated = y_treated,
    y_synthetic = y_synthetic,
    years = plot_years,
    fit_years = fit_years,
    test_years = test_years
  ))
}


################################################################################
# Ridge Augmented Synthetic Control estimator
################################################################################

sc_augsynth <- function(ascm_result, fit_years,
                        test_years = integer(0), theta0 = 0){
  
  # Retrieve original sample and time periods
  
  treat_state <- ascm_result$treat_state
  plot_years <- ascm_result$plot_years
  panel_ascm <- ascm_result$panel_ascm
  
  validate_periods(ascm_result, fit_years, test_years)
  
  
  # Adjust outcomes under the null hypothesis
  
  panel_null <- prepare_null_panel(
    panel_ascm, treat_state, test_years, theta0
  )
  
  
  # Reorder periods for estimation while preserving calendar years
  
  fit_years <- sort(fit_years)
  remaining_years <- setdiff(plot_years, fit_years)
  ordered_years <- c(fit_years, remaining_years)
  
  panel_null <- panel_null %>%
    mutate(
      fit_time = match(year, ordered_years),
      treated = as.integer(
        state == treat_state & fit_time > length(fit_years)
      )
    )
  
  
  # Add a technical post-treatment period if all periods are used for estimation
  
  if (length(remaining_years) == 0L){
    
    dummy_period <- panel_null %>%
      filter(year == max(plot_years)) %>%
      mutate(
        year = max(plot_years) + 1L,
        fit_time = length(fit_years) + 1L,
        outcome = 1,
        treated = as.integer(state == treat_state)
      )
    
    panel_null <- bind_rows(panel_null, dummy_period)
  }
  
  panel_null <- panel_null %>% arrange(state_id, fit_time)
  
  
  # Estimate ASCM using the original specification
  
  fit_ascm <- augsynth::augsynth(
    outcome ~ treated |
      police_ascm + incarceration_ascm + ethanol_ascm +
      poverty_ascm + unemployment_ascm + msa_ascm + pcpi_ascm +
      white_male_15_19_ascm + white_male_20_39_ascm +
      black_male_15_19_ascm + black_male_20_39_ascm +
      other_male_15_19_ascm + other_male_20_39_ascm,
    unit = state_id,
    time = fit_time,
    t_int = length(fit_years) + 1L,
    data = panel_null,
    progfunc = "Ridge",
    scm = TRUE,
    fixedeff = FALSE
  )
  
  
  # Extract counterfactual and residuals
  
  treated_df <- panel_null %>%
    filter(state == treat_state) %>%
    arrange(fit_time)
  
  att_path <- as.numeric(predict(fit_ascm, att = TRUE))
  
  stopifnot(length(att_path) == nrow(treated_df))
  
  result_df <- tibble(
    year = treated_df$year,
    y_treated = treated_df$outcome,
    y_synthetic = treated_df$outcome - att_path,
    u.hat = att_path
  ) %>%
    filter(year %in% plot_years) %>%
    arrange(year)
  
  
  # Return results
  
  return(list(
    u.hat = result_df$u.hat,
    w.hat = fit_ascm$weights,
    y_treated = result_df$y_treated,
    y_synthetic = result_df$y_synthetic,
    years = result_df$year,
    fit_years = fit_years,
    test_years = test_years,
    fit = fit_ascm
  ))
}