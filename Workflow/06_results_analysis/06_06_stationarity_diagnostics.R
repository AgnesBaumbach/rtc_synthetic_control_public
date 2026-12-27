################################################################################
# 06_06_stationarity_diagnostics.R
#
# Exploratory stationarity diagnostics for pre-treatment residuals
# from conventional SCM and Ridge ASCM in the extended analysis.
#
# ADF: unit-root null, intercept and one lagged first difference.
# KPSS: level-stationarity null, short bandwidth selection.
# Significance level: 5%; minimum 20 pre-treatment observations.
#
# Corresponds to Section 5.4.1 of the master's thesis.
# Run from the project root after 06_05_residual_diagnostics.R.
# Reads saved pre-treatment residuals; no models are re-estimated.
################################################################################

suppressPackageStartupMessages({
  library(dplyr)
  library(urca)
})

input <- paste0(
  "Output/Comparison/conformal_inference/",
  "residual_diagnostics/pre_treatment_residuals.csv"
)

OUT <- "Output/Comparison/conformal_inference/stationarity_diagnostics"
MIN_T0 <- 20L

if (!file.exists(input)) {
  stop("Residual file not found. Run 06_05_residual_diagnostics.R first.")
}

dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

residuals <- read.csv(input) %>%
  filter(period == "extended") %>%
  arrange(state, method, year)

stopifnot(
  n_distinct(residuals$state) == 36L,
  setequal(residuals$method, c("SCM", "Ridge ASCM")),
  !anyDuplicated(residuals[c("state", "method", "year")]),
  all(is.finite(residuals$residual))
)

################################################################################
# 1. State-specific stationarity tests
################################################################################

run_tests <- function(u) {
  n <- length(u)
  
  result <- tibble(
    T0 = n,
    eligible = n >= MIN_T0,
    adf_statistic = NA_real_,
    adf_critical_05 = NA_real_,
    kpss_statistic = NA_real_,
    kpss_critical_05 = NA_real_,
    adf_reject = NA,
    kpss_reject = NA,
    assessment = "Not evaluated"
  )
  
  if (n < MIN_T0 || sd(u) == 0) {
    return(result)
  }
  
  tryCatch({
    # ADF: null hypothesis of a unit root.
    adf <- urca::ur.df(u, type = "drift", lags = 1, selectlags = "Fixed")
    
    # KPSS: null hypothesis of level stationarity.
    kpss <- urca::ur.kpss(u, type = "mu", lags = "short")
    
    result$adf_statistic <- as.numeric(adf@teststat[1, "tau2"])
    result$adf_critical_05 <- as.numeric(adf@cval["tau2", "5pct"])
    result$kpss_statistic <- as.numeric(kpss@teststat[1])
    result$kpss_critical_05 <- as.numeric(kpss@cval[1, "5pct"])
    
    result$adf_reject <- result$adf_statistic < result$adf_critical_05
    result$kpss_reject <- result$kpss_statistic > result$kpss_critical_05
    
    result$assessment <- case_when(
      result$adf_reject & !result$kpss_reject ~
        "Compatible with level stationarity",
      !result$adf_reject & result$kpss_reject ~
        "Evidence against level stationarity",
      !result$adf_reject & !result$kpss_reject ~
        "Inconclusive",
      TRUE ~ "Conflicting results"
    )
    
    result
  }, error = function(e) {
    result$assessment <- paste("Test failed:", conditionMessage(e))
    result
  })
}

################################################################################
# 2. Run tests and validate the analysis sample
################################################################################

diagnostics <- residuals %>%
  group_by(state, method) %>%
  group_modify(~ run_tests(.x$residual)) %>%
  ungroup()

eligible_by_method <- diagnostics %>%
  group_by(method) %>%
  summarise(n_states = n(), n_eligible = sum(eligible), .groups = "drop")

stopifnot(
  nrow(diagnostics) == 72L,
  all(eligible_by_method$n_states == 36L),
  all(eligible_by_method$n_eligible == 14L)
)

# Do not silently include failed or undefined tests among the eligible states.
failed <- diagnostics %>%
  filter(eligible & (is.na(adf_reject) | is.na(kpss_reject) |
                       !is.finite(adf_statistic) | !is.finite(kpss_statistic) |
                       !is.finite(adf_critical_05) | !is.finite(kpss_critical_05) |
                       startsWith(assessment, "Test failed:")))

if (nrow(failed) > 0L) {
  print(failed, n = Inf, width = Inf)
  stop("Stationarity diagnostics incomplete for at least one eligible state.")
}

################################################################################
# 3. Aggregate and export results
################################################################################

aggregate_results <- diagnostics %>%
  count(method, assessment, name = "n_states")

write.csv(diagnostics, file.path(OUT, "state_stationarity_diagnostics.csv"),
          row.names = FALSE)

write.csv(aggregate_results, file.path(OUT, "aggregate_stationarity_diagnostics.csv"),
          row.names = FALSE)

cat("\n--- STATE-SPECIFIC RESULTS ---\n")
print(diagnostics, n = Inf, width = Inf)

cat("\n--- AGGREGATE RESULTS ---\n")
print(aggregate_results, n = Inf, width = Inf)

cat("\n--- SAMPLE ELIGIBILITY ---\n")
print(table(diagnostics$method, diagnostics$eligible))

cat("\nRESULTS SAVED TO:", OUT, "\n")
