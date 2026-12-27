################################################################################
# 05_08_conformal_numerical_diagnostics.R
#
# Numerical reproducibility of pointwise conformal inference
# Comparison between macOS and LRZ
#
# Selected case:
# Nevada, 2000, SCM, H0: theta = 0
################################################################################

library(Synth)
library(dplyr)


################################################################################
# 1. Load original estimation functions
################################################################################

source("Workflow/05_conformal_inference/05_02_conformal_estimators.R")


################################################################################
# 2. Settings
################################################################################

selected_state <- "nevada"
test_year <- 2000L
theta0 <- 0

platform <- if (Sys.info()[["sysname"]] == "Darwin") {
  "mac"
} else {
  "lrz"
}

output_dir <- file.path("Output", "Conformal", "numerical_diagnostics")

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)


################################################################################
# 3. Load original baseline SCM results
################################################################################

scm_results <- readRDS(
  "Output/Synth/SCM_results/main_specification/scm_results_complete.rds"
)

# Helper function to retrieve the selected state

find_state_result <- function(x, state, depth = 0L) {
  
  if (!is.list(x) || is.data.frame(x) || depth > 4L) {
    return(NULL)
  }
  
  if (identical(x$treat_state, state) && !is.null(x$panel_sc)) {
    return(x)
  }
  
  for (element in x) {
    found <- find_state_result(element, state, depth + 1L)
    
    if (!is.null(found)) {
      return(found)
    }
  }
  
  return(NULL)
}

result <- find_state_result(scm_results, selected_state)

stopifnot(!is.null(result))

fit_years <- c(result$pre_years, test_year)


################################################################################
# 4. Estimation sample
################################################################################

cat("\n--- ESTIMATION SAMPLE ---\n")

cat("Platform:", platform, "\n")
cat("State:", selected_state, "\n")
cat("Treatment year:", result$treatment_year, "\n")
cat("Test year:", test_year, "\n")
cat("Hypothesized effect:", theta0, "\n")
cat("Pre-treatment years:", length(result$pre_years), "\n")
cat("Estimation periods:", length(fit_years), "\n")

cat("\nEstimation years:\n")
print(fit_years)

cat("\nDonor states:\n")
print(result$donor_states_balanced)


################################################################################
# 5. Retain intermediate estimation results
#
# The original SCM estimation procedure remains unchanged.
# Only the return object is extended.
################################################################################

sc_synth_diagnostic <- sc_synth

function_body <- as.list(body(sc_synth_diagnostic))

last_expression <- function_body[[length(function_body)]]

stopifnot(
  is.call(last_expression),
  identical(last_expression[[1]], as.name("return"))
)

function_body[[length(function_body)]] <- substitute(
  return(list(
    fit = ORIGINAL_RESULT,
    dataprep = dp_out,
    optimization = sc_out
  )),
  list(ORIGINAL_RESULT = last_expression[[2]])
)

body(sc_synth_diagnostic) <- as.call(function_body)


################################################################################
# 6. Re-estimation under the null hypothesis
################################################################################

optimization_messages <- character(0)

diagnostic <- withCallingHandlers(
  sc_synth_diagnostic(
    scm_result = result,
    fit_years = fit_years,
    test_years = test_year,
    theta0 = theta0
  ),
  message = function(m) {
    optimization_messages <<- c(
      optimization_messages,
      conditionMessage(m)
    )
  }
)

fit <- diagnostic$fit
dp <- diagnostic$dataprep
sc <- diagnostic$optimization


################################################################################
# 7. Check optimization procedure
################################################################################

cat("\n--- OPTIMIZATION MESSAGES ---\n")
print(optimization_messages)

alternative_optimizer <- any(
  grepl("Trying alternative optimizers", optimization_messages, fixed = TRUE)
)

cat("\n--- OPTIMIZER FALLBACK TRIGGERED ---\n")
print(alternative_optimizer)


################################################################################
# 8. Input matrices
################################################################################

cat("\n--- INPUT MATRIX DIMENSIONS ---\n")
print(lapply(dp[c("X1", "X0", "Z1", "Z0")], dim))


################################################################################
# 9. Predictor weights and donor weights
################################################################################

cat("\n--- PREDICTOR WEIGHTS (V) ---\n")
print(sc$solution.v)

cat("\n--- DONOR WEIGHTS (W) ---\n")
print(sc$solution.w)

cat("\n--- SUM OF DONOR WEIGHTS ---\n")
print(sum(sc$solution.w))

cat("\n--- OPTIMIZATION LOSS V ---\n")
print(sc$loss.v)

cat("\n--- OPTIMIZATION LOSS W ---\n")
print(sc$loss.w)


################################################################################
# 10. Residuals under the null hypothesis
################################################################################

u_hat <- fit$u.hat[match(fit_years, fit$years)]

stopifnot(
  length(u_hat) == length(fit_years),
  all(is.finite(u_hat))
)

test_statistic <- abs(tail(u_hat, 1))

exceeds <- abs(u_hat) >= test_statistic

residual_table <- data.frame(
  year = fit_years,
  observed = fit$y_treated[match(fit_years, fit$years)],
  synthetic = fit$y_synthetic[match(fit_years, fit$years)],
  residual = u_hat,
  absolute_residual = abs(u_hat),
  test_statistic = test_statistic,
  distance_to_threshold = abs(u_hat) - test_statistic,
  exceeds = exceeds
)

cat("\n--- RESIDUALS UNDER THE NULL ---\n")
print(residual_table, digits = 12, row.names = FALSE)


################################################################################
# 11. Conformal p-value
#
# Identical calculation to ci_rtc()
################################################################################

p_value <- mean(exceeds)

cat("\n--- CONFORMAL P-VALUE ---\n")

cat("Test statistic:", test_statistic, "\n")
cat("Number of absolute residuals at least as large as the test statistic:",
    sum(exceeds), "\n")
cat("Number of observations:", length(u_hat), "\n")
cat("P-value:", p_value, "\n")


################################################################################
# 12. Numerical tolerance diagnostic
#
# Diagnostic only.
# Does not change the original conformal inference procedure.
################################################################################

tolerances <- c(0, 1e-12, 1e-10, 1e-8, 1e-6, 1e-4)

tolerance_check <- data.frame(
  tolerance = tolerances,
  p_value = sapply(tolerances, function(tol) {
    mean(abs(u_hat) >= test_statistic - tol)
  })
)

cat("\n--- NUMERICAL TOLERANCE DIAGNOSTIC ---\n")
print(tolerance_check)


################################################################################
# 13. Software environment
################################################################################

cat("\n--- SOFTWARE ENVIRONMENT ---\n")
cat("Synth version:", as.character(packageVersion("Synth")), "\n")
print(sessionInfo())


################################################################################
# 14. Save diagnostic results
################################################################################

diagnostic_output <- list(
  platform = platform,
  state = selected_state,
  treatment_year = result$treatment_year,
  test_year = test_year,
  theta0 = theta0,
  fit_years = fit_years,
  donor_states = result$donor_states_balanced,
  input_matrices = dp[c("X1", "X0", "Z1", "Z0", "Y1plot", "Y0plot")],
  predictor_weights = sc$solution.v,
  donor_weights = sc$solution.w,
  loss_v = sc$loss.v,
  loss_w = sc$loss.w,
  residuals = residual_table,
  test_statistic = test_statistic,
  p_value = p_value,
  tolerance_check = tolerance_check,
  alternative_optimizer = alternative_optimizer,
  optimization_messages = optimization_messages,
  session_info = sessionInfo()
)

saveRDS(
  diagnostic_output,
  file.path(output_dir, paste0("nevada_2000_", platform, ".rds"))
)

write.csv(
  residual_table,
  file.path(output_dir, paste0("nevada_2000_residuals_", platform, ".csv")),
  row.names = FALSE
)

write.csv(
  tolerance_check,
  file.path(output_dir, paste0("nevada_2000_tolerance_", platform, ".csv")),
  row.names = FALSE
)


################################################################################
# 15. Final message
################################################################################

cat("\n============================================\n")
cat("DIAGNOSTIC COMPLETED\n")
cat("============================================\n")

cat("Platform:", platform, "\n")
cat("State:", selected_state, "\n")
cat("Test year:", test_year, "\n")
cat("P-value:", p_value, "\n")
cat("Optimizer fallback triggered:", alternative_optimizer, "\n")
cat("Output directory:", output_dir, "\n")