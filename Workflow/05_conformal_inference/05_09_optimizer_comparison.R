################################################################################
# 05_09_optimizer_comparison.R
#
# Comparison of numerical optimizers across computational environments
#
# Identical input matrices:
# Nevada, 2000, SCM, H0: theta = 0
################################################################################

library(Synth)
library(dplyr)


################################################################################
# 1. Settings
################################################################################

platform <- if (Sys.info()[["sysname"]] == "Darwin") {
  "mac"
} else {
  "lrz"
}

output_dir <- "Output/Conformal/numerical_diagnostics"

input_file <- file.path(output_dir, "nevada_2000_lrz.rds")


################################################################################
# 2. Load identical input matrices on both systems
################################################################################

diagnostic <- readRDS(input_file)

input <- diagnostic$input_matrices

stopifnot(
  all(vapply(
    input[c("X1", "X0", "Z1", "Z0")],
    function(x) is.matrix(x) && all(is.finite(x)),
    logical(1)
  ))
)

cat("\n--- COMPUTATIONAL ENVIRONMENT ---\n")

cat("Platform:", platform, "\n")
cat("R version:", R.version.string, "\n")
cat("Synth version:", as.character(packageVersion("Synth")), "\n")

cat("\n--- INPUT FILE HASH ---\n")
print(tools::md5sum(input_file))


################################################################################
# 3. Function for estimation with a fixed optimizer
################################################################################

run_optimizer <- function(method) {
  
  cat("\n============================================\n")
  cat("OPTIMIZER:", method, "\n")
  cat("============================================\n")
  
  start_time <- Sys.time()
  
  tryCatch({
    
    fit <- Synth::synth(
      X1 = input$X1,
      X0 = input$X0,
      Z1 = input$Z1,
      Z0 = input$Z0,
      nested = TRUE,
      optimxmethod = method,
      verbose = FALSE
    )
    
    # Calculate residuals
    
    residuals <- as.numeric(input$Z1 - input$Z0 %*% fit$solution.w)
    
    stopifnot(
      length(residuals) == nrow(input$Z1),
      all(is.finite(residuals)),
      all(is.finite(fit$solution.v)),
      all(is.finite(fit$solution.w)),
      is.finite(fit$loss.v),
      is.finite(fit$loss.w)
    )
    
    # Conformal test statistic and p-value
    
    test_statistic <- abs(tail(residuals, 1))
    p_value <- mean(abs(residuals) >= test_statistic)
    
    # Runtime
    
    runtime <- as.numeric(difftime(Sys.time(), start_time, units = "secs"))
    
    # Summary
    
    summary <- data.frame(
      platform = platform,
      requested_optimizer = method,
      loss_V = as.numeric(fit$loss.v),
      loss_W = as.numeric(fit$loss.w),
      test_statistic = test_statistic,
      p_value = p_value,
      runtime_seconds = runtime,
      successful = TRUE,
      error = NA_character_
    )
    
    return(list(
      summary = summary,
      predictor_weights = fit$solution.v,
      donor_weights = fit$solution.w,
      residuals = residuals
    ))
    
  }, error = function(e) {
    
    # Record numerical failure without terminating the comparison
    
    message("Optimization failed: ", method, " | ", conditionMessage(e))
    
    runtime <- as.numeric(difftime(Sys.time(), start_time, units = "secs"))
    
    return(list(
      summary = data.frame(
        platform = platform,
        requested_optimizer = method,
        loss_V = NA_real_,
        loss_W = NA_real_,
        test_statistic = NA_real_,
        p_value = NA_real_,
        runtime_seconds = runtime,
        successful = FALSE,
        error = conditionMessage(e)
      ),
      predictor_weights = NULL,
      donor_weights = NULL,
      residuals = NULL
    ))
  })
}


################################################################################
# 4. Estimate SCM separately using BFGS and Nelder-Mead
################################################################################

results <- list(
  BFGS = run_optimizer("BFGS"),
  Nelder_Mead = run_optimizer("Nelder-Mead")
)


################################################################################
# 5. Compare results
################################################################################

comparison <- bind_rows(lapply(results, function(x) x$summary))

cat("\n--- OPTIMIZER COMPARISON ---\n")
print(comparison, digits = 10)


################################################################################
# 6. Compare weights
################################################################################

if (all(comparison$successful)) {
  
  stopifnot(
    identical(
      rownames(results$BFGS$donor_weights),
      rownames(results$Nelder_Mead$donor_weights)
    )
  )
  
  weight_comparison <- data.frame(
    donor_id = rownames(results$BFGS$donor_weights),
    BFGS = as.numeric(results$BFGS$donor_weights),
    Nelder_Mead = as.numeric(results$Nelder_Mead$donor_weights)
  )
  
  cat("\n--- DONOR WEIGHT COMPARISON ---\n")
  print(weight_comparison)
  
} else {
  
  message("Donor weight comparison unavailable: at least one optimizer failed.")
}


################################################################################
# 7. Save results
################################################################################

saveRDS(
  results,
  file.path(output_dir, paste0("optimizer_comparison_", platform, ".rds"))
)

write.csv(
  comparison,
  file.path(output_dir, paste0("optimizer_comparison_", platform, ".csv")),
  row.names = FALSE
)

cat("\n--- OPTIMIZER DIAGNOSTIC COMPLETED ---\n")