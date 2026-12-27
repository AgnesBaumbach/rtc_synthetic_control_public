################################################################################
# 05_03_conformal_functions.R
#
# Pointwise conformal inference following
# Chernozhukov, Wüthrich and Zhu (2021).
################################################################################

################################################################################
# Confidence sets via test inversion
################################################################################

ci_rtc <- function(result, test_year, M, alpha, thetagrid){
  
  stopifnot(
    length(M) == 1L,
    M %in% c("scm", "ascm"),
    length(test_year) == 1L,
    test_year %in% result$plot_years,
    test_year >= result$treatment_year,
    length(alpha) == 1L,
    alpha > 0,
    alpha < 1,
    length(thetagrid) >= 1L,
    all(is.finite(thetagrid)),
    !anyDuplicated(thetagrid)
  )
  
  T0 <- length(result$pre_years)
  T01 <- T0 + 1L
  
  fit_years <- c(result$pre_years, test_year)
  
  p.vec <- rep(NA_real_, length(thetagrid))
  
  for (ind in seq_along(thetagrid)){
    
    p.vec[ind] <- tryCatch({
      
      if (M == "scm"){
        fit <- sc_synth(
          scm_result = result,
          fit_years = fit_years,
          test_years = test_year,
          theta0 = thetagrid[ind]
        )
      }
      
      if (M == "ascm"){
        fit <- sc_augsynth(
          ascm_result = result,
          fit_years = fit_years,
          test_years = test_year,
          theta0 = thetagrid[ind]
        )
      }
      
      u.hat <- fit$u.hat[match(fit_years, fit$years)]
      
      stopifnot(
        length(u.hat) == T01,
        all(is.finite(u.hat))
      )
      
      mean(abs(u.hat) >= abs(u.hat[T01]))
      
    }, error = function(e){
      
      message(
        "Estimation failed: ",
        M, " | ", result$treat_state,
        " | ", test_year,
        " | theta = ", thetagrid[ind],
        " | ", conditionMessage(e)
      )
      
      NA_real_
    })
  }
  
  ci <- thetagrid[which(p.vec > alpha)]
  
  return(list(
    ci = ci,
    thetagrid = thetagrid,
    p.vec = p.vec,
    failed_theta = thetagrid[is.na(p.vec)]
  ))
}