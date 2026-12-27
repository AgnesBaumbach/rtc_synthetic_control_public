################################################################################
# 04_02_augsynth_main_analysis.R
#
# Baseline Ridge ASCM analysis using the augsynth package.
#
# Analysis period: 1977–2014
# Evaluation horizon: 7–10 years after RTC adoption
#
# The sample construction follows the SCM baseline.
################################################################################


################################################################################
# 1. Load packages
################################################################################

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(ggplot2)
  library(readr)
  library(here)
  library(augsynth)
})


################################################################################
# 2. Load ASCM functions
################################################################################

source(
  here(
    "Workflow",
    "04_augsynth",
    "04_01_augsynth_functions.R"
  )
)


################################################################################
# 3. Analysis settings
################################################################################

panel_start <- 1977
panel_end <- 2014

outcome_var <- "violent_rate"
outcome_label <- "Violent Crime Rate"

specification_name <- "main_specification"


################################################################################
# 4. Output directories
################################################################################

out_graph_dir <- here(
  "Output",
  "AugSynth",
  "ASCM_plots",
  specification_name
)

out_results_dir <- here(
  "Output",
  "AugSynth",
  "ASCM_results",
  specification_name
)

dir.create(
  out_graph_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  out_results_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


################################################################################
# 5. Load analysis panel
################################################################################

panel <- readRDS(
  here("Data", "panel_spec_1a.rds")
)

required_vars <- c("state", "year", "rtc_year", outcome_var)

stopifnot(
  all(required_vars %in% names(panel)),
  !anyDuplicated(panel[c("state", "year")]),
  all(c(panel_start, panel_end) %in% panel$year)
)



################################################################################
# 6. Select treated states and horizons
################################################################################

rtc_states <- tribble(
  ~state,            ~plot_horizon,
  "alaska",          10,
  "arkansas",        10,
  "arizona",         10,
  "colorado",        10,
  "florida",         10,
  "georgia",         10,
  "idaho",           10,
  "kansas",           7,
  "kentucky",        10,
  "louisiana",       10,
  "maine",           10,
  "michigan",        10,
  "minnesota",       10,
  "missouri",        10,
  "mississippi",     10,
  "montana",         10,
  "north carolina",  10,
  "north dakota",    10,
  "nebraska",         7,
  "new mexico",      10,
  "nevada",          10,
  "ohio",            10,
  "oklahoma",        10,
  "oregon",          10,
  "pennsylvania",    10,
  "south carolina",  10,
  "south dakota",    10,
  "tennessee",       10,
  "texas",           10,
  "utah",            10,
  "virginia",        10,
  "west virginia",   10,
  "wyoming",         10
)


################################################################################
# 7. Run ASCM for all treated states
################################################################################

main_results <- vector("list", nrow(rtc_states))
names(main_results) <- rtc_states$state

for (i in seq_len(nrow(rtc_states))) {
  
  current_state <- rtc_states$state[i]
  current_horizon <- rtc_states$plot_horizon[i]
  
  message("Running ASCM - ", current_state, "...")
  
  main_results[[current_state]] <- tryCatch(
    
    run_rtc_augsynth(
      panel_full = panel,
      treat_state = current_state,
      outcome_var = outcome_var,
      outcome_label = outcome_label,
      panel_start = panel_start,
      panel_end = panel_end,
      plot_horizon = current_horizon,
      specification_name = specification_name,
      out_graph_dir = out_graph_dir
    ),
    
    error = function(e) {
      message("FAILED for ", current_state, ": ", e$message)
      
      list(
        treat_state = current_state,
        error = e$message
      )
    }
  )
}


################################################################################
# 8. Combine state-level results
################################################################################

get_result <- function(x, name) {
  if (is.null(x[[name]])) NA else x[[name]]
}

result_summary <- bind_rows(
  lapply(main_results, function(x) {
    tibble(
      analysis = specification_name,
      state = x$treat_state,
      treatment_year = get_result(x, "treatment_year"),
      treatment_year_2 = get_result(x, "treatment_year_2"),
      effect_pct = get_result(x, "effect_pct"),
      cvrmspe = get_result(x, "cvrmspe"),
      pre_rmspe = get_result(x, "pre_rmspe"),
      post_rmspe = get_result(x, "post_rmspe"),
      ratio_post_pre = get_result(x, "ratio_post_pre"),
      n_donor_states = if (is.null(x$donor_states)) NA_integer_ else length(x$donor_states),
      n_donor_states_balanced = if (is.null(x$donor_states_balanced)) NA_integer_ else length(x$donor_states_balanced),
      error = get_result(x, "error")
    )
  })
) %>%
  arrange(state)



################################################################################
# 9. Donor weights
################################################################################

weights_long <- bind_rows(
  lapply(main_results, function(x) {
    
    if (is.null(x$weights) || !is.data.frame(x$weights)) {
      return(NULL)
    }
    
    x$weights %>%
      transmute(
        analysis = specification_name,
        donor_state = state,
        state = x$treat_state,
        donor_weight = as.numeric(weight)
      )
  })
)



################################################################################
# 10. Save result tables
################################################################################

output_tables <- list(
  "ascm_results.csv" = result_summary,
  "donor_weights.csv" = weights_long
)

for (filename in names(output_tables)) {
  write_csv(
    output_tables[[filename]],
    file.path(out_results_dir, filename)
  )
}


################################################################################
# 11. Save complete results object
################################################################################

saveRDS(
  main_results,
  file.path(
    out_results_dir,
    "ascm_results_complete.rds"
  )
)
