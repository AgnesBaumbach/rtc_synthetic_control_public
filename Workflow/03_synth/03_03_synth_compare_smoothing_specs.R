################################################################################
# 03_03_synth_compare_smoothing_specs.R
#
# Sensitivity analysis for alternative preprocessing specifications
# using the Synth package.
#
# Specification 1a serves as the reference specification.
################################################################################

################################################################################
# loading packages
################################################################################

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(readr)
  library(here)
})

################################################################################
# load Synth functions
################################################################################

source(
  here(
    "Workflow",
    "03_synth",
    "03_01_synth_functions.R"
  )
)

################################################################################
# analysis settings
################################################################################

################################################################################
# Analysis period
################################################################################

PANEL_START <- 1977
PANEL_END   <- 2014


################################################################################
# Outcome
################################################################################

OUTCOME_VAR <-
  "violent_rate"

OUTCOME_LABEL <-
  "Violent Crime Rate"


################################################################################
# Baseline specification
#
# All alternative smoothing specifications are compared to spec_1a.
################################################################################

BASELINE_SPEC <-
  "spec_1a"


################################################################################
# output paths
################################################################################

OUT_GRAPH_DIR <- here(
  "Output",
  "Synth",
  "SCM_plots",
  "Smoothing_specs"
)

OUT_RESULTS_DIR <- here(
  "Output",
  "Synth",
  "SCM_results",
  "Smoothing_specs"
)


dir.create(
  OUT_GRAPH_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  OUT_RESULTS_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)


################################################################################
# panel paths
################################################################################

panel_paths <- c(
  
  spec_1a =
    here(
      "Data",
      "panel_spec_1a.rds"
    ),
  
  spec_1b =
    here(
      "Data",
      "panel_spec_1b.rds"
    ),
  
  spec_1c =
    here(
      "Data",
      "panel_spec_1c.rds"
    ),
  
  spec_2 =
    here(
      "Data",
      "panel_spec_2.rds"
    ),
  
  spec_3 =
    here(
      "Data",
      "panel_spec_3.rds"
    ),
  
  spec_4 =
    here(
      "Data",
      "panel_spec_4.rds"
    )
)


################################################################################
# check whether all panel files exist
################################################################################

panel_paths <- panel_paths[names(panel_paths) != BASELINE_SPEC]

missing_files <-
  panel_paths[
    !file.exists(
      panel_paths
    )
  ]


if (length(missing_files) > 0) {
  
  stop(
    "Missing panel files: ",
    paste(
      missing_files,
      collapse = ", "
    ),
    call. = FALSE
  )
}


################################################################################
# read panels
################################################################################

panels <- lapply(
  
  panel_paths,
  
  function(path) {
    
    readRDS(
      path
    ) %>%
      mutate(
        
        state =
          trimws(
            tolower(
              as.character(state)
            )
          ),
        
        year =
          as.integer(year)
        
      ) %>%
      arrange(
        state,
        year
      )
  }
)


################################################################################
# treatment states and post-treatment horizons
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
# run all states for all smoothing specifications
################################################################################

all_results <- list(
  spec_1a = readRDS(here(
    "Output", "Synth", "SCM_results", "main_specification",
    "scm_results_complete.rds"
  ))
)

for (spec_name in names(panels)) {
  
  message("\nRunning specification: ", spec_name)
  
  
  current_panel <-
    panels[[spec_name]]
  
  
  spec_results <-
    vector(
      "list",
      nrow(rtc_states)
    )
  
  
  names(spec_results) <-
    rtc_states$state
  
  
  for (i in seq_len(nrow(rtc_states))) {
    
    current_state <-
      rtc_states$state[i]
    
    current_horizon <-
      rtc_states$plot_horizon[i]
    
    
    message(
      "Running ",
      spec_name,
      " - ",
      current_state,
      "..."
    )
    
    
    spec_results[[current_state]] <-
      tryCatch(
        
        run_rtc_synth(
          
          panel_full =
            current_panel,
          
          treat_state =
            current_state,
          
          outcome_var =
            OUTCOME_VAR,
          
          outcome_label =
            OUTCOME_LABEL,
          
          panel_start =
            PANEL_START,
          
          panel_end =
            PANEL_END,
          
          plot_horizon =
            current_horizon,
          
          specification_name =
            spec_name,
          
          out_graph_dir =
            OUT_GRAPH_DIR
        ),
        
        
        error = function(e) {
          
          message(
            "FAILED for ",
            spec_name,
            " - ",
            current_state,
            ": ",
            e$message
          )
          
          
          list(
            treat_state =
              current_state,
            
            error =
              e$message
          )
        }
      )
  }
  
  
  all_results[[spec_name]] <-
    spec_results
}


################################################################################
# Combine state-level results
################################################################################

get_result <- function(x, name) {
  if (is.null(x[[name]])) NA else x[[name]]
}

result_summary_all <- bind_rows(lapply(names(all_results), function(spec_name) {
  bind_rows(lapply(all_results[[spec_name]], function(x) {
    tibble(
      specification = spec_name,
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
  }))
})) %>%
  arrange(state, specification)

################################################################################
# Donor weights
################################################################################

weights_long <- bind_rows(lapply(names(all_results), function(spec_name) {
  bind_rows(lapply(all_results[[spec_name]], function(x) {
    if (is.null(x$weights) || !is.data.frame(x$weights)) return(NULL)

    x$weights %>%
      transmute(
        specification = spec_name,
        donor_state = state,
        state = x$treat_state,
        donor_weight = as.numeric(w.weights)
      )
  }))
})) %>%
  arrange(state, specification, desc(donor_weight))

################################################################################
# Compare treatment effects and pre-treatment fit with specification 1a
################################################################################

baseline_effects <- result_summary_all %>%
  filter(specification == BASELINE_SPEC) %>%
  select(state, baseline_effect_pct = effect_pct,
         baseline_pre_rmspe = pre_rmspe)

comparison_vs_baseline <- result_summary_all %>%
  left_join(baseline_effects, by = "state") %>%
  mutate(
    effect_change_pp = effect_pct - baseline_effect_pct,
    abs_effect_change_pp = abs(effect_change_pp),
    pre_rmspe_change = pre_rmspe - baseline_pre_rmspe
  )

################################################################################
# Specification metadata and summary
################################################################################

spec_metadata <- tribble(
  
  ~specification,
  ~smoothing_scope,
  ~implementation,
  ~threshold_rule,
  
  "spec_1a",
  "Coverage only",
  "Non-recursive",
  "50% hard; 60% warning; 25% drop",
  
  "spec_1b",
  "Coverage only",
  "Non-recursive",
  "50% hard; 70% warning; 25% drop",
  
  "spec_1c",
  "Coverage only",
  "Non-recursive",
  "50% hard; 80% warning; 25% drop",
  
  "spec_2",
  "Coverage only",
  "Recursive",
  "50% hard; 60% warning; 25% drop",
  
  "spec_3",
  "Coverage and direct covariate smoothing",
  "Non-recursive",
  "50% hard; 60% warning; 25% drop",
  
  "spec_4",
  "Coverage and direct covariate smoothing",
  "Recursive",
  "50% hard; 60% warning; 25% drop"
)


median_or_na <- function(x) {
  if (all(is.na(x))) NA_real_ else median(x, na.rm = TRUE)
}

max_or_na <- function(x) {
  if (all(is.na(x))) NA_real_ else max(x, na.rm = TRUE)
}

spec_change_summary <- comparison_vs_baseline %>%
  group_by(specification) %>%
  summarise(
    n_states_estimated = sum(is.na(error)),
    n_effects_available = sum(!is.na(effect_pct)),
    n_effect_comparisons = sum(!is.na(effect_change_pp)),
    median_abs_effect_change_pp = median_or_na(abs_effect_change_pp),
    max_abs_effect_change_pp = max_or_na(abs_effect_change_pp),
    .groups = "drop"
  )

spec_summary <- spec_metadata %>%
  left_join(spec_change_summary, by = "specification")

################################################################################
# State-level table for the appendix
################################################################################

state_effect_pre_rmspe <- result_summary_all %>%
  mutate(
    effect_pre_rmspe = if_else(
      is.na(effect_pct) | is.na(pre_rmspe),
      NA_character_,
      sprintf("%.2f / %.3f", effect_pct, pre_rmspe)
    )
  ) %>%
  select(state, specification, effect_pre_rmspe) %>%
  pivot_wider(names_from = specification, values_from = effect_pre_rmspe) %>%
  select(state, all_of(names(all_results))) %>%
  arrange(state)

################################################################################
# Save results
################################################################################

output_tables <- list(
  "scm_results_all_specs.csv" = result_summary_all,
  "donor_weights_all_specs.csv" = weights_long,
  "state_comparison_vs_spec_1a.csv" = comparison_vs_baseline,
  "specification_summary.csv" = spec_summary,
  "state_effect_pre_rmspe.csv" = state_effect_pre_rmspe
)

for (filename in names(output_tables)) {
  write_csv(output_tables[[filename]], file.path(OUT_RESULTS_DIR, filename))
}

saveRDS(all_results, file.path(OUT_RESULTS_DIR, "scm_results_all_specs.rds"))

print(spec_summary, width = Inf)