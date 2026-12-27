################################################################################
# 03_02_synth_main_analysis.R
#
# Main synthetic-control analysis using the Synth package.
#
# Uses the reusable functions defined in:
# 03_01_synth_functions.R
#
# One input panel is selected at the top of this file.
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

PANEL_PATH <- here(
  "Data",
  "panel_spec_1a.rds"
)

ANALYSIS_NAME <- "main_specification"

PANEL_START <- 1977
PANEL_END   <- 2014

OUTCOME_VAR   <- "violent_rate"
OUTCOME_LABEL <- "Violent Crime Rate"

################################################################################
# output paths
################################################################################

OUT_GRAPH_DIR <- here(
  "Output",
  "Synth",
  "SCM_plots",
  ANALYSIS_NAME
)

OUT_RESULTS_DIR <- here(
  "Output",
  "Synth",
  "SCM_results",
  ANALYSIS_NAME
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
# check and load panel
################################################################################

if (!file.exists(PANEL_PATH)) {
  
  stop(
    "Panel file not found: ",
    PANEL_PATH,
    call. = FALSE
  )
}


panel_main <- readRDS(
  PANEL_PATH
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

################################################################################
# treatment states and horizons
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
# run Synth for all treatment states
################################################################################

main_results <- vector(
  "list",
  nrow(rtc_states)
)

names(main_results) <-
  rtc_states$state


for (i in seq_len(nrow(rtc_states))) {
  
  current_state <-
    rtc_states$state[i]
  
  current_horizon <-
    rtc_states$plot_horizon[i]
  
  
  message("")
  
  message(
    "Running ",
    ANALYSIS_NAME,
    " - ",
    current_state,
    "..."
  )
  
  
  main_results[[current_state]] <-
    tryCatch(
      
      run_rtc_synth(
        panel_full =
          panel_main,
        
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
          ANALYSIS_NAME,
        
        out_graph_dir =
          OUT_GRAPH_DIR
      ),
      
      
      error = function(e) {
        
        message(
          "FAILED for ",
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

################################################################################
# combine state-level results
################################################################################

result_summary <- bind_rows(
  
  lapply(
    main_results,
    
    function(x) {
      
      tibble(
        analysis =
          ANALYSIS_NAME,
        
        state =
          x$treat_state,
        
        treatment_year =
          ifelse(
            is.null(x$treatment_year),
            NA_integer_,
            x$treatment_year
          ),
        
        treatment_year_2 =
          ifelse(
            is.null(x$treatment_year_2),
            NA_integer_,
            x$treatment_year_2
          ),
        
        effect_pct =
          ifelse(
            is.null(x$effect_pct),
            NA_real_,
            x$effect_pct
          ),
        
        cvrmspe =
          ifelse(
            is.null(x$cvrmspe),
            NA_real_,
            x$cvrmspe
          ),
        
        pre_rmspe =
          ifelse(
            is.null(x$pre_rmspe),
            NA_real_,
            x$pre_rmspe
          ),
        
        post_rmspe =
          ifelse(
            is.null(x$post_rmspe),
            NA_real_,
            x$post_rmspe
          ),
        
        ratio_post_pre =
          ifelse(
            is.null(x$ratio_post_pre),
            NA_real_,
            x$ratio_post_pre
          ),
        
        n_donor_states =
          ifelse(
            is.null(x$donor_states),
            NA_integer_,
            length(
              x$donor_states
            )
          ),
        
        n_donor_states_balanced =
          ifelse(
            is.null(
              x$donor_states_balanced
            ),
            NA_integer_,
            length(
              x$donor_states_balanced
            )
          ),
        
        error =
          ifelse(
            is.null(x$error),
            NA_character_,
            x$error
          )
      )
    }
  )
) %>%
  arrange(state)

################################################################################
# donor weights
################################################################################

weights_long <- bind_rows(
  
  lapply(
    main_results,
    
    function(x) {
      
      if (
        is.null(x$weights) ||
        !is.data.frame(x$weights)
      ) {
        return(NULL)
      }
      
      
      x$weights %>%
        transmute(
          analysis =
            ANALYSIS_NAME,
          
          donor_state =
            state,
          
          state =
            x$treat_state,
          
          donor_weight =
            as.numeric(w.weights)
        )
    }
  )
)

################################################################################
# save result tables
################################################################################

output_tables <- list(
  "scm_results.csv" = result_summary,
  "donor_weights.csv" = weights_long
)

for (filename in names(output_tables)) {
  write_csv(
    output_tables[[filename]],
    file.path(OUT_RESULTS_DIR, filename)
  )
}

################################################################################
# save complete results object
################################################################################

saveRDS(
  main_results,
  file.path(
    OUT_RESULTS_DIR,
    "scm_results_complete.rds"
  )
)

################################################################################
# print results
################################################################################

print(
  as_tibble(result_summary),
  n = Inf
)