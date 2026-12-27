###############################################################################
# 04_03_augsynth_extended_analysis.R
#
# Extended Right-to-Carry Augmented Synthetic Control Analysis
#
# Analysis period: 1977–2024
# Minimum pre-treatment period: 8 years
# Minimum post-treatment horizon: 4 years
# Maximum post-treatment horizon: 10 years
#
# Existing ASCM functions and replication scripts remain unchanged.
#
# Plots:
# - Original ASCM main plot
# - Original ASCM gap plot
# - Additional Constitutional Carry marker where applicable
###############################################################################


###############################################################################
# 1. Packages and shared functions
###############################################################################

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(readr)
  library(ggplot2)
  library(here)
  library(augsynth)
})

source(
  here(
    "Workflow",
    "04_augsynth",
    "04_01_augsynth_functions.R"
  )
)


###############################################################################
# 2. Analysis settings
###############################################################################

ANALYSIS_NAME <- "extended_2024"

PANEL_PATH <- here(
  "Data",
  "panel_spec_1a.rds"
)

PANEL_START <- 1977L
PANEL_END <- 2024L

MIN_PRE_YEARS <- 8L

MIN_PLOT_HORIZON <- 4L
MAX_PLOT_HORIZON <- 10L

OUTCOME_VAR <- "violent_rate"
OUTCOME_LABEL <- "Violent Crime Rate"

OUT_GRAPH_DIR <- here(
  "Output",
  "AugSynth",
  "ASCM_plots",
  ANALYSIS_NAME
)

OUT_RESULTS_DIR <- here(
  "Output",
  "AugSynth",
  "ASCM_results",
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


###############################################################################
# 3. Load and validate panel
###############################################################################

if (!file.exists(PANEL_PATH)) {
  stop("Panel file not found: ", PANEL_PATH)
}

panel_extended <- readRDS(PANEL_PATH)

required_columns <- c(
  "state",
  "year",
  "rtc_year",
  "rtc_year_2",
  "rtc_year_extended",
  "constitutional_carry_year",
  OUTCOME_VAR
)

missing_columns <- setdiff(
  required_columns,
  names(panel_extended)
)

if (length(missing_columns) > 0) {
  stop(
    "Missing panel columns: ",
    paste(missing_columns, collapse = ", ")
  )
}

panel_extended <- panel_extended %>%
  mutate(
    state = tolower(trimws(as.character(state))),
    year = as.integer(year),
    rtc_year = as.integer(rtc_year),
    rtc_year_extended = as.integer(rtc_year_extended),
    rtc_year_2 = as.integer(rtc_year_2),
    constitutional_carry_year = as.integer(constitutional_carry_year)
  ) %>%
  arrange(state, year)

if (!all(
  c(PANEL_START, PANEL_END) %in% panel_extended$year
)) {
  stop("Panel does not cover 1977–2024.")
}

if (anyDuplicated(
  panel_extended[c("state", "year")]
)) {
  stop("Duplicate state-year observations.")
}


###############################################################################
# 4. Extended RTC treatment years
# Use the policy coding from 01_building_full_panel.R.
# Retain the original years in the exported table. The shared ASCM function
# uses rtc_year, so replace that column in the local analysis panel only.
###############################################################################

rtc_years_extended <- panel_extended %>%
  distinct(state, rtc_year, rtc_year_extended) %>%
  transmute(
    state,
    rtc_year_original = rtc_year,
    rtc_year = rtc_year_extended
  ) %>%
  select(state, rtc_year, rtc_year_original) %>%
  arrange(state)

if (anyDuplicated(rtc_years_extended$state)) {
  stop("Inconsistent RTC years.")
}

panel_extended <- panel_extended %>%
  mutate(rtc_year = rtc_year_extended)

write_csv(
  rtc_years_extended,
  file.path(OUT_RESULTS_DIR, "rtc_years_extended.csv")
)


###############################################################################
# 5. Constitutional Carry years (plot markers only)
###############################################################################

constitutional_years <- panel_extended %>%
  distinct(state, constitutional_carry_year)

if (anyDuplicated(constitutional_years$state)) {
  stop("Inconsistent Constitutional Carry years.")
}

write_csv(
  constitutional_years,
  file.path(OUT_RESULTS_DIR, "constitutional_carry_years.csv")
)


###############################################################################
# 6. Extend original plot functions locally
#
# Keep the original plots exactly as defined in
# 04_01_augsynth_functions.R.
#
# Add only the Constitutional Carry marker.
#
# No additional plots are generated.
###############################################################################

original_plot_rtc_main_ascm <- plot_rtc_main_ascm
original_plot_rtc_gap_ascm <- plot_rtc_gap_ascm


# Helper: find Constitutional Carry year for a state.

get_constitutional_year <- function(state_name) {
  
  value <- constitutional_years %>%
    filter(state == state_name) %>%
    pull(constitutional_carry_year)
  
  if (length(value) == 0) {
    return(NA_integer_)
  }
  
  as.integer(value[1])
}


# Helper: add Constitutional Carry marker to an existing plot.

add_constitutional_marker <- function(
    p,
    plot_df,
    treat_state,
    t1 = NA_integer_) {
  
  cc_year <- get_constitutional_year(treat_state)
  
  if (is.na(cc_year)) {
    return(p)
  }
  
  if (
    cc_year < min(plot_df$year) ||
    cc_year > max(plot_df$year)
  ) {
    return(p)
  }
  
  # Avoid duplicate markers when the second RTC year
  # and Constitutional Carry year are identical.
  
  if (!is.na(t1) && cc_year == t1) {
    return(p)
  }
  
  p <- p +
    geom_vline(
      xintercept = cc_year,
      linetype = "dotdash",
      linewidth = 0.5,
      colour = "#238B45"
    )
  
  # Preserve the original caption and append the marker note.
  
  existing_caption <- p$labels$caption
  
  if (is.null(existing_caption)) {
    existing_caption <- ""
  }
  
  marker_note <- paste0(
    "Green dot-dashed line: Constitutional Carry (",
    cc_year,
    ")"
  )
  
  new_caption <- if (nzchar(existing_caption)) {
    paste(existing_caption, marker_note, sep = "\n")
  } else {
    marker_note
  }
  
  p +
    labs(caption = new_caption)
}


###############################################################################
# 6a. Main plot wrapper
###############################################################################

plot_rtc_main_ascm <- function(
    plot_df,
    treat_state,
    outcome_label,
    t0,
    t1,
    plot_horizon,
    cvrmspe,
    weights_tbl,
    panel) {
  
  p <- original_plot_rtc_main_ascm(
    plot_df = plot_df,
    treat_state = treat_state,
    outcome_label = outcome_label,
    t0 = t0,
    t1 = t1,
    plot_horizon = plot_horizon,
    cvrmspe = cvrmspe,
    weights_tbl = weights_tbl,
    panel = panel
  )
  
  add_constitutional_marker(
    p = p,
    plot_df = plot_df,
    treat_state = treat_state,
    t1 = t1
  )
}


###############################################################################
# 6b. Gap plot wrapper
###############################################################################

plot_rtc_gap_ascm <- function(
    plot_df,
    treat_state,
    t0,
    t1) {
  
  p <- original_plot_rtc_gap_ascm(
    plot_df = plot_df,
    treat_state = treat_state,
    t0 = t0,
    t1 = t1
  )
  
  add_constitutional_marker(
    p = p,
    plot_df = plot_df,
    treat_state = treat_state,
    t1 = t1
  )
}


###############################################################################
# 7. Select RTC treatment states
#
# Minimum 8 pre-treatment years.
# Minimum post-treatment horizon: 4 years.
# Maximum post-treatment horizon: 10 years.
#
# State-specific horizon:
#
# plot_horizon = min(10, 2024 - rtc_year)
###############################################################################

rtc_states_all <- rtc_years_extended %>%
  filter(!is.na(rtc_year)) %>%
  mutate(
    n_pre_years = rtc_year - PANEL_START,
    
    available_post_horizon =
      PANEL_END - rtc_year,
    
    plot_horizon = pmin(
      MAX_PLOT_HORIZON,
      available_post_horizon
    )
  )

rtc_states <- rtc_states_all %>%
  filter(
    n_pre_years >= MIN_PRE_YEARS,
    plot_horizon >= MIN_PLOT_HORIZON
  ) %>%
  transmute(
    state,
    treatment_year = rtc_year,
    plot_horizon = as.integer(plot_horizon),
    n_pre_years
  ) %>%
  arrange(treatment_year, state)

excluded_states <- rtc_states_all %>%
  filter(
    n_pre_years < MIN_PRE_YEARS |
      plot_horizon < MIN_PLOT_HORIZON
  ) %>%
  mutate(
    exclusion_reason = case_when(
      n_pre_years < MIN_PRE_YEARS ~
        "Insufficient pre-treatment years",
      
      plot_horizon < MIN_PLOT_HORIZON ~
        "Insufficient post-treatment years",
      
      TRUE ~ "Other"
    )
  )

if (nrow(rtc_states) == 0) {
  stop("No eligible RTC treatment states.")
}

write_csv(
  rtc_states,
  file.path(
    OUT_RESULTS_DIR,
    "treatment_states.csv"
  )
)

write_csv(
  excluded_states,
  file.path(
    OUT_RESULTS_DIR,
    "excluded_states.csv"
  )
)

cat(
  "\nEligible RTC treatment states:",
  nrow(rtc_states),
  "\n"
)


###############################################################################
# 8. Run Augmented Synthetic Control
#
# Uses the original run_rtc_augsynth() function.
#
# The original main and gap plots are saved automatically.
# The locally extended plot functions add CC markers.
###############################################################################

extended_results <- vector(
  "list",
  nrow(rtc_states)
)

names(extended_results) <- rtc_states$state

for (i in seq_len(nrow(rtc_states))) {
  
  current_state <- rtc_states$state[i]
  
  current_horizon <- rtc_states$plot_horizon[i]
  
  cat(
    "\nRunning extended ASCM:",
    current_state,
    "| Horizon:",
    current_horizon,
    "\n"
  )
  
  extended_results[[current_state]] <- tryCatch(
    
    run_rtc_augsynth(
      panel_full = panel_extended,
      treat_state = current_state,
      outcome_var = OUTCOME_VAR,
      outcome_label = OUTCOME_LABEL,
      panel_start = PANEL_START,
      panel_end = PANEL_END,
      plot_horizon = current_horizon,
      specification_name = ANALYSIS_NAME,
      out_graph_dir = OUT_GRAPH_DIR
    ),
    
    error = function(e) {
      
      message(
        "ASCM failed for ",
        current_state,
        ": ",
        conditionMessage(e)
      )
      
      list(
        treat_state = current_state,
        error = conditionMessage(e)
      )
    }
  )
}


###############################################################################
# 9. Results summary
###############################################################################

get_or_na <- function(x, name) {
  
  value <- x[[name]]
  
  if (
    is.null(value) ||
    length(value) == 0
  ) {
    return(NA_real_)
  }
  
  as.numeric(value[1])
}

result_summary <- bind_rows(
  lapply(
    seq_len(nrow(rtc_states)),
    function(i) {
      
      current_state <- rtc_states$state[i]
      
      x <- extended_results[[current_state]]
      
      tibble(
        analysis = ANALYSIS_NAME,
        
        state = current_state,
        
        treatment_year =
          rtc_states$treatment_year[i],
        
        treatment_year_2 =
          get_or_na(x, "treatment_year_2"),
        
        plot_horizon =
          rtc_states$plot_horizon[i],
        
        n_pre_years =
          rtc_states$n_pre_years[i],
        
        effect_pct =
          get_or_na(x, "effect_pct"),
        
        cvrmspe =
          get_or_na(x, "cvrmspe"),
        
        pre_rmspe =
          get_or_na(x, "pre_rmspe"),
        
        post_rmspe =
          get_or_na(x, "post_rmspe"),
        
        ratio_post_pre =
          get_or_na(x, "ratio_post_pre"),
        
        n_donor_states =
          if (is.null(x$donor_states)) {
            NA_integer_
          } else {
            length(x$donor_states)
          },
        
        n_donor_states_balanced =
          if (is.null(x$donor_states_balanced)) {
            NA_integer_
          } else {
            length(x$donor_states_balanced)
          },
        
        error =
          if (is.null(x$error)) {
            NA_character_
          } else {
            as.character(x$error)
          }
      )
    }
  )
) %>%
  left_join(
    constitutional_years,
    by = "state"
  ) %>%
  arrange(state)


###############################################################################
# 10. Donor weights
###############################################################################

weights_long <- bind_rows(
  lapply(
    extended_results,
    function(x) {
      
      if (
        is.null(x$weights) ||
        !is.data.frame(x$weights)
      ) {
        return(NULL)
      }
      
      x$weights %>%
        transmute(
          analysis = ANALYSIS_NAME,
          
          # Preserve donor name before assigning treated state.
          donor_state = state,
          
          state = x$treat_state,
          
          donor_weight =
            as.numeric(weight)
        )
    }
  )
)

if (nrow(weights_long) == 0) {
  
  weights_long <- tibble(
    analysis = character(),
    donor_state = character(),
    state = character(),
    donor_weight = numeric()
  )
}


###############################################################################
# 11. Save results
###############################################################################

output_tables <- list(
  "ascm_results.csv" = result_summary,
  "donor_weights.csv" = weights_long
)

for (filename in names(output_tables)) {
  
  write_csv(
    output_tables[[filename]],
    file.path(
      OUT_RESULTS_DIR,
      filename
    )
  )
}

saveRDS(
  extended_results,
  file.path(
    OUT_RESULTS_DIR,
    "ascm_results_complete.rds"
  )
)
