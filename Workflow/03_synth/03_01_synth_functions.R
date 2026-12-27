################################################################################
# 03_01_synth_functions.R
# This file defines functions only.
################################################################################

################################################################################
# loading packages
################################################################################

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(Synth)
  library(tibble)
  library(ggplot2)
  library(readr)
  library(here)
})


################################################################################
# helper: state abbreviations for annotations
################################################################################

state_abbrev <- c(
  setNames(state.abb, tolower(state.name)),
  "district of columbia" = "DC"
)


abbr_or_name <- function(x) {
  
  out <- unname(
    state_abbrev[tolower(x)]
  )
  
  ifelse(
    is.na(out),
    x,
    out
  )
}


################################################################################
# helper: safe division
################################################################################

safe_divide <- function(num, denom) {
  
  ifelse(
    !is.na(denom) & denom != 0,
    num / denom,
    NA_real_
  )
}


################################################################################
# helper: Donohue treatment effect
################################################################################

compute_donohue_effect <- function(
    plot_df,
    t0,
    horizon_year) {
  
  horizon_row <- plot_df %>%
    filter(year == horizon_year) %>%
    slice(1)
  
  adoption_row <- plot_df %>%
    filter(year == t0) %>%
    slice(1)
  
  if (
    nrow(horizon_row) != 1 ||
    nrow(adoption_row) != 1 ||
    is.na(horizon_row$synthetic) ||
    is.na(adoption_row$synthetic) ||
    horizon_row$synthetic <= 0 ||
    adoption_row$synthetic <= 0
  ) {
    return(NA_real_)
  }
  
  pct_horizon <-
    100 *
    (
      horizon_row$treated -
        horizon_row$synthetic
    ) /
    horizon_row$synthetic
  
  pct_adoption <-
    100 *
    (
      adoption_row$treated -
        adoption_row$synthetic
    ) /
    adoption_row$synthetic
  
  pct_horizon - pct_adoption
}


################################################################################
# helper: build notes below plot
################################################################################

build_plot_notes <- function(
    weights_tbl,
    panel,
    cvrmspe) {
  
  positive_weights <- weights_tbl %>%
    filter(w.weights > 0.0001) %>%
    transmute(
      state = tolower(state),
      weight = w.weights
    ) %>%
    arrange(desc(weight))
  
  composition_text <- if (nrow(positive_weights) > 0) {
    
    paste(
      paste0(
        abbr_or_name(positive_weights$state),
        " (",
        format(
          round(positive_weights$weight, 3),
          nsmall = 3
        ),
        ")"
      ),
      collapse = "; "
    )
    
  } else {
    
    "None"
  }
  
  donor_type <- panel %>%
    distinct(state, rtc_year) %>%
    mutate(
      state = tolower(state),
      state_abbr = abbr_or_name(state),
      label = ifelse(
        is.na(rtc_year),
        state_abbr,
        paste0(
          state_abbr,
          " (",
          as.integer(rtc_year),
          ")"
        )
      ),
      donor_group = ifelse(
        is.na(rtc_year),
        "never",
        "adopting"
      )
    ) %>%
    filter(
      state %in% positive_weights$state
    )
  
  never_text <- donor_type %>%
    filter(donor_group == "never") %>%
    pull(label)
  
  adopting_text <- donor_type %>%
    filter(donor_group == "adopting") %>%
    pull(label)
  
  c(
    "Note: DAW covariates and yearly pre-treatment outcome lags used as predictors",
    
    paste0(
      "Composition of SC: ",
      composition_text
    ),
    
    paste0(
      "CVRMSPE: ",
      format(
        round(cvrmspe, 3),
        nsmall = 3
      ),
      " (",
      nrow(positive_weights),
      " donor state",
      ifelse(
        nrow(positive_weights) == 1,
        "",
        "s"
      ),
      " with positive weight)"
    ),
    
    paste0(
      "States Never Passing RTC Laws Included in Synthetic Control: ",
      ifelse(
        length(never_text) == 0,
        "None",
        paste(
          never_text,
          collapse = ", "
        )
      )
    ),
    
    paste0(
      "RTC Adopting States Included in Synthetic Control: ",
      ifelse(
        length(adopting_text) == 0,
        "None",
        paste(
          adopting_text,
          collapse = ", "
        )
      )
    )
  )
}


################################################################################
# main plot
################################################################################

plot_rtc_main <- function(
    plot_df,
    treat_state,
    outcome_label,
    t0,
    t1,
    plot_horizon,
    cvrmspe,
    weights_tbl,
    panel) {
  
  pretty_state <-
    tools::toTitleCase(treat_state)
  
  horizon_year <-
    t0 + plot_horizon
  
  effect_pct <- compute_donohue_effect(
    plot_df = plot_df,
    t0 = t0,
    horizon_year = horizon_year
  )
  
  notes <- build_plot_notes(
    weights_tbl = weights_tbl,
    panel = panel,
    cvrmspe = cvrmspe
  )
  
  x_breaks <- sort(
    unique(
      c(
        pretty(
          c(
            min(plot_df$year),
            max(plot_df$year)
          ),
          n = 3
        ),
        t0,
        t1
      )
    )
  )
  
  x_breaks <-
    x_breaks[!is.na(x_breaks)]
  
  p <- ggplot(
    plot_df,
    aes(x = year)
  ) +
    geom_line(
      aes(
        y = treated,
        color = "Treated Unit"
      ),
      linewidth = 0.7
    ) +
    geom_line(
      aes(
        y = synthetic,
        color = "Synthetic Control Unit"
      ),
      linewidth = 0.7,
      linetype = "dashed"
    ) +
    geom_vline(
      xintercept = t0,
      linetype = "dashed",
      linewidth = 0.4
    ) +
    geom_vline(
      xintercept = t1,
      linetype = "dotted",
      linewidth = 0.4,
      na.rm = TRUE
    ) +
    scale_color_manual(
      values = c(
        "Treated Unit" = "#2F3BFF",
        "Synthetic Control Unit" = "#6BEA44"
      )
    ) +
    scale_x_continuous(
      breaks = x_breaks
    ) +
    labs(
      title = paste0(
        pretty_state,
        ": ",
        outcome_label
      ),
      subtitle = paste0(
        "Effect of ",
        t0,
        " RTC Law ",
        plot_horizon,
        " Years After Adoption: ",
        ifelse(
          is.na(effect_pct),
          "NA",
          paste0(
            format(
              round(effect_pct, 1),
              nsmall = 1
            ),
            " pp"
          )
        )
      ),
      x = NULL,
      y = paste0(
        outcome_label,
        " Per 100k Residents"
      ),
      color = NULL,
      caption = paste(
        notes,
        collapse = "\n"
      )
    ) +
    theme_classic(
      base_size = 11
    ) +
    theme(
      plot.title =
        element_text(
          hjust = 0.5,
          face = "bold"
        ),
      plot.subtitle =
        element_text(
          hjust = 0.5,
          face = "bold",
          size = 10
        ),
      legend.position =
        c(0.02, 0.98),
      legend.justification =
        c(0, 1),
      plot.caption =
        element_text(
          hjust = 0.5,
          size = 8.5,
          margin = margin(t = 12)
        ),
      plot.margin =
        margin(
          12,
          12,
          70,
          12
        )
    )
  
  invisible(p)
}


################################################################################
# gap plot
################################################################################

plot_rtc_gap <- function(
    plot_df,
    treat_state,
    t0,
    t1) {
  
  pretty_state <-
    tools::toTitleCase(treat_state)
  
  x_breaks <- sort(
    unique(
      c(
        pretty(
          c(
            min(plot_df$year),
            max(plot_df$year)
          ),
          n = 3
        ),
        t0,
        t1
      )
    )
  )
  
  x_breaks <-
    x_breaks[!is.na(x_breaks)]
  
  p <- ggplot(
    plot_df,
    aes(
      x = year,
      y = gap
    )
  ) +
    geom_hline(
      yintercept = 0,
      color = "gray50",
      linewidth = 0.4
    ) +
    geom_line(
      linewidth = 0.7,
      color = "#2F3BFF"
    ) +
    geom_vline(
      xintercept = t0,
      linetype = "dashed",
      linewidth = 0.4
    ) +
    geom_vline(
      xintercept = t1,
      linetype = "dotted",
      linewidth = 0.4,
      na.rm = TRUE
    ) +
    scale_x_continuous(
      breaks = x_breaks
    ) +
    labs(
      title = paste0(
        "Gap: ",
        pretty_state,
        " - Synthetic Control"
      ),
      x = NULL,
      y = "Gap (violent crimes per 100,000 inhabitants)"
    ) +
    theme_classic(
      base_size = 11
    ) +
    theme(
      plot.title =
        element_text(
          hjust = 0.5,
          face = "bold"
        )
    )
  
  invisible(p)
}


################################################################################
# main SCM function
################################################################################

run_rtc_synth <- function(
    panel_full,
    treat_state,
    outcome_var = "violent_rate",
    outcome_label = "Violent Crime Rate",
    panel_start = 1977,
    panel_end = 2014,
    plot_horizon = 10,
    specification_name = NULL,
    out_graph_dir) {
  
  treat_state <-
    trimws(
      tolower(
        as.character(treat_state)
      )
    )
  
  
##############################################################################
# required variables
#
# Lagged police and incarceration variables must already exist in the input
# panel. They are deliberately NOT recomputed here because the analysis period
# begins in 1977, while police_per_100k_lag for 1977 requires the 1976 value.
##############################################################################
  
  required_vars <- c(
    "state",
    "year",
    outcome_var,
    "police_per_100k_lag",
    "incarceration_per_100k_lag",
    "ethanol_pc14",
    "poverty_rate",
    "unemp_rate",
    "msa_share",
    "pcpi_real",
    "white_male_15_19",
    "white_male_20_39",
    "black_male_15_19",
    "black_male_20_39",
    "other_male_15_19",
    "other_male_20_39",
    "rtc_year",
    "rtc_year_2"
  )
  
  missing_vars <-
    setdiff(
      required_vars,
      names(panel_full)
    )
  
  if (length(missing_vars) > 0) {
    
    stop(
      "Missing required variables: ",
      paste(
        missing_vars,
        collapse = ", "
      ),
      call. = FALSE
    )
  }
  
  
##############################################################################
# restrict analysis period
#
# Donohue-style SCM analysis period: 1977-2014.
##############################################################################
  
  panel_daw <- panel_full %>%
    filter(
      year >= panel_start,
      year <= panel_end
    )
  
##############################################################################
# prepare variables
##############################################################################
  
  panel <- panel_daw %>%
    mutate(
      
      state =
        trimws(
          tolower(
            as.character(state)
          )
        ),
      
      year =
        as.integer(year),
      
      outcome =
        as.numeric(
          .data[[outcome_var]]
        ),
      
      police_per_100k_lag =
        as.numeric(
          police_per_100k_lag
        ),
      
      incarceration_per_100k_lag =
        as.numeric(
          incarceration_per_100k_lag
        ),
      
      ethanol_pc14 =
        as.numeric(
          ethanol_pc14
        ),
      
      poverty_rate =
        as.numeric(
          poverty_rate
        ),
      
      unemp_rate =
        as.numeric(
          unemp_rate
        ),
      
      msa_share =
        as.numeric(
          msa_share
        ),
      
      pcpi_real =
        as.numeric(
          pcpi_real
        ),
      
      white_male_15_19 =
        as.numeric(
          white_male_15_19
        ),
      
      white_male_20_39 =
        as.numeric(
          white_male_20_39
        ),
      
      black_male_15_19 =
        as.numeric(
          black_male_15_19
        ),
      
      black_male_20_39 =
        as.numeric(
          black_male_20_39
        ),
      
      other_male_15_19 =
        as.numeric(
          other_male_15_19
        ),
      
      other_male_20_39 =
        as.numeric(
          other_male_20_39
        ),
      
      rtc_year =
        as.numeric(
          rtc_year
        ),
      
      rtc_year_2 =
        as.numeric(
          rtc_year_2
        )
      
    ) %>%
    arrange(
      state,
      year
    ) %>%
    filter(
      !is.na(state),
      !is.na(year),
      !is.na(outcome)
    )
  
  
##############################################################################
# identify treatment year
##############################################################################
  
  if (
    !(treat_state %in% unique(panel$state))
  ) {
    
    stop(
      "Treatment state not found in panel: ",
      treat_state,
      call. = FALSE
    )
  }
  
  
  t0 <- panel %>%
    filter(
      state == treat_state
    ) %>%
    summarise(
      rtc_year =
        unique(
          na.omit(rtc_year)
        )[1]
    ) %>%
    pull(rtc_year)
  
  
  if (
    length(t0) == 0 ||
    is.na(t0)
  ) {
    
    stop(
      "No rtc_year found for treatment state: ",
      treat_state,
      call. = FALSE
    )
  }
  
  
  t1 <- panel %>%
    filter(
      state == treat_state
    ) %>%
    summarise(
      rtc_year_2 =
        unique(
          na.omit(rtc_year_2)
        )[1]
    ) %>%
    pull(rtc_year_2)
  
  
  if (length(t1) == 0) {
    t1 <- NA_real_
  }
  
  
  t0 <-
    as.integer(
      t0
    )
  
  
  if (!is.na(t1)) {
    
    t1 <-
      as.integer(
        t1
      )
  }
  
  
##############################################################################
# define periods
#
# pre_years:
# 1977 through the year immediately preceding RTC adoption.
#
# plot_years:
# 1977 through the selected post-treatment evaluation horizon.
##############################################################################
  
  pre_years <-
    panel_start:(t0 - 1)
  
  
  plot_years <-
    panel_start:(t0 + plot_horizon)
  
  
  cutoff_year <-
    t0 + plot_horizon
  
  
  if (t0 - panel_start < 3) {
    
    stop(
      "Pre-treatment period too short for state: ",
      treat_state,
      call. = FALSE
    )
  }
  
  
  if (max(plot_years) > panel_end) {
    
    stop(
      "Requested post-treatment horizon exceeds panel_end for state: ",
      treat_state,
      ". Horizon year = ",
      max(plot_years),
      ", panel_end = ",
      panel_end,
      call. = FALSE
    )
  }
  
  
  panel <- panel %>%
    filter(
      year %in% plot_years
    )
  
  
##############################################################################
# donor pool
#
# Donors are states that:
# - are not the treated state; and
# - never adopt RTC, or adopt only after the complete evaluation horizon.
##############################################################################
  
  donors <- panel %>%
    distinct(
      state,
      rtc_year
    ) %>%
    filter(
      state != treat_state
    ) %>%
    filter(
      is.na(rtc_year) |
        rtc_year > cutoff_year
    ) %>%
    pull(state)
  
  
  if (length(donors) < 2) {
    
    stop(
      "Too few donor states available for: ",
      treat_state,
      call. = FALSE
    )
  }
  
  
##############################################################################
# numeric IDs
##############################################################################
  
  id_map <- panel %>%
    distinct(state) %>%
    arrange(state) %>%
    mutate(
      state_id = row_number()
    )
  
  
  panel <- panel %>%
    left_join(
      id_map,
      by = "state"
    )
  
  
  treat_id <- id_map %>%
    filter(
      state == treat_state
    ) %>%
    pull(state_id)
  
  
  control_ids <- id_map %>%
    filter(
      state %in% donors
    ) %>%
    pull(state_id)
  
  
  if (length(treat_id) != 1) {
    
    stop(
      "Treatment ID problem for: ",
      treat_state,
      call. = FALSE
    )
  }
  
  
  if (length(control_ids) < 2) {
    
    stop(
      "Too few control IDs for: ",
      treat_state,
      call. = FALSE
    )
  }
  
  
##############################################################################
# balanced units
#
# Require complete outcome observations over the complete plot period.
##############################################################################
  
  panel_sc <- as.data.frame(
    panel
  ) %>%
    subset(
      state_id %in%
        c(
          treat_id,
          control_ids
        )
    )
  
  
  panel_sc$state_id <-
    as.numeric(
      panel_sc$state_id
    )
  
  
  keep_ids <- panel_sc %>%
    group_by(
      state_id
    ) %>%
    summarise(
      n_years =
        n_distinct(
          year
        ),
      .groups = "drop"
    ) %>%
    filter(
      n_years ==
        length(
          plot_years
        )
    ) %>%
    pull(
      state_id
    )
  
  
  if (!(treat_id %in% keep_ids)) {
    
    stop(
      "Treatment state does not have balanced plot-period data: ",
      treat_state,
      call. = FALSE
    )
  }
  
  
  control_ids_bal <-
    intersect(
      control_ids,
      keep_ids
    )
  
  
  if (length(control_ids_bal) < 2) {
    
    stop(
      "Too few balanced donor states for: ",
      treat_state,
      call. = FALSE
    )
  }
  
  
  panel_sc <- panel_sc %>%
    subset(
      state_id %in%
        c(
          treat_id,
          control_ids_bal
        )
    )
  
  
##############################################################################
# Predictors
#
# Outcome:
# each annual violent-crime value is entered separately from 1977 through
# the final pre-treatment year.
#
# Police:
# one-year lag is available from 1977 because it was constructed before
# restricting the panel; therefore PoliceLag_1977 = Police_1976.
#
# Incarceration:
# incarceration data begin in 1978, so the first genuine one-year lag is
# available in 1979; therefore incarceration predictors start in 1979.
#
# Remaining DAW covariates:
# averaged over the complete available pre-treatment period beginning 1977.
##############################################################################
  
  
  outcome_predictors <- lapply(
    pre_years,
    function(y) {
      
      list(
        "outcome",
        y,
        "mean"
      )
    }
  )
  
  
  police_lag_years <-
    pre_years
  
  
  incar_years <-
    pre_years[
      pre_years >= 1979
    ]
  
  
  if (length(incar_years) == 0) {
    
    stop(
      "No valid pre-treatment years available for incarceration lag for state: ",
      treat_state,
      call. = FALSE
    )
  }
  
  
# Keep the predictor order identical to the original specification.
  daw_predictors <- c(
    list(
      list("police_per_100k_lag", police_lag_years, "mean"),
      list("incarceration_per_100k_lag", incar_years, "mean")
    ),
    lapply(
      c(
        "ethanol_pc14",
        "poverty_rate",
        "unemp_rate",
        "msa_share",
        "pcpi_real",
        "white_male_15_19",
        "white_male_20_39",
        "black_male_15_19",
        "black_male_20_39",
        "other_male_15_19",
        "other_male_20_39"
      ),
      function(variable) list(variable, pre_years, "mean")
    )
  )


  sp_list <-
    c(
      outcome_predictors,
      daw_predictors
    )
  
  
##############################################################################
# dataprep
##############################################################################
  
  dp_out <- dataprep(
    
    foo =
      panel_sc,
    
    predictors =
      c(),
    
    predictors.op =
      "mean",
    
    time.predictors.prior =
      pre_years,
    
    special.predictors =
      sp_list,
    
    dependent =
      "outcome",
    
    unit.variable =
      "state_id",
    
    time.variable =
      "year",
    
    treatment.identifier =
      treat_id,
    
    controls.identifier =
      control_ids_bal,
    
    time.optimize.ssr =
      pre_years,
    
    time.plot =
      plot_years
  )
  
  
##############################################################################
# Synth
##############################################################################
  
  sc_out <- synth(
    dp_out,
    nested = TRUE,
    verbose = FALSE
  )
  
  
##############################################################################
# donor weights
##############################################################################
  
  tab_w <- synth.tab(
    dataprep.res = dp_out,
    synth.res = sc_out
  )$tab.w
  
  
  tab_w_named <- tab_w %>%
    left_join(
      id_map,
      by = c(
        "unit.numbers" =
          "state_id"
      )
    ) %>%
    arrange(
      desc(
        w.weights
      )
    )
  
  
##############################################################################
# treated and synthetic paths
##############################################################################
  
  y_treated <-
    as.numeric(
      dp_out$Y1plot
    )
  
  
  y_synth <-
    as.numeric(
      dp_out$Y0plot %*%
        sc_out$solution.w
    )
  
  
  years_plot <-
    dp_out$tag$time.plot
  
  
  plot_df <- tibble(
    year = years_plot,
    treated = y_treated,
    synthetic = y_synth,
    gap = treated - synthetic
  )
  
  
##############################################################################
# fit statistics
##############################################################################
  
  pre_df <- plot_df %>%
    filter(
      year < t0
    )
  
  
  post_df <- plot_df %>%
    filter(
      year >= t0
    )
  
  
  pre_rmspe <-
    sqrt(
      mean(
        pre_df$gap^2,
        na.rm = TRUE
      )
    )
  
  
  post_rmspe <-
    sqrt(
      mean(
        post_df$gap^2,
        na.rm = TRUE
      )
    )
  
  
  ratio_post_pre <-
    safe_divide(
      post_rmspe,
      pre_rmspe
    )
  
  
  mean_pre <-
    mean(
      pre_df$treated,
      na.rm = TRUE
    )
  
  
  cvrmspe <-
    safe_divide(
      pre_rmspe,
      mean_pre
    )
  
  
##############################################################################
# treatment effect
##############################################################################
  
  
  horizon_year <-
    t0 + plot_horizon
  
  
  effect_pct <-
    compute_donohue_effect(
      plot_df = plot_df,
      t0 = t0,
      horizon_year = horizon_year
    )
  
  
##############################################################################
# create and save plots
##############################################################################
  
  if (
    missing(out_graph_dir) ||
    is.null(out_graph_dir)
  ) {
    
    stop(
      "out_graph_dir must be supplied.",
      call. = FALSE
    )
  }
  
  
  dir.create(
    out_graph_dir,
    recursive = TRUE,
    showWarnings = FALSE
  )
  
  
  p1 <- plot_rtc_main(
    plot_df = plot_df,
    treat_state = treat_state,
    outcome_label = outcome_label,
    t0 = t0,
    t1 = t1,
    plot_horizon = plot_horizon,
    cvrmspe = cvrmspe,
    weights_tbl = tab_w_named,
    panel = panel
  )
  
  
  p2 <- plot_rtc_gap(
    plot_df = plot_df,
    treat_state = treat_state,
    t0 = t0,
    t1 = t1
  )
  
  
  state_file <-
    gsub(
      " ",
      "_",
      treat_state
    )
  
  
  spec_file <- ifelse(
    is.null(
      specification_name
    ),
    "",
    paste0(
      specification_name,
      "_"
    )
  )
  
  
  main_plot_file <-
    file.path(
      out_graph_dir,
      paste0(
        spec_file,
        state_file,
        ".png"
      )
    )
  
  
  gap_plot_file <-
    file.path(
      out_graph_dir,
      paste0(
        spec_file,
        state_file,
        "_gap.png"
      )
    )
  
  
  ggsave(
    filename = main_plot_file,
    plot = p1,
    width = 8,
    height = 8,
    dpi = 300
  )
  
  
  ggsave(
    filename = gap_plot_file,
    plot = p2,
    width = 8,
    height = 5,
    dpi = 300
  )
  
  
##############################################################################
# return results
##############################################################################
  
  list(
    
    treat_state =
      treat_state,
    
    treatment_year =
      t0,
    
    treatment_year_2 =
      t1,
    
    pre_years =
      pre_years,
    
    police_lag_years =
      police_lag_years,
    
    incarceration_lag_years =
      incar_years,
    
    plot_years =
      plot_years,
    
    donor_states =
      donors,
    
    donor_states_balanced =
      id_map %>%
      filter(
        state_id %in%
          control_ids_bal
      ) %>%
      pull(
        state
      ),
    
    id_map =
      id_map,
    
    panel_used =
      panel,
    
    panel_sc =
      panel_sc,
    
    weights =
      tab_w_named,
    
    plot_df =
      plot_df,
    
    effect_pct =
      effect_pct,
    
    cvrmspe =
      cvrmspe,
    
    pre_rmspe =
      pre_rmspe,
    
    post_rmspe =
      post_rmspe,
    
    ratio_post_pre =
      ratio_post_pre,
    
    main_plot_file =
      main_plot_file,
    
    gap_plot_file =
      gap_plot_file
  )
}