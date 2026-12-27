################################################################################
# 04_01_augsynth_functions.R
#
# Reusable helper and estimation functions for RTC synthetic-control analyses
# implemented with the Augmented Synthetic Control Method (ASCM).
#
# The sample construction is deliberately kept parallel to
# 03_01_synth_functions.R:
#
# - same analysis period
# - same treated state
# - same treatment year
# - same pre-treatment period
# - same evaluation horizon
# - same donor-pool rule
# - same balanced-panel rule
# - same outcome information
# - same DAW covariate information
#
# The estimation method differs:
#
# SCM:
#   Synth::dataprep() + Synth::synth()
#
# ASCM:
#   augsynth::augsynth(..., progfunc = "Ridge", scm = TRUE)
#
# This file defines functions only.
################################################################################

################################################################################
# loading packages
################################################################################

# install.packages("pak")
# pak::pak("ebenmichael/augsynth")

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
# helper: state abbreviations
################################################################################

state_abbrev <- c(setNames(state.abb, tolower(state.name)), "district of columbia" = "DC")

abbr_or_name_ascm <- function(x) {
  out <- unname(state_abbrev[tolower(x)])
  
  ifelse(is.na(out), x, out)
}

# helper: safe division

safe_divide_ascm <- function(num, denom) {
  ifelse(!is.na(denom) & denom != 0, num / denom, NA_real_)
}

# helper: safe mean

mean_or_na <- function(x) {
  x <- x[!is.na(x)]
  
  if (length(x) == 0) {
    return(NA_real_)
  }
  
  mean(x)
}

# helper: Donohue treatment effect

compute_donohue_effect_ascm <- function(plot_df, t0,
                                        horizon_year) {
  horizon_row <- plot_df %>%
    filter(year == horizon_year) %>%
    slice(1)
  
  adoption_row <- plot_df %>%
    filter(year == t0) %>%
    slice(1)
  
  if (nrow(horizon_row) != 1 || nrow(adoption_row) != 1 || is.na(horizon_row$synthetic) ||
      is.na(adoption_row$synthetic) || horizon_row$synthetic <= 0 || adoption_row$synthetic <= 0
  ) {
    return(NA_real_)
  }
  
  pct_horizon <- 100 * (horizon_row$treated - horizon_row$synthetic) / horizon_row$synthetic
  
  pct_adoption <- 100 * (adoption_row$treated - adoption_row$synthetic) / adoption_row$synthetic
  
  pct_horizon - pct_adoption
}

# helper: notes below ASCM plot

build_plot_notes_ascm <- function(weights_tbl, panel,
                                  cvrmspe) {
  nonzero_weights <- weights_tbl %>%
    filter(abs(weight) > 0.0001) %>%
    mutate(state = tolower(state)) %>%
    arrange(desc(abs(weight)))
  
  composition_text <- if (nrow(nonzero_weights) > 0) {
    paste(
      paste0(abbr_or_name_ascm(nonzero_weights$state), " (",
             format(round(nonzero_weights$weight, 3), nsmall = 3), ")"),
      collapse = "; "
    )
  } else {
    "None"
  }
  
  donor_type <- panel %>%
    distinct(state, rtc_year) %>%
    mutate(
      state = tolower(state),
      state_abbr = abbr_or_name_ascm(state),
      label = ifelse(is.na(rtc_year), state_abbr,
                     paste0(state_abbr, " (", as.integer(rtc_year), ")")),
      donor_group = ifelse(is.na(rtc_year), "never", "adopting")
    ) %>%
    filter(state %in% nonzero_weights$state)
  
  never_text <- donor_type %>%
    filter(donor_group == "never") %>%
    pull(label)
  
  adopting_text <- donor_type %>%
    filter(donor_group == "adopting") %>%
    pull(label)
  
  c(
    paste0("Note: Ridge Augmented Synthetic Control; ",
           "yearly pre-treatment outcomes and DAW covariates used"),
    paste0("Composition of ASCM: ", composition_text),
    paste0("CVRMSPE: ", format(round(cvrmspe, 3), nsmall = 3), " (",
           nrow(nonzero_weights), " donor state",
           ifelse(nrow(nonzero_weights) == 1, "", "s"),
           " with non-zero augmented weight)"),
    paste0("States Never Passing RTC Laws Included in ASCM: ",
           ifelse(length(never_text) == 0, "None", paste(never_text, collapse = ", "))),
    paste0("RTC Adopting States Included in ASCM: ",
           ifelse(length(adopting_text) == 0, "None", paste(adopting_text, collapse = ", ")))
  )
}

################################################################################
# main plot
################################################################################

plot_rtc_main_ascm <- function(plot_df, treat_state, outcome_label, t0, t1, plot_horizon,
                               cvrmspe, weights_tbl,
                               panel) {
  pretty_state <- tools::toTitleCase(treat_state)
  
  horizon_year <- t0 + plot_horizon
  
  effect_pct <- compute_donohue_effect_ascm(plot_df = plot_df, t0 = t0,
                                            horizon_year = horizon_year)
  
  notes <- build_plot_notes_ascm(weights_tbl = weights_tbl, panel = panel, cvrmspe = cvrmspe)
  
  x_breaks <- sort(unique(c(pretty(c(min(plot_df$year), max(plot_df$year)), n = 3), t0, t1)))
  
  x_breaks <- x_breaks[!is.na(x_breaks)]
  
  p <- ggplot(plot_df, aes(x = year)) +
    geom_line(aes(y = treated, color = "Treated Unit"), linewidth = 0.7) +
    geom_line(aes(y = synthetic, color = "Augmented Synthetic Control"), linewidth = 0.7,
              linetype = "dashed") +
    geom_vline(xintercept = t0, linetype = "dashed", linewidth = 0.4) +
    geom_vline(xintercept = t1, linetype = "dotted", linewidth = 0.4, na.rm = TRUE) +
    scale_color_manual(values = c("Treated Unit" = "#2F3BFF",
                                  "Augmented Synthetic Control" = "#6BEA44")) +
    scale_x_continuous(breaks = x_breaks) +
    labs(
      title = paste0(pretty_state, ": ", outcome_label),
      subtitle = paste0(
        "Effect of ", t0, " RTC Law ", plot_horizon, " Years After Adoption: ",
        ifelse(is.na(effect_pct), "NA",
               paste0(format(round(effect_pct, 1), nsmall = 1), " pp"))
      ),
      x = NULL,
      y = paste0(outcome_label, " Per 100k Residents"),
      color = NULL,
      caption = paste(unlist(strwrap(notes, width = 125)), collapse = "\n")
    ) +
    theme_classic(base_size = 11) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold"),
      plot.subtitle = element_text(hjust = 0.5, face = "bold", size = 10),
      legend.position = c(0.02, 0.98),
      legend.justification = c(0, 1),
      plot.caption = element_text(hjust = 0.5, size = 8.5, lineheight = 1.1,
                                  margin = margin(t = 12)),
      plot.caption.position = "plot",
      plot.margin = margin(12, 12, 12, 12)
    )
  
  invisible(p)
}

################################################################################
# gap plot
################################################################################

plot_rtc_gap_ascm <- function(plot_df, treat_state, t0,
                              t1) {
  pretty_state <- tools::toTitleCase(treat_state)
  
  x_breaks <- sort(unique(c(pretty(c(min(plot_df$year), max(plot_df$year)), n = 3), t0, t1)))
  
  x_breaks <- x_breaks[!is.na(x_breaks)]
  
  p <- ggplot(plot_df, aes(x = year, y = gap)) +
    geom_hline(yintercept = 0, color = "gray50", linewidth = 0.4) +
    geom_line(linewidth = 0.7, color = "#2F3BFF") +
    geom_vline(xintercept = t0, linetype = "dashed", linewidth = 0.4) +
    geom_vline(xintercept = t1, linetype = "dotted", linewidth = 0.4, na.rm = TRUE) +
    scale_x_continuous(breaks = x_breaks) +
    labs(title = paste0("Gap: ", pretty_state, " - Augmented Synthetic Control"), x = NULL,
         y = "Gap (violent crimes per 100,000 inhabitants)") +
    theme_classic(base_size = 11) +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"))
  
  invisible(p)
}

################################################################################
# main ASCM function
################################################################################

run_rtc_augsynth <- function(panel_full, treat_state, outcome_var = "violent_rate",
                             outcome_label = "Violent Crime Rate", panel_start = 1977, panel_end = 2014,
                             plot_horizon = 10, specification_name = NULL,
                             out_graph_dir) {
  treat_state <- trimws(tolower(as.character(treat_state)))
  
  ##############################################################################
  # required variables
  # These are the same variables required by the SCM implementation.
  ##############################################################################
  
  required_vars <- c("state", "year", outcome_var, "police_per_100k_lag",
                     "incarceration_per_100k_lag", "ethanol_pc14", "poverty_rate", "unemp_rate", "msa_share",
                     "pcpi_real", "white_male_15_19", "white_male_20_39", "black_male_15_19", "black_male_20_39",
                     "other_male_15_19", "other_male_20_39", "rtc_year", "rtc_year_2")
  
  missing_vars <- setdiff(required_vars, names(panel_full))
  
  if (length(missing_vars) > 0) {
    stop("Missing required variables: ", paste(missing_vars, collapse = ", "), call. = FALSE)
  }
  
  ##############################################################################
  # restrict analysis period
  # Exactly as in the SCM implementation: 1977-2014 by default
  ##############################################################################
  
  panel_daw <- panel_full %>%
    filter(year >= panel_start, year <= panel_end)
  
  ##############################################################################
  # prepare variables
  ##############################################################################
  
  panel <- panel_daw %>%
    mutate(
      state = trimws(tolower(as.character(state))),
      year = as.integer(year),
      outcome = as.numeric(.data[[outcome_var]]),
      police_per_100k_lag = as.numeric(police_per_100k_lag),
      incarceration_per_100k_lag = as.numeric(incarceration_per_100k_lag),
      ethanol_pc14 = as.numeric(ethanol_pc14),
      poverty_rate = as.numeric(poverty_rate),
      unemp_rate = as.numeric(unemp_rate),
      msa_share = as.numeric(msa_share),
      pcpi_real = as.numeric(pcpi_real),
      white_male_15_19 = as.numeric(white_male_15_19),
      white_male_20_39 = as.numeric(white_male_20_39),
      black_male_15_19 = as.numeric(black_male_15_19),
      black_male_20_39 = as.numeric(black_male_20_39),
      other_male_15_19 = as.numeric(other_male_15_19),
      other_male_20_39 = as.numeric(other_male_20_39),
      rtc_year = as.numeric(rtc_year),
      rtc_year_2 = as.numeric(rtc_year_2)
    ) %>%
    arrange(state, year) %>%
    filter(!is.na(state), !is.na(year), !is.na(outcome))
  
  ##############################################################################
  # identify treatment year
  ##############################################################################
  
  if (!(treat_state %in% unique(panel$state))) {
    stop("Treatment state not found in panel: ", treat_state, call. = FALSE)
  }
  
  t0_values <- panel %>%
    filter(state == treat_state) %>%
    pull(rtc_year) %>%
    na.omit() %>%
    unique()
  
  if (length(t0_values) == 0) {
    stop("No rtc_year found for treatment state: ", treat_state, call. = FALSE)
  }
  
  t0 <- as.integer(t0_values[1])
  
  t1_values <- panel %>%
    filter(state == treat_state) %>%
    pull(rtc_year_2) %>%
    na.omit() %>%
    unique()
  
  if (length(t1_values) == 0) {
    t1 <- NA_integer_
  } else {
    t1 <- as.integer(t1_values[1])
  }
  
  ##############################################################################
  # define periods
  #
  # Exactly the same logic as SCM:
  # pre_years:
  #   panel_start through year immediately before RTC adoption.
  #
  # plot_years:
  #   panel_start through t0 + plot_horizon.
  ##############################################################################
  
  pre_years <- panel_start:(t0 - 1)
  
  plot_years <- panel_start:(t0 + plot_horizon)
  
  cutoff_year <- t0 + plot_horizon
  
  if (t0 - panel_start < 3) {
    stop("Pre-treatment period too short for state: ", treat_state, call. = FALSE)
  }
  
  if (max(plot_years) > panel_end) {
    stop("Requested post-treatment horizon exceeds panel_end for state: ", treat_state,
         ". Horizon year = ", max(plot_years), ", panel_end = ", panel_end, call. = FALSE)
  }
  
  panel <- panel %>%      # reduce panel to the years I really need for the state
    filter(year %in% plot_years)
  
  ##############################################################################
  # define donor pool
  #
  # This is the same donor rule as for SCM.
  #
  # Donor states must:
  # - not be the treated state
  # - either never adopt RTC
  # - or adopt RTC only after the complete evaluation horizon
  ##############################################################################
  
  donors <- panel %>%
    distinct(state, rtc_year) %>%
    filter(state != treat_state) %>%
    filter(is.na(rtc_year) | rtc_year > cutoff_year) %>%
    pull(state)
  
  if (length(donors) < 2) {
    stop("Too few donor states available for: ", treat_state, call. = FALSE)
  }
  
  ##############################################################################
  # numeric state IDs
  # augsynth needs those.
  ##############################################################################
  
  id_map <- panel %>%
    distinct(state) %>%
    arrange(state) %>%
    mutate(state_id = row_number())
  
  panel <- panel %>%
    left_join(id_map, by = "state")
  
  treat_id <- id_map %>%
    filter(state == treat_state) %>%
    pull(state_id)
  
  control_ids <- id_map %>%
    filter(state %in% donors) %>%
    pull(state_id)
  
  ##############################################################################
  # balanced units
  #
  # Same requirement as SCM:
  # complete OUTCOME observations over the complete plot period.
  ##############################################################################
  
  panel_sc <- as.data.frame(panel) %>%
    subset(state_id %in% c(treat_id, control_ids))
  
  panel_sc$state_id <- as.numeric(panel_sc$state_id)
  
  keep_ids <- panel_sc %>%
    group_by(state_id) %>%
    summarise(n_years = n_distinct(year), .groups = "drop") %>%
    filter(n_years == length(plot_years)) %>%
    pull(state_id)
  
  if (!(treat_id %in% keep_ids)) {
    stop("Treatment state does not have balanced plot-period data: ", treat_state, call. = FALSE
    )
  }
  
  control_ids_bal <- intersect(control_ids, keep_ids)
  
  if (length(control_ids_bal) < 2) {
    stop("Too few balanced donor states for: ", treat_state, call. = FALSE)
  }
  
  panel_sc <- panel_sc %>%
    filter(state_id %in% c(treat_id, control_ids_bal))
  
  ##############################################################################
  # predictor periods
  #
  # These mirror the SCM specification.
  #
  # Outcome:
  # augsynth internally uses every pre-treatment outcome observation.
  #
  # Incarceration:
  # mean over pre-treatment years beginning in 1979.
  #
  # Other DAW covariates:
  # mean over the complete pre-treatment period.
  ##############################################################################
  
  police_lag_years <- pre_years
  
  incar_years <- pre_years[pre_years >= 1979]
  
  if (length(incar_years) == 0) {
    stop("No valid pre-treatment years available for incarceration lag for state: ",
         treat_state, call. = FALSE)
  }
  
  ##############################################################################
  # construct pre-treatment covariate means
  #
  # augsynth aggregates auxiliary covariates over the pre-treatment period
  # by default, using their mean.
  #
  # Here, the covariate means are calculated explicitly so that the
  # aggregation periods correspond exactly to those used in the Synth
  # specification, especially for incarceration, which is averaged only
  # from 1979 onward.
  #
  # These state-level values are then repeated over years before being supplied
  # to augsynth.
  ##############################################################################
  
  covariate_means <- panel_sc %>%
    group_by(state_id, state) %>%
    summarise(police_ascm = mean_or_na(police_per_100k_lag[year %in% police_lag_years]),
              incarceration_ascm = mean_or_na(incarceration_per_100k_lag[year %in% incar_years]),
              ethanol_ascm = mean_or_na(ethanol_pc14[year %in% pre_years]),
              poverty_ascm = mean_or_na(poverty_rate[year %in% pre_years]),
              unemployment_ascm = mean_or_na(unemp_rate[year %in% pre_years]),
              msa_ascm = mean_or_na(msa_share[year %in% pre_years]),
              pcpi_ascm = mean_or_na(pcpi_real[year %in% pre_years]),
              white_male_15_19_ascm = mean_or_na(white_male_15_19[year %in% pre_years]),
              white_male_20_39_ascm = mean_or_na(white_male_20_39[year %in% pre_years]),
              black_male_15_19_ascm = mean_or_na(black_male_15_19[year %in% pre_years]),
              black_male_20_39_ascm = mean_or_na(black_male_20_39[year %in% pre_years]),
              other_male_15_19_ascm = mean_or_na(other_male_15_19[year %in% pre_years]),
              other_male_20_39_ascm = mean_or_na(other_male_20_39[year %in% pre_years]),
              .groups = "drop")
  
  ##############################################################################
  # check covariates
  ##############################################################################
  
  ascm_covariates <- c("police_ascm", "incarceration_ascm", "ethanol_ascm", "poverty_ascm",
                       "unemployment_ascm", "msa_ascm", "pcpi_ascm", "white_male_15_19_ascm",
                       "white_male_20_39_ascm", "black_male_15_19_ascm", "black_male_20_39_ascm",
                       "other_male_15_19_ascm", "other_male_20_39_ascm")
  
  missing_covariate_states <- covariate_means %>%
    filter(if_any(all_of(ascm_covariates), is.na))
  
  if (nrow(missing_covariate_states) > 0) {
    stop("At least one ASCM unit has a completely missing pre-treatment ",
         "covariate mean. Affected states: ", paste(missing_covariate_states$state, collapse = ", "
         ), call. = FALSE)
  }
  
  ##############################################################################
  # build ASCM panel
  ##############################################################################
  
  panel_ascm <- panel_sc %>%
    left_join(covariate_means, by = c("state_id", "state")) %>%
    mutate(treated = as.integer(state_id == treat_id & year >= t0)) %>%
    arrange(state_id, year)
  
  ##############################################################################
  # Augmented Synthetic Control
  #
  # outcome ~ treated:
  #   outcome and treatment definition
  #
  # variables after |:
  #   auxiliary DAW covariates
  #
  # progfunc = "Ridge":
  #   Ridge regression is used for the augmentation / bias correction.
  #
  # scm = TRUE:
  #   retain the synthetic-control weighting component.
  ##############################################################################
  
  fit_ascm <- augsynth(
    outcome ~ treated | police_ascm + incarceration_ascm + ethanol_ascm +
      poverty_ascm + unemployment_ascm + msa_ascm + pcpi_ascm +
      white_male_15_19_ascm + white_male_20_39_ascm +
      black_male_15_19_ascm + black_male_20_39_ascm +
      other_male_15_19_ascm + other_male_20_39_ascm,
    unit = state_id, time = year, t_int = t0,
    data = panel_ascm, progfunc = "Ridge", scm = TRUE, fixedeff = FALSE
  )
  
  ##############################################################################
  # augmented donor weights
  ##############################################################################
  
  ascm_weight_vector <- as.numeric(fit_ascm$weights)
  
  weight_names <- rownames(fit_ascm$weights)
  
  # Donor IDs must be identifiable directly from the ASCM weight object.
  # Do not infer their order from the donor pool.
  if (is.null(weight_names) || length(weight_names) != length(ascm_weight_vector)) {
    stop("ASCM donor weights could not be matched to donor IDs for: ", treat_state,
         call. = FALSE)
  }
  
  weight_ids <- suppressWarnings(as.numeric(weight_names))
  
  if (any(is.na(weight_ids))) {
    stop("ASCM weight names could not be converted to donor IDs for: ", treat_state,
         call. = FALSE)
  }
  
  weights_ascm <- tibble(state_id = weight_ids, weight = ascm_weight_vector) %>%
    left_join(id_map, by = "state_id") %>%
    select(state_id, state, weight) %>%
    arrange(desc(abs(weight)))
  
  ##############################################################################
  # underlying SCM weights used by ASCM
  #
  # Useful for diagnostics because ASCM starts from an SCM weighting
  # solution and then augments it using the Ridge outcome model.
  ##############################################################################
  
  weights_scm <- NULL
  
  if (!is.null(fit_ascm$synw)) {
    scm_weight_vector <- as.numeric(fit_ascm$synw)
    
    if (length(scm_weight_vector) == length(weight_ids)) {
      weights_scm <- tibble(state_id = weight_ids, scm_weight = scm_weight_vector) %>%
        left_join(id_map, by = "state_id") %>%
        select(state_id, state, scm_weight) %>%
        arrange(desc(scm_weight))
    }
  }
  
  ##############################################################################
  # treated path
  ##############################################################################
  
  treated_df <- panel_ascm %>%
    filter(state_id == treat_id) %>%
    arrange(year) %>%
    select(year, outcome)
  
  y_treated <- treated_df$outcome
  
  years_plot <- treated_df$year
  
  ##############################################################################
  # ASCM treatment-effect path
  #
  # predict(..., att = TRUE) returns the estimated treated-minus-counterfactual
  # path.
  #
  # Therefore:
  #
  # counterfactual = treated outcome - estimated ATT
  ##############################################################################
  
  att_path <- as.numeric(predict(fit_ascm, att = TRUE))
  
  if (length(att_path) != length(y_treated)) {
    stop("Predicted ASCM path has unexpected length for state: ", treat_state, ". Expected ",
         length(y_treated), " observations but received ", length(att_path), ".", call. = FALSE)
  }
  
  y_ascm <- y_treated - att_path
  
  ##############################################################################
  # output dataframe
  #
  # Keep the variable name 'synthetic' so that the same treatment-effect and
  # plotting logic can be used as in SCM.
  ##############################################################################
  
  plot_df <- tibble(year = years_plot, treated = y_treated, synthetic = y_ascm, gap = att_path)
  
  ##############################################################################
  # fit statistics
  # Same calculations as SCM.
  ##############################################################################
  
  pre_df <- plot_df %>%
    filter(year < t0)
  
  post_df <- plot_df %>%
    filter(year >= t0)
  
  pre_rmspe <- sqrt(mean(pre_df$gap^2, na.rm = TRUE))
  
  post_rmspe <- sqrt(mean(post_df$gap^2, na.rm = TRUE))
  
  ratio_post_pre <- safe_divide_ascm(post_rmspe, pre_rmspe)
  
  mean_pre <- mean(pre_df$treated, na.rm = TRUE)
  
  cvrmspe <- safe_divide_ascm(pre_rmspe, mean_pre)
  
  ##############################################################################
  # Donohue treatment effect
  # Same definition as in the SCM code.
  ##############################################################################
  
  horizon_year <- t0 + plot_horizon
  
  effect_pct <- compute_donohue_effect_ascm(plot_df = plot_df, t0 = t0,
                                            horizon_year = horizon_year)
  
  ##############################################################################
  # create and save plots
  ##############################################################################
  
  if (missing(out_graph_dir) || is.null(out_graph_dir)) {
    stop("out_graph_dir must be supplied.", call. = FALSE)
  }
  
  dir.create(out_graph_dir, recursive = TRUE, showWarnings = FALSE)
  
  p1 <- plot_rtc_main_ascm(plot_df = plot_df, treat_state = treat_state, outcome_label =
                             outcome_label, t0 = t0, t1 = t1, plot_horizon = plot_horizon, cvrmspe = cvrmspe,
                           weights_tbl = weights_ascm, panel = panel)
  
  p2 <- plot_rtc_gap_ascm(plot_df = plot_df, treat_state = treat_state, t0 = t0, t1 = t1)
  
  state_file <- gsub(" ", "_", treat_state)
  
  spec_file <- ifelse(is.null(specification_name), "", paste0(specification_name, "_"))
  
  main_plot_file <- file.path(out_graph_dir, paste0(spec_file, state_file, "_ascm.png"))
  
  gap_plot_file <- file.path(out_graph_dir, paste0(spec_file, state_file, "_ascm_gap.png"))
  
  ggsave(filename = main_plot_file, plot = p1, width = 8, height = 8.5, dpi = 300)
  
  ggsave(filename = gap_plot_file, plot = p2, width = 8, height = 5, dpi = 300)
  
  ##############################################################################
  # return results
  ##############################################################################
  
  list(
    treat_state = treat_state,
    treatment_year = t0,
    treatment_year_2 = t1,
    pre_years = pre_years,
    police_lag_years = police_lag_years,
    incarceration_lag_years = incar_years,
    plot_years = plot_years,
    donor_states = donors,
    donor_states_balanced = id_map %>%
      filter(state_id %in% control_ids_bal) %>% pull(state),
    id_map = id_map,
    panel_used = panel,
    panel_ascm = panel_ascm,
    covariate_means = covariate_means,
    fit = fit_ascm,
    weights = weights_ascm,
    scm_weights = weights_scm,
    plot_df = plot_df,
    effect_pct = effect_pct,
    cvrmspe = cvrmspe,
    pre_rmspe = pre_rmspe,
    post_rmspe = post_rmspe,
    ratio_post_pre = ratio_post_pre,
    main_plot_file = main_plot_file,
    gap_plot_file = gap_plot_file
  )
}
