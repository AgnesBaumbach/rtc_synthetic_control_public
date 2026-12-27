################################################################################
# 06_01_conceptual_replication.R
#
# Comparison of the conceptual replication with the reference results
# of Donohue, Aneja and Weber (DAW).
#
# Analysis period: 1977–2014
# Preprocessing specification: spec_1a
# Outcome: violent crimes per 100,000 inhabitants
#
# Effects: adoption-year-adjusted percentage gaps (percentage points)
#
# Comparison of:
# - Estimated treatment effects
# - Pre-treatment outcome fit
# - Donor composition and weights
#
# Reference: Donohue, Aneja and Weber (2018).
# NBER Working Paper No. 23510, revised November 2018,
# Appendix I, Figures I1–I33, pp. 83–115.
################################################################################

# 1. Load packages and results
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(readr)
  library(here)
  library(ggplot2)
})

input_dir <- here("Output", "Synth", "SCM_results", "main_specification")
output_dir <- here("Output", "Comparison", "replication_1977_2014")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

scm_main <- read_csv(file.path(input_dir, "scm_results.csv"),
                     show_col_types = FALSE)
scm_weights <- read_csv(file.path(input_dir, "donor_weights.csv"),
                        show_col_types = FALSE)
scm_results <- readRDS(file.path(input_dir, "scm_results_complete.rds"))
panel <- readRDS(here("Data", "panel_spec_1a.rds"))

# 2. DAW reference results

daw_results <- tribble(
  ~state,          ~treatment_year, ~horizon, ~effect_daw, ~cvrmspe_daw,
  "alaska",                  1995,       10,         6.2,        0.133,
  "arizona",                 1995,       10,        18.9,        0.062,
  "arkansas",                1996,       10,        21.2,        0.099,
  "colorado",                2003,       10,        -1.2,        0.077,
  "florida",                 1988,       10,        34.8,        0.056,
  "georgia",                 1990,       10,         7.4,        0.071,
  "idaho",                   1990,       10,         6.8,        0.149,
  "kansas",                  2007,        7,        -6.2,        0.069,
  "kentucky",                1997,       10,         4.6,        0.125,
  "louisiana",               1996,       10,        16.1,        0.080,
  "maine",                   1986,       10,       -16.5,        0.196,
  "michigan",                2001,       10,         9.8,        0.080,
  "minnesota",               2003,       10,        -0.7,        0.166,
  "mississippi",             1990,       10,        34.1,        0.049,
  "missouri",                2004,       10,        12.3,        0.061,
  "montana",                 1992,       10,        80.2,        0.384,
  "nebraska",                2007,        7,         9.7,        0.208,
  "nevada",                  1996,       10,        23.7,        0.152,
  "new mexico",              2004,       10,        14.7,        0.122,
  "north carolina",          1996,       10,         8.6,        0.041,
  "north dakota",            1986,       10,        13.4,        2.043,
  "ohio",                    2004,       10,        -0.8,        0.040,
  "oklahoma",                1996,       10,         5.5,        0.063,
  "oregon",                  1990,       10,        -1.1,        0.049,
  "pennsylvania",            1989,       10,        24.4,        0.017,
  "south carolina",          1997,       10,        22.5,        0.088,
  "south dakota",            1985,       10,        -1.6,        0.436,
  "tennessee",               1997,       10,        29.5,        0.123,
  "texas",                   1996,       10,        16.9,        0.060,
  "utah",                    1995,       10,       -16.0,        0.074,
  "virginia",                1995,       10,        -4.1,        0.043,
  "west virginia",           1990,       10,        62.7,        0.374,
  "wyoming",                 1995,       10,        15.9,        0.167
)

# Ensure that both analyses cover the same states and horizons.
stopifnot(
  nrow(daw_results) == 33L,
  !anyDuplicated(daw_results$state),
  !anyDuplicated(scm_main$state),
  setequal(daw_results$state, scm_main$state),
  all(is.finite(scm_main$effect_pct)),
  all(is.finite(scm_main$cvrmspe)),
  all(scm_main$cvrmspe > 0),
  all(daw_results$cvrmspe_daw > 0)
)

for (s in daw_results$state) {
  result <- scm_results[[s]]
  reference <- filter(daw_results, state == s)
  stopifnot(
    !is.null(result),
    is.null(result$error),
    result$treatment_year == reference$treatment_year,
    max(result$plot_years) - result$treatment_year == reference$horizon
  )
}

# 3. State-level comparison

replication_comparison <- daw_results %>%
  left_join(
    scm_main %>%
      select(state, effect_scm = effect_pct, cvrmspe_scm = cvrmspe),
    by = "state"
  ) %>%
  mutate(
    effect_difference_pp = effect_scm - effect_daw,
    cvrmspe_difference = cvrmspe_scm - cvrmspe_daw,
    same_sign = sign(effect_scm) == sign(effect_daw)
  ) %>%
  arrange(state)

# Kansas and Nebraska have seven rather than ten post-adoption years.
common_sample_10 <- replication_comparison %>% filter(horizon == 10)
stopifnot(
  nrow(common_sample_10) == 31L,
  sum(common_sample_10$effect_daw > 0) == 23L,
  sum(common_sample_10$effect_daw < 0) == 8L,
  median(common_sample_10$effect_daw) == 12.3
)

replication_summary <- common_sample_10 %>%
  summarise(
    n_states = n(),

    n_positive_daw = sum(effect_daw > 0),
    n_positive_scm = sum(effect_scm > 0),

    n_negative_daw = sum(effect_daw < 0),
    n_negative_scm = sum(effect_scm < 0),

    mean_effect_daw = mean(effect_daw),
    mean_effect_scm = mean(effect_scm),

    median_effect_daw = median(effect_daw),
    median_effect_scm = median(effect_scm),

    n_same_sign = sum(same_sign),
    share_same_sign = mean(same_sign) * 100,

    mean_effect_difference_pp =
      mean(effect_difference_pp),

    median_abs_effect_difference_pp =
      median(abs(effect_difference_pp)),

    mean_abs_effect_difference_pp =
      mean(abs(effect_difference_pp)),

    max_abs_effect_difference_pp =
      max(abs(effect_difference_pp)),

    median_cvrmspe_daw = median(cvrmspe_daw),
    median_cvrmspe_scm = median(cvrmspe_scm),

    n_better_pre_fit = sum(cvrmspe_scm < cvrmspe_daw),

    correlation_effects = cor(effect_daw, effect_scm),
    correlation_cvrmspe = cor(cvrmspe_daw, cvrmspe_scm)
  )

# Check whether the unusually high North Dakota CVRMSPE drives the correlation.
sensitivity_north_dakota <- common_sample_10 %>%
  filter(state != "north dakota") %>%
  summarise(
    n_states = n(),
    correlation_cvrmspe = cor(cvrmspe_daw, cvrmspe_scm)
  )

# 4. Donor weight comparison

# Published weights from DAW (2018), Appendix I.
daw_weights <- tribble(
  ~state,           ~weights,
  "alaska",         "DE:0.250;HI:0.331;MD:0.419",
  "arizona",        "CA:0.536;HI:0.464",
  "arkansas",       "CA:0.205;DE:0.190;IA:0.604",
  "colorado",       "HI:0.499;NY:0.293;RI:0.208",
  "florida",        "CA:0.223;MI:0.110;NY:0.667",
  "georgia",        "IA:0.265;MO:0.499;NY:0.236",
  "idaho",          "HI:0.015;IA:0.450;NE:0.256;RI:0.278",
  "kansas",         "DE:0.184;HI:0.583;MA:0.234",
  "kentucky",       "CA:0.124;IA:0.849;NY:0.027",
  "louisiana",      "DE:0.198;IL:0.802",
  "maine",          "HI:0.160;IA:0.840",
  "michigan",       "CA:0.199;IL:0.054;MD:0.217;NY:0.231;RI:0.031;WI:0.268",
  "minnesota",      "DE:0.084;HI:0.916",
  "mississippi",    "HI:0.741;NE:0.014;OH:0.245",
  "missouri",       "CA:0.317;DE:0.225;HI:0.277;MA:0.181",
  "montana",        "HI:0.507;WI:0.493",
  "nebraska",       "DE:0.173;HI:0.827",
  "nevada",         "HI:0.167;MD:0.833",
  "new mexico",     "CA:0.485;DE:0.515",
  "north carolina", "CA:0.295;DE:0.220;NE:0.484",
  "north dakota",   "WI:1.000",
  "ohio",           "CA:0.195;HI:0.207;RI:0.598",
  "oklahoma",       "DE:0.182;IL:0.259;IA:0.333;MD:0.026;MA:0.050;NE:0.150",
  "oregon",         "CA:0.023;CO:0.411;HI:0.057;MI:0.338;MN:0.092;NE:0.079",
  "pennsylvania",   "DE:0.078;HI:0.073;MD:0.038;NE:0.016;NJ:0.103;OH:0.270;WI:0.424",
  "south carolina", "DE:0.179;IL:0.821",
  "south dakota",   "IA:0.625;WI:0.375",
  "tennessee",      "DE:0.291;IL:0.395;IA:0.314",
  "texas",          "CA:0.577;NE:0.097;WI:0.326",
  "utah",           "HI:0.689;NE:0.159;RI:0.152",
  "virginia",       "DE:0.003;HI:0.279;KS:0.238;MD:0.003;NE:0.151;RI:0.246;WI:0.079",
  "west virginia",  "HI:0.008;IA:0.939;WI:0.052",
  "wyoming",        "RI:0.558;WI:0.442"
) %>%
  separate_rows(weights, sep = ";") %>%
  separate(
    weights,
    into = c("donor_abbr", "weight_daw"),
    sep = ":"
  ) %>%
  transmute(
    state,
    donor_state = tolower(state.name[match(donor_abbr, state.abb)]),
    weight_daw = as.numeric(weight_daw)
  )

# Unreported DAW donor weights are treated as zero for the comparison.
# Allow for rounding of the published weights.
daw_weight_sums <- daw_weights %>%
  group_by(state) %>%
  summarise(weight_sum = sum(weight_daw), .groups = "drop")

stopifnot(
  !anyNA(daw_weights),
  !anyNA(scm_weights$donor_weight),
  !anyDuplicated(daw_weights[c("state", "donor_state")]),
  !anyDuplicated(scm_weights[c("state", "donor_state")]),
  all(abs(daw_weight_sums$weight_sum - 1) < 0.01),
  setequal(daw_results$state, daw_weights$state),
  setequal(daw_results$state, scm_weights$state)
)

donor_comparison <- full_join(
  daw_weights,
  scm_weights %>% select(state, donor_state, weight_scm = donor_weight),
  by = c("state", "donor_state")
) %>%
  mutate(
    weight_daw = replace_na(weight_daw, 0),
    weight_scm = replace_na(weight_scm, 0)
  ) %>%
  left_join(daw_results %>% select(state, horizon), by = "state") %>%
  arrange(state, desc(weight_daw))

# Compare donor states receiving weights strictly greater than 1%.
weight_threshold <- 0.01

donor_summary <- donor_comparison %>%
  group_by(state, horizon) %>%
  summarise(
    n_donors_daw = sum(weight_daw > weight_threshold),
    n_donors_scm = sum(weight_scm > weight_threshold),

    n_common_donors = sum(
      weight_daw > weight_threshold &
        weight_scm > weight_threshold
    ),

    same_composition = setequal(
      donor_state[weight_daw > weight_threshold],
      donor_state[weight_scm > weight_threshold]
    ),

    largest_donor_daw = donor_state[which.max(weight_daw)],
    largest_donor_scm = donor_state[which.max(weight_scm)],

    same_largest_donor =
      largest_donor_daw == largest_donor_scm,

    .groups = "drop"
  )

donor_summary_aggregate <- donor_summary %>%
  filter(horizon == 10) %>%
  summarise(
    n_states = n(),
    median_n_donors_daw = median(n_donors_daw),
    median_n_donors_scm = median(n_donors_scm),
    median_common_donors = median(n_common_donors),
    n_same_composition = sum(same_composition),
    n_same_largest_donor = sum(same_largest_donor)
  )

# 5. Population-weighted treatment effects

# Use the demographic population in the tenth year after RTC adoption
# as a common weight for both sets of estimates.
stopifnot(!anyDuplicated(panel[c("state", "year")]))

population_comparison <- common_sample_10 %>%
  mutate(evaluation_year = treatment_year + horizon) %>%
  left_join(
    panel %>%
      select(state, evaluation_year = year, population = total_pop_demo),
    by = c("state", "evaluation_year")
  )

stopifnot(
  nrow(population_comparison) == 31L,
  all(is.finite(population_comparison$population)),
  all(population_comparison$population > 0)
)

population_summary <- population_comparison %>%
  summarise(
    n_states = n(),
    unweighted_mean_daw = mean(effect_daw),
    unweighted_mean_scm = mean(effect_scm),
    weighted_mean_daw = weighted.mean(effect_daw, population),
    weighted_mean_scm = weighted.mean(effect_scm, population),
    weighted_difference_pp = weighted.mean(
      effect_scm - effect_daw,
      population
    )
  )

# 6. Comparison plots

effect_plot <- ggplot(
  common_sample_10,
  aes(x = effect_daw, y = effect_scm)
) +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed") +
  geom_hline(yintercept = 0, colour = "grey75") +
  geom_vline(xintercept = 0, colour = "grey75") +
  geom_point(size = 2.5) +
  geom_text(
    data = filter(
      common_sample_10,
      state %in% c("tennessee", "alaska", "georgia")
    ),
    aes(label = tools::toTitleCase(state)),
    vjust = -0.8,
    size = 3.5
  ) +
  labs(
    x = "DAW treatment effect (pp)",
    y = "Replicated treatment effect (pp)"
  ) +
  theme_bw(base_size = 12)

ggsave(
  file.path(output_dir, "treatment_effect_comparison.pdf"),
  effect_plot,
  width = 7,
  height = 5
)

# Pre-treatment fit

cvrmspe_plot <- ggplot(
  common_sample_10,
  aes(x = cvrmspe_daw, y = cvrmspe_scm)
) +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed") +
  geom_point(size = 2.5) +
  geom_text(
    data = filter(common_sample_10, state == "north dakota"),
    aes(label = "North Dakota"),
    hjust = 1.1,
    size = 3.5
  ) +
  scale_x_log10() +
  scale_y_log10() +
  labs(
    x = "DAW CVRMSPE",
    y = "Replicated CVRMSPE"
  ) +
  theme_bw(base_size = 12)

ggsave(
  file.path(output_dir, "cvrmspe_comparison.pdf"),
  cvrmspe_plot,
  width = 7,
  height = 5
)

# 7. Save results

output_tables <- list(
  "replication_comparison.csv" = replication_comparison,
  "replication_summary.csv" = replication_summary,
  "donor_weight_comparison.csv" = donor_comparison,
  "donor_composition_summary.csv" = donor_summary,
  "population_comparison.csv" = population_comparison
)

for (filename in names(output_tables)) {
  write_csv(output_tables[[filename]], file.path(output_dir, filename))
}

additional_summary <- list(
  sensitivity_north_dakota = sensitivity_north_dakota,
  donor_summary = donor_summary_aggregate,
  population_comparison = population_summary
) %>%
  bind_rows(.id = "analysis") %>%
  pivot_longer(
    cols = -analysis,
    names_to = "statistic",
    values_to = "value",
    values_drop_na = TRUE
  )

write_csv(additional_summary, file.path(output_dir, "additional_summary.csv"))

print(replication_summary, width = Inf)
print(donor_summary_aggregate, width = Inf)
print(population_summary, width = Inf)
print(sensitivity_north_dakota, width = Inf)
