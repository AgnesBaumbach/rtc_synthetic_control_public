################################################################################
# 06_03_extended_analysis.R
#
# Extended analysis of right-to-carry laws (1977–2024).
# Compares conventional SCM and Ridge ASCM across observation periods.
# Ten-year comparison: 31 baseline and 36 extended treated states.
#
# Pre-treatment outcome fit, donor pool composition and
# adoption-year-adjusted effect estimates (percentage points).
#
# Corresponds to Section 5.3 of the master's thesis.
# Run from the project root after 03_02, 03_04, 04_02 and 04_03.
# Reads saved estimation results only; no models are re-estimated.
################################################################################

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(readr)
  library(ggplot2)
})

ROOT <- "."
H <- 10L
OUT <- file.path(ROOT, "Output/Comparison/scm_ascm_1977_2024/section_5_3_final")
dirs <- c(
  baseline_SCM = "Output/Synth/SCM_results/main_specification",
  baseline_ASCM = "Output/AugSynth/ASCM_results/main_specification",
  extended_SCM = "Output/Synth/SCM_results/extended_2024",
  extended_ASCM = "Output/AugSynth/ASCM_results/extended_2024"
)
dirs <- setNames(file.path(ROOT, dirs), names(dirs))
files <- setNames(file.path(dirs, c("scm_results_complete.rds", "ascm_results_complete.rds",
                                    "scm_results_complete.rds", "ascm_results_complete.rds")), names(dirs))
policy_files <- file.path(dirs["extended_SCM"], c("rtc_years_extended.csv",
                                                  "constitutional_carry_years.csv",
                                                  "excluded_states.csv"))
if (!all(file.exists(c(files, policy_files)))) {
  stop("Required result files missing. Run from project root. Missing: ",
       paste(c(files, policy_files)[!file.exists(c(files, policy_files))], collapse = "; "))
}
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
save_csv <- function(x, name) write_csv(x, file.path(OUT, name))
models <- lapply(files, readRDS)
ok <- function(x) !is.null(x) && is.null(x$error) && is.data.frame(x$plot_df)
eq <- function(a, b, tol = 1e-8) isTRUE(all.equal(a, b, tolerance = tol, check.attributes = FALSE))
scalar <- function(x) if (length(x) == 1L) as.numeric(x) else NA_real_
maxdiff <- function(a, b) {
  if (length(a) != length(b) || !length(a) || any(!is.finite(c(a,b)))) return(NA_real_)
  max(abs(a-b))
}
policy <- read_csv(policy_files[1], show_col_types = FALSE) %>%
  left_join(read_csv(policy_files[2], show_col_types = FALSE), by = "state")
excluded <- read_csv(policy_files[3], show_col_types = FALSE)
stopifnot(!anyDuplicated(policy$state))
save_csv(policy, "policy_years.csv")
save_csv(excluded, "excluded_states.csv")

################################################################################
# 1. Common successful model sample and model horizons
################################################################################
status <- bind_rows(lapply(names(models), function(k) {
  m <- models[[k]]
  stopifnot(is.list(m), !is.null(names(m)), !anyDuplicated(names(m)))
  bind_rows(lapply(names(m), function(st) {
    x <- m[[st]]
    tibble(state = st, period = sub("_.*$", "", k), method = sub("^.*_", "", k),
           success = ok(x), treatment_year = scalar(x$treatment_year),
           horizon = if (ok(x)) max(x$plot_df$year) - x$treatment_year else NA_real_,
           error = if (ok(x)) NA_character_ else if (!is.null(x$error))
             as.character(x$error) else "Missing saved path")
  }))
}))
save_csv(status, "case_status.csv")
covars <- c("police_per_100k_lag", "incarceration_per_100k_lag", "ethanol_pc14",
            "poverty_rate", "unemp_rate", "msa_share", "pcpi_real",
            "white_male_15_19", "white_male_20_39", "black_male_15_19",
            "black_male_20_39", "other_male_15_19", "other_male_20_39")
cols <- c("state", "year", "outcome", covars)
panel_sorted <- function(x, method) {
  p <- if (method == "SCM") x$panel_sc else x$panel_ascm
  p %>% select(all_of(cols)) %>% arrange(state, year) %>% as.data.frame()
}
pairs <- bind_rows(lapply(c("baseline", "extended"), function(per) {
  s <- models[[paste0(per, "_SCM")]]; a <- models[[paste0(per, "_ASCM")]]
  bind_rows(lapply(sort(union(names(s), names(a))), function(st) {
    x <- s[[st]]; z <- a[[st]]
    if (!ok(x) || !ok(z)) return(tibble(period = per, state = st,
                                        comparable = FALSE, reason = "Missing or failed model"))
    p <- arrange(x$plot_df, year); q <- arrange(z$plot_df, year)
    t0 <- x$treatment_year; h <- max(p$year) - t0
    same_treatment <- eq(t0, z$treatment_year)
    same_years <- eq(p$year, q$year) && eq(p$year, seq.int(1977, t0 + h))
    same_treated <- eq(p$treated, q$treated)
    same_donors <- setequal(x$donor_states_balanced, z$donor_states_balanced)
    same_panel <- eq(panel_sorted(x,"SCM"), panel_sorted(z,"ASCM"))
    comparable <- same_treatment && same_years && same_treated && same_donors && same_panel
    tibble(period = per, state = st, treatment_year = t0, horizon = h,
           n_donors = length(x$donor_states_balanced), same_treatment, same_years,
           same_treated, same_donors, same_panel, comparable,
           reason = if (comparable) "Comparable" else "Different inputs")
  }))
}))
save_csv(pairs, "paired_sample_check.csv")
if (any(!pairs$comparable & pairs$reason == "Different inputs"))
  stop("Mismatched SCM/ASCM inputs. Inspect paired_sample_check.csv.")
baseline10 <- pairs %>% filter(period == "baseline", comparable, horizon == H) %>% pull(state)
extended10 <- pairs %>% filter(period == "extended", comparable, horizon == H) %>% pull(state)
common10 <- intersect(baseline10, extended10)
common10 <- common10[vapply(common10, function(st)
  eq(models$baseline_SCM[[st]]$treatment_year, models$extended_SCM[[st]]$treatment_year),
  logical(1))]
extra10 <- setdiff(extended10, common10)
if (!length(baseline10) || !length(extended10) || !length(common10)) stop("Empty ten-year sample.")
if (length(baseline10) != 31L || length(extended10) != 36L || length(common10) != 31L) {
  warning("Sample differs from the previously verified 31 baseline / 36 extended / 31 common states.")
}
sample_summary <- pairs %>% group_by(period) %>% summarise(
  n_comparable = sum(comparable), n_ten_year = sum(comparable & horizon == H, na.rm = TRUE),
  n_shorter = sum(comparable & horizon < H, na.rm = TRUE),
  n_not_comparable = sum(!comparable), .groups = "drop")
save_csv(sample_summary, "table_sample_summary.csv")

################################################################################
# 2. Exact trajectories and reconstruction of recorded effects
################################################################################
paths <- bind_rows(lapply(names(models), function(k) {
  per <- sub("_.*$", "", k); met <- sub("^.*_", "", k)
  use <- pairs %>% filter(period == per, comparable) %>% pull(state)
  bind_rows(lapply(use, function(st) {
    x <- models[[k]][[st]]
    p <- arrange(x$plot_df, year); t0 <- x$treatment_year
    stopifnot(!anyDuplicated(p$year), sum(p$year == t0) == 1L,
              all(is.finite(p$treated)), all(is.finite(p$synthetic)))
    gap <- p$treated - p$synthetic
    pct <- ifelse(p$synthetic > 0, 100 * gap/p$synthetic, NA_real_)
    pre <- p$year < t0
    cv <- sqrt(mean(gap[pre]^2)) / mean(p$treated[pre])
    eff <- pct - pct[p$year == t0]
    stopifnot(eq(cv, x$cvrmspe), eq(tail(eff, 1), x$effect_pct))
    tibble(period = per, method = met, state = st, treatment_year = t0,
           year = p$year, event_time = p$year-t0, observed = p$treated,
           synthetic = p$synthetic, gap = gap, pct_gap = pct,
           effect_pp = ifelse(p$year >= t0, eff, NA_real_))
  }))
}))
save_csv(paths, "annual_trajectories.csv")
summary_state <- paths %>% group_by(period, method, state, treatment_year) %>%
  summarise(horizon = max(event_time),
            cvrmspe = sqrt(mean(gap[event_time < 0]^2))/mean(observed[event_time < 0]),
            effect_pp = effect_pp[which.max(event_time)], .groups = "drop") %>%
  left_join(pairs %>% filter(comparable) %>% select(period,state,n_donors), by = c("period","state"))
save_csv(summary_state, "all_state_results.csv")

# Fixed-horizon samples: full baseline, full extension, extension at common
# baseline states, and the additional ten-year cases. No mixing of horizons.
s10 <- summary_state %>% filter(horizon == H)
samples <- bind_rows(
  s10 %>% filter(period == "baseline", state %in% baseline10) %>% mutate(sample = "Baseline (all)"),
  s10 %>% filter(period == "extended", state %in% extended10) %>% mutate(sample = "Extended (all)"),
  s10 %>% filter(period == "baseline", state %in% common10) %>% mutate(sample = "Baseline (common)"),
  s10 %>% filter(period == "extended", state %in% common10) %>% mutate(sample = "Extended (common)"),
  s10 %>% filter(period == "extended", state %in% extra10) %>% mutate(sample = "Extended (additional)")
)
stopifnot(all(is.finite(samples$effect_pp)))
aggregate <- samples %>% group_by(sample, method) %>% summarise(
  n_states = n(), mean_cvrmspe = mean(cvrmspe), median_cvrmspe = median(cvrmspe),
  mean_cvrmspe_excl_ND = if (any(state != "north dakota")) mean(cvrmspe[state != "north dakota"]) else NA_real_,
  mean_effect_pp = mean(effect_pp), median_effect_pp = median(effect_pp),
  positive = sum(effect_pp > 0), negative = sum(effect_pp < 0), zero = sum(effect_pp == 0),
  mean_n_donors = mean(n_donors), median_n_donors = median(n_donors), minimum_n_donors = min(n_donors),
  .groups = "drop")
paired <- samples %>% select(sample,state,treatment_year,n_donors,method,cvrmspe,effect_pp) %>%
  pivot_wider(names_from = method, values_from = c(cvrmspe,effect_pp)) %>%
  mutate(ASCM_better_fit = cvrmspe_ASCM < cvrmspe_SCM,
         same_sign = sign(effect_pp_SCM) == sign(effect_pp_ASCM),
         difference_ASCM_minus_SCM = effect_pp_ASCM-effect_pp_SCM)
agreement <- paired %>% group_by(sample) %>% summarise(
  n_states = n(), n_ASCM_better_fit = sum(ASCM_better_fit),
  n_same_sign = sum(same_sign), n_different_sign = sum(!same_sign),
  mean_SCM_minus_ASCM_pp = mean(-difference_ASCM_minus_SCM),
  median_absolute_effect_difference = median(abs(difference_ASCM_minus_SCM)),
  pearson_correlation = if(n() > 1 && sd(effect_pp_SCM) > 0 && sd(effect_pp_ASCM) > 0)
    cor(effect_pp_SCM, effect_pp_ASCM) else NA_real_, .groups = "drop")
extra <- paired %>% filter(sample == "Extended (additional)") %>%
  left_join(policy, by = "state") %>%
  mutate(previously_estimated = state %in% pairs$state[pairs$period=="baseline" & pairs$comparable],
         evaluation_year = treatment_year + H)
save_csv(aggregate, "table_aggregate_comparison.csv")
save_csv(agreement, "estimator_agreement.csv")
save_csv(paired, "paired_state_comparison.csv")
save_csv(extra, "table_additional_ten_year_states.csv")

################################################################################
# 3. Common-state baseline vs extended: donors, input data and paths
################################################################################
common_check <- bind_rows(lapply(c("SCM","ASCM"), function(met) {
  b <- models[[paste0("baseline_",met)]]; e <- models[[paste0("extended_",met)]]
  bind_rows(lapply(common10, function(st) {
    x <- b[[st]]; z <- e[[st]]
    p <- arrange(x$plot_df,year); q <- arrange(z$plot_df,year)
    same_years <- eq(p$year,q$year)
    stopifnot(same_years)
    tibble(state = st, method = met, treatment_year = x$treatment_year,
           same_donor_pool = setequal(x$donor_states_balanced,z$donor_states_balanced),
           same_estimation_panel = eq(panel_sorted(x,met),panel_sorted(z,met)),
           donors_baseline = length(x$donor_states_balanced),
           donors_extended = length(z$donor_states_balanced),
           removed_donors = paste(setdiff(x$donor_states_balanced,z$donor_states_balanced),collapse="; "),
           added_donors = paste(setdiff(z$donor_states_balanced,x$donor_states_balanced),collapse="; "),
           max_observed_path_difference = maxdiff(p$treated,q$treated),
           max_synthetic_path_difference = maxdiff(p$synthetic,q$synthetic),
           cvrmspe_difference = z$cvrmspe-x$cvrmspe,
           effect_difference_pp = z$effect_pct-x$effect_pct)
  }))
}))
common_summary <- common_check %>% group_by(method) %>% summarise(
  n_states = n(), n_same_donor_pool = sum(same_donor_pool),
  n_same_estimation_panel = sum(same_estimation_panel),
  max_observed_path_difference = max(max_observed_path_difference),
  max_synthetic_path_difference = max(max_synthetic_path_difference),
  max_absolute_cvrmspe_difference = max(abs(cvrmspe_difference)),
  max_absolute_effect_difference_pp = max(abs(effect_difference_pp)), .groups = "drop")
save_csv(common_check, "common_state_validation.csv")
save_csv(common_summary, "common_state_validation_summary.csv")

# Donor identities for extended ten-year states and whether they are RTC untreated
# through the state-specific evaluation horizon according to the saved coding.
donors <- bind_rows(lapply(extended10, function(st) {
  x <- models$extended_SCM[[st]]
  tibble(state = st, treatment_year = x$treatment_year, evaluation_year = x$treatment_year + H,
         donor_state = x$donor_states_balanced)
})) %>% left_join(policy %>% select(donor_state = state, donor_rtc_year = rtc_year), by="donor_state") %>%
  mutate(eligible_by_policy = is.na(donor_rtc_year) | donor_rtc_year > evaluation_year)
stopifnot(all(donors$eligible_by_policy), all(donors$donor_state %in% policy$state))
save_csv(donors, "extended_donor_pool_membership.csv")

# Additional RTC/CC reforms are markers; no separate effect is estimated.
cc <- paired %>% filter(sample == "Extended (all)") %>%
  left_join(policy %>% select(state, constitutional_carry_year), by="state") %>%
  mutate(evaluation_year = treatment_year + H,
         CC_within_horizon = !is.na(constitutional_carry_year) &
           constitutional_carry_year >= treatment_year & constitutional_carry_year <= evaluation_year)
save_csv(cc, "constitutional_carry_within_horizon.csv")

################################################################################
# 4. Annual effect series on fixed samples and graphics
################################################################################
annual <- bind_rows(lapply(unique(samples$sample), function(nm) {
  keys <- samples %>% filter(sample == nm) %>% distinct(period,state)
  paths %>% semi_join(keys,by=c("period","state")) %>%
    filter(event_time %in% 0:H) %>% mutate(sample = nm)
})) %>% group_by(sample,method,event_time) %>% summarise(
  n_states=n(), n_defined=sum(is.finite(effect_pp)),
  mean_effect_pp=mean(effect_pp), median_effect_pp=median(effect_pp), .groups="drop")
stopifnot(all(annual$n_states == annual$n_defined))
annual_check <- annual %>% group_by(sample,method) %>% summarise(
  n_horizons=n(), n_distinct_sample_sizes=n_distinct(n_states), .groups="drop")
stopifnot(all(annual_check$n_horizons==H+1),all(annual_check$n_distinct_sample_sizes==1))
save_csv(annual,"annual_aggregate_effects.csv")

# Figure 7: annual aggregate effect estimates for the extended sample.
annual_plot <- annual %>%
  filter(sample == "Extended (all)") %>%
  mutate(method = recode(method, ASCM = "Ridge ASCM"))

p <- ggplot(annual_plot, aes(event_time, mean_effect_pp, colour = method)) +
  geom_hline(yintercept = 0, colour = "grey70") +
  geom_line(linewidth = 0.8) +
  geom_point(size = 1.5) +
  scale_x_continuous(breaks = 0:H) +
  scale_colour_discrete(breaks = c("SCM", "Ridge ASCM")) +
  labs(x = "Years since RTC adoption",
       y = "Mean adoption-year-adjusted effect (pp)", colour = NULL) +
  theme_classic() +
  theme(legend.position = "bottom")

ggsave(file.path(OUT, "extended_annual_effects.pdf"),
       p, width = 7, height = 4.5)

# Figure 8: observed and counterfactual trajectories for the additional states.
if (length(extra10)) {
  q <- paths %>% filter(period == "extended", state %in% extra10)
  q <- bind_rows(
    q %>% filter(method == "SCM") %>%
      transmute(state, year, treatment_year, series = "Observed", value = observed),
    q %>% transmute(state, year, treatment_year, series = method, value = synthetic)
  ) %>%
    mutate(
      series = recode(series, ASCM = "Ridge ASCM"),
      series = factor(series, levels = c("Observed", "SCM", "Ridge ASCM"))
    )
  
  v <- distinct(q, state, treatment_year)
  ccv <- cc %>% filter(state %in% extra10, CC_within_horizon)
  
  p <- ggplot(q, aes(year, value, colour = series, linetype = series)) +
    geom_line(linewidth = 0.7) +
    geom_vline(data = v, aes(xintercept = treatment_year),
               inherit.aes = FALSE, linetype = "dashed", colour = "grey40") +
    geom_vline(data = ccv, aes(xintercept = constitutional_carry_year),
               inherit.aes = FALSE, linetype = "dotdash", colour = "#238B45") +
    facet_wrap(~state, scales = "free_y", ncol = 2,
               labeller = as_labeller(tools::toTitleCase)) +
    labs(x = "Year", y = "Violent crimes per 100,000 inhabitants",
         colour = NULL, linetype = NULL) +
    theme_classic(base_size = 14) +
    theme(
      legend.position = "bottom",
      legend.text = element_text(size = 12),
      axis.title = element_text(size = 13),
      axis.text = element_text(size = 11),
      strip.text = element_text(size = 14, face = "bold"),
      panel.spacing = grid::unit(1.2, "lines")
    )
  
  ggsave(file.path(OUT, "additional_state_trajectories.pdf"),
         p, width = 10, height = 7)
}

################################################################################
# 5. Chapter report
################################################################################
report <- capture.output({
  show <- function(title,x) { cat("\n--- ",title," ---\n",sep=""); print(x,n=Inf,width=Inf) }
  cat("SECTION 5.3: EXTENDED ANALYSIS OF RIGHT-TO-CARRY LAWS\n")
  cat("Effects: adoption-year-adjusted percentage gaps, percentage points.\n")
  show("Sample",sample_summary)
  show("Excluded treated states",excluded)
  show("Policy coding changes",policy %>% filter(is.na(rtc_year_original) & !is.na(rtc_year) |
                                                   !is.na(rtc_year_original) & !is.na(rtc_year) & rtc_year_original!=rtc_year))
  show("Aggregate comparison",aggregate)
  show("Estimator agreement",agreement)
  show("Additional ten-year states",extra)
  show("Common-state validation",common_summary)
  show("Common-state details",common_check)
  show("Extended state-specific results",paired %>% filter(sample=="Extended (all)"))
  show("Constitutional Carry within ten-year horizon",cc %>% filter(CC_within_horizon))
  show("Donor pools with two donors",donors %>% group_by(state) %>% filter(n()==2) %>% ungroup())
  show("Annual effect estimates",annual)
  cat("\n--- SESSION INFO ---\n"); print(sessionInfo())
})
writeLines(report,file.path(OUT,"section_5_3_summary.txt"))
cat(paste(report,collapse="\n"),"\n")
cat("\nDone. Output directory: ",normalizePath(OUT),"\n",sep="")
