# Synthetic Control Methods and Right-to-Carry Laws: A Conceptual Replication and Methodological Comparison

Master's Thesis – Agnes Flora Baumbach  
Department of Statistics  
Ludwig Maximilian University of Munich (LMU)  
December 2026

## Overview

This repository accompanies my master's thesis on the effects of
right-to-carry (RTC) laws on violent crime in the United States.

The thesis comprises four main components:

- A conceptual replication of the state-level synthetic control
  analysis of Donohue et al. (2019) for the period 1977–2014.
- A methodological comparison of the conventional Synthetic Control
  Method (SCM) and the Ridge Augmented Synthetic Control Method
  (Ridge ASCM).
- An extension of the observation period through 2024.
- Pointwise and joint conformal inference for state-specific
  additive treatment effects.

The repository contains the R scripts used for the empirical analysis,
Slurm scripts for parallel computations, and supplementary state-specific
outcome trajectory plots.

## Repository Structure

The empirical workflow is organised into six stages:

| Stage | Description |
|-------|-------------|
| 01 | Data preprocessing and state-level panel construction |
| 02 | Construction of alternative smoothing specifications |
| 03 | Conventional SCM estimation and preprocessing sensitivity analysis |
| 04 | Ridge ASCM estimation |
| 05 | Pointwise and joint conformal inference, parallel computation, and numerical reproducibility diagnostics |
| 06 | Comparative analysis, graphical visualisation, and residual diagnostics |

The `Workflow/` directory contains the R scripts and Slurm scripts
used for the empirical analysis.

The `Figures/` directory contains the supplementary state-specific
outcome trajectory plots.

The `Data/` and `Output/` directories are used during the empirical
workflow but are excluded from version control.

## Supplementary Figures

The `Figures/` directory contains state-specific plots of observed
and estimated counterfactual violent crime trajectories for both
conventional SCM and Ridge ASCM.

| Analysis | Observation period | Treated states | Figures |
|----------|--------------------|----------------|---------|
| Baseline | 1977–2014 | 33 | 66 |
| Extended | 1977–2024 | 36 | 72 |

For Kansas and Nebraska, the baseline evaluation horizon is limited
to seven years after RTC adoption. Both states are therefore excluded
from the aggregate baseline ten-year comparisons.

These figures are provided as part of the electronic appendix
of the thesis.

## Data Availability

Raw data, constructed panel datasets, and numerical result files
are not included in this repository.

The underlying data sources, variable definitions, preprocessing
procedures, and sample construction are documented in Chapter 4
of the thesis.

The required datasets must be obtained separately from the respective
data providers. Local input paths must be adapted before executing
the data preparation scripts.

The main empirical analysis is based on preprocessing Specification 1a.
The alternative preprocessing specifications are used for sensitivity
analyses.

## Software and Computational Environment

The empirical analysis was conducted using R in two computational
environments:

| Software | Local environment | LRZ cluster |
|----------|-------------------|-------------|
| Operating system | macOS | Linux |
| R | 4.5.2 | 4.5.3 |
| RStudio | 2025.9.2.418 | — |
| Synth | 1.1-9 | 1.1-10 |
| augsynth | 0.2.0 | 0.2.0 |

The `augsynth` package was used at GitHub commit
`7e70072232fe75057aa8b5d7af08c7e1aef53ae8`.

Additional R packages used throughout the workflow include:

- Data preparation: `dplyr`, `tidyr`, `purrr`, `readr`,
  `readxl`, `stringr`, `janitor`, `ipumsr`, and `tibble`.
- Graphical visualisation: `ggplot2`.
- Stationarity diagnostics: `urca`.
- Project-relative file paths: `here`.

The computationally intensive pointwise conformal inference
calculations were parallelised on the CoolMUC-4 computing cluster
at the Leibniz Supercomputing Centre (LRZ) using the Slurm workload
manager.

Intermediate results were stored in checkpoint files, allowing
interrupted calculations to be resumed.

## Reproducibility

### 1. Project preparation

- Obtain the required datasets from the original data providers.
- Install the required R packages.
- Adapt the input paths in the data preparation scripts.
- Open `rtc_synthetic_control.Rproj` in RStudio or set the working
  directory to the repository root.

All scripts should be executed from the project root.

### 2. Data preparation

Execute:

1. `01_building_full_panel.R`
2. `02_smoothing.R`

These scripts construct the state-level panel and generate the
alternative preprocessing specifications, including the main
analysis panel `panel_spec_1a.rds`.

### 3. Counterfactual estimation

Execute the analysis scripts in `03_synth/` and `04_augsynth/`
to obtain the baseline and extended SCM and Ridge ASCM estimates,
as well as the preprocessing sensitivity results.

The corresponding function scripts `03_01` and `04_01` are
loaded automatically by the analysis scripts.

The resulting estimation objects provide the inputs for the
conformal inference and comparative analyses.

### 4. Conformal inference

The conformal inference workflow is organised as follows:

| Script | Purpose |
|--------|---------|
| `05_01_cwz_original.R` | Original Chernozhukov, Wüthrich and Zhu code, retained for methodological reference only |
| `05_02_conformal_estimators.R` | Counterfactual re-estimation functions |
| `05_03_conformal_functions.R` | Pointwise conformal inference and confidence set construction |
| `05_04_conformal_main.R` | Main pointwise conformal inference analysis |
| `05_04_conformal_main_baseline_lrz.R` | Baseline SCM inference on the LRZ cluster |
| `05_05_conformal_parallel.R` | Parallel continuation of extended pointwise inference |
| `05_06_conformal_joint.R` | Joint conformal inference |
| `05_07_conformal_parallel_baseline.R` | Parallel baseline SCM inference |
| `05_08_conformal_numerical_diagnostics.R` | Numerical reproducibility diagnostics |
| `05_09_optimizer_comparison.R` | Comparison of numerical optimisation algorithms |
| `05_10_conformal_grid_extension.R` | Extension and validation of pointwise confidence set grids in the extended analysis |
| `05_11_conformal_finalize_baseline.R` | Combination and validation of final baseline pointwise inference results |

The original CWZ reference script is not required for executing
the empirical workflow. Scripts `05_02` and `05_03` are sourced
by the corresponding analysis scripts.

The main pointwise inference script (`05_04_conformal_main.R`)
supports both the baseline (`main_specification`) and extended
(`extended_2024`) analyses through the `analysis_name` setting.

The parallelisation scripts use three execution modes:

- `prepare`: identify unfinished computational tasks.
- `worker`: execute an individual method-state task.
- `merge`: combine completed tasks and export the results.

The extended parallelisation script (`05_05_conformal_parallel.R`)
requires an existing checkpoint generated by the main pointwise
inference script (`05_04_conformal_main.R`).

When reproducing the parallel computations, the Slurm scripts,
cluster-specific paths, software modules, and job-array sizes must
be adapted to the available computational environment and the
number of unfinished tasks.

### 5. Final conformal inference results

The final inference results reported in the thesis were obtained
from the following computational environments:

| Analysis | Conventional SCM | Ridge ASCM |
|----------|------------------|------------|
| Baseline pointwise inference | LRZ | macOS |
| Extended pointwise inference | LRZ | LRZ |
| Extended joint inference | LRZ | LRZ |

Additional candidate treatment effects for Ridge ASCM in North
Dakota for 1991 and 1992 were evaluated in the local macOS
environment after verifying numerical agreement with the original
LRZ p-values.

The grid extension script (`05_10`) must be executed before the
baseline finalisation script (`05_11`).

Results from the different computational environments must be
retained separately. The merged LRZ results must be transferred
to the local environment and stored in the corresponding directories.

The inference results must be stored in the following
directories within `Output/Conformal/`:

| Directory | Contents |
|--------------------------------------|----------|
| `main_specification/` | Original baseline pointwise results for SCM and Ridge ASCM computed on macOS |
| `baseline_lrz_scm/final/` | Baseline SCM pointwise results computed on LRZ |
| `extended_2024/final/` | Extended pointwise results for both estimators computed on LRZ before grid extension |
| `extended_2024/grid_corrected/` | Final extended pointwise results for both estimators, including validated grid extensions |
| `baseline_final/` | Final baseline pointwise results for both estimators |
| `joint/extended_2024/` | Extended joint inference results for both estimators computed on macOS |
| `joint_lrz/extended_2024/` | Final extended joint inference results for both estimators computed on LRZ |

The numerical reproducibility diagnostics are conducted separately
using scripts `05_08` and `05_09`.

### 6. Analysis of empirical results

The scripts in `06_results_analysis/` generate the numerical
summaries, comparative analyses, graphical visualisations, and
diagnostic results supporting the thesis.

| Script | Purpose |
|--------|---------|
| `06_01` | Conceptual replication |
| `06_02` | Methodological comparison of SCM and Ridge ASCM |
| `06_03` | Extended analysis |
| `06_04` | Analysis of conformal inference results |
| `06_05` | Pre-treatment residual diagnostics |
| `06_06` | Exploratory stationarity diagnostics |

For a complete reproduction of the estimator comparison, the
setting `REUSE_EXISTING_RESULTS` in script `06_02` must be set
to `FALSE`.

The stationarity diagnostics in script `06_06` require the
residual data generated by script `06_05`.

Some figures presented in the thesis received additional
formatting adjustments. Their graphical appearance may therefore
differ from the figures generated directly by the scripts.

## Reproducibility Limitations

This repository documents the empirical workflow but does not
constitute a self-contained replication package, since the
underlying datasets and intermediate numerical results are
not included.

Numerical differences across computational environments may occur,
particularly in nested SCM optimisation. Such differences may
also affect conformal p-values and individual rejection decisions.

The computational procedures, numerical reproducibility issues,
and selection of the final inference results are documented in
Sections 4.7 and 5.4 of the thesis.

## Methodological References

- Abadie, A., Diamond, A., and Hainmueller, J. (2010).
  Synthetic Control Methods for Comparative Case Studies:
  Estimating the Effect of California's Tobacco Control Program.
  [DOI](https://doi.org/10.1198/jasa.2009.ap08746)

- Abadie, A., Diamond, A., and Hainmueller, J. (2011).
  Synth: An R Package for Synthetic Control Methods in Comparative
  Case Studies.
  [DOI](https://doi.org/10.18637/jss.v042.i13)

- Donohue, J. J., Aneja, A., and Weber, K. D. (2018).
  Right-to-Carry Laws and Violent Crime: A Comprehensive Assessment
  Using Panel Data and a State-Level Synthetic Control Analysis.
  NBER Working Paper No. 23510, revised November 2018.
  [DOI](https://doi.org/10.3386/w23510)

- Donohue, J. J., Aneja, A., and Weber, K. D. (2019).
  Right-to-Carry Laws and Violent Crime: A Comprehensive Assessment
  Using Panel Data and a State-Level Synthetic Control Analysis.
  [DOI](https://doi.org/10.1111/jels.12219)

- Ben-Michael, E., Feller, A., and Rothstein, J. (2021).
  The Augmented Synthetic Control Method.
  [DOI](https://doi.org/10.1080/01621459.2021.1929245)

- Chernozhukov, V., Wüthrich, K., and Zhu, Y. (2021).
  An Exact and Robust Conformal Inference Method for Counterfactual
  and Synthetic Controls.
  [DOI](https://doi.org/10.1080/01621459.2021.1920957)
