# ANLR mortality risk across NHANES and HRS

This repository contains the analysis code accompanying *"A low-range albumin-to-neutrophil-lymphocyte ratio mortality gradient replicates across cohorts of men aged 50 years and older"* (NHANES 2007–2018 development cohort and 2016 HRS Venous Blood Study external evaluation cohort). The code reproduces the public NHANES workflow and provides configuration-driven HRS external-evaluation entry points for qualified analysts who have obtained HRS data under the applicable data-use agreements. **No participant-level data, fitted model object, or row-level output is distributed here.**

## Software

Analyses were developed in **R 4.5.3**. A package snapshot is listed in `sessionInfo.txt`. Core packages include `survey`, `survival`, `Hmisc`, `haven`, `ranger`, `xgboost`, `riskRegression`, `prodlim`, `dcurves`, `boot`, `ggplot2`, `dplyr`, and `readr`.

## Core reproduction workflow

1. Clone or download this repository and copy `config/paths_example.R` to `config/paths.R`.
2. Edit only the local paths and execution flags in untracked `config/paths.R`.
3. Run `R/00_download_nhanes.R` to download the required public-use NHANES 2007–2018 XPT files and the 2019 public-use linked mortality files from CDC/NCHS.
4. Run `R/01_build_nhanes_cohort.R` to build the analysis interface under `outputs/`. Participant-level public NHANES derivatives remain local and are ignored by Git.
5. Run `R/02_association_models.R`, followed by `R/03_prediction_model.R` (12-predictor frozen random survival forest including blood urea nitrogen [BUN] among the 11 shared background predictors alongside ANLR).
6. Run `R/05_figures.R` and `R/06_tables.R` after aggregate results are available.

The HRS portion is not openly reproducible without approved source data. An analyst with the applicable HRS sensitive data use agreement may configure external HRS paths outside this repository, set `RUN_HRS <- TRUE` in untracked `config/paths.R`, and run `R/04_external_evaluation.R` in the approved local environment. All HRS scripts retain participant rows in memory and write disclosure-controlled aggregate outputs only (with small-cell suppression `< 10`). Never place HRS data inside this repository.

## Major-revision sensitivity and component analyses (`R/major_revision/`)

The following scripts reproduce the analyses added during *Maturitas* major revision while preserving the frozen NHANES prediction model without modification:

- `R/major_revision/01_nhanes_revision_analyses.R`: Public NHANES 2007–2018 cycle-specific 60-month follow-up and early-censoring audit (Table S7), harmonized common-core covariate adjustment (`AGE`, `MARITAL`, `PIR`, `DIABETES`), and mutually exclusive age-group models (`50–59` vs `≥60` years; Table S8, Figure S2).
- `R/major_revision/02_hrs_revision_association_followup.R`: HRS external follow-up and early-censoring partition, interview-to-VBS interval and tracker endpoint-source distributions (Table S7), expanded common-core association model (`n = 3,711`; `634` deaths), and mutually exclusive `50–59` vs `≥60` year models (Table S8). Requires `RUN_HRS <- TRUE`.
- `R/major_revision/03_hrs_fixed3699_common_core.R`: Fixed-sample HRS common-core sensitivity analysis constructed on the exact original cohort-specific complete-case mask (`n = 3,699`; `631` deaths), gated on exact reproduction of the archived cohort-specific model before releasing the identical-mask common-core estimates. Requires `RUN_HRS <- TRUE`.
- `R/major_revision/04_hrs_component_representations.R`: Post-review external component-representation comparison evaluating `ANLR`, `albumin` alone, `NLR` alone, and `albumin + NLR` as separate predictors on the identical 11 shared background predictors (including BUN) and NHANES-derived preprocessing (`seed = 20260815`; `500` shared paired participant bootstrap resamples with `seed = 20260915`; Table S9). Requires `RUN_HRS <- TRUE`.

The locked implementation files under `R/locked/` retain the published seeds, preprocessing rules, model settings, and analysis specifications.

## Data access

See `docs/DATA_ACCESS.md`. NHANES is public use. HRS data are obtained from the Health and Retirement Study (University of Michigan) and remain subject to HRS terms and institutional approvals.

## Citation

Zeng S, Chen Y, Zhang X, Zhu Y, Wang B, Sun L, Zhang L, Zhang X. *A low-range albumin-to-neutrophil-lymphocyte ratio mortality gradient replicates across cohorts of men aged 50 years and older* (under revision at *Maturitas*). Full citation and persistent Zenodo DOI will be added upon acceptance.

## License and contact

Code is provided under the MIT License. Data retain the terms imposed by their original providers. For correspondence regarding this repository, please contact the corresponding authors listed in the manuscript (`xiaolan.z@zcmu.edu.cn`, `leyin.zhang@zcmu.edu.cn`, `sunnylt@zcmu.edu.cn`).
