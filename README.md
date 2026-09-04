<!-- Author action: replace [Authors] in Citation and [lead author email] in License and contact before release. -->

# ANLR mortality risk across NHANES and HRS

This repository contains the analysis code accompanying a cross-cohort study of the albumin-to-neutrophil-lymphocyte ratio (ANLR) and five-year all-cause mortality in US men. The code reproduces the public NHANES workflow and provides a separate HRS external-evaluation entry point for qualified users who have obtained HRS data under the applicable agreements. No participant-level data, fitted model object, or row-level output is distributed here.

## Software

The analyses were developed in R 4.5.3. A package snapshot is listed in `sessionInfo.txt`. Core packages include `survey`, `survival`, `Hmisc`, `haven`, `ranger`, `xgboost`, `riskRegression`, `prodlim`, `dcurves`, `boot`, `ggplot2`, `dplyr`, and `readr`.

## Reproduction

1. Clone or download this repository and copy `config/paths_example.R` to `config/paths.R`.
2. Edit only the paths and execution flags in `config/paths.R`.
3. Run `R/00_download_nhanes.R` to download the required public-use NHANES XPT files and the 2019 public-use linked mortality files from CDC/NCHS.
4. Run `R/01_build_nhanes_cohort.R` to build the analysis interface under `outputs/`. Participant-level public NHANES derivatives remain local and are ignored by Git.
5. Run `R/02_association_models.R`, followed by `R/03_prediction_model.R`.
6. Run `R/05_figures.R` and `R/06_tables.R` after aggregate results are available.

The HRS portion is not openly reproducible without approved source data. An analyst with the applicable data access may set `RUN_HRS <- TRUE` in `config/paths.R` and run `R/04_external_evaluation.R` in the approved local environment. The script writes aggregate outputs only. Never place HRS data inside this repository. By default, the script verifies that the derived cohort counts match the published analysis; users working with a different HRS version or extraction rule may disable this check with `options(anlr.verify_cohort_counts = FALSE)` before running the script.

The locked implementation files under `R/locked/` retain the published seeds, preprocessing rules, model settings, and analysis specifications. The numbered scripts are configuration-aware entry points; they do not redefine the scientific specification.

## Data access

See `docs/DATA_ACCESS.md`. NHANES is public use. HRS data are obtained from the Health and Retirement Study and remain subject to HRS terms and any institutional approvals.

## Citation

Please cite the associated article when available:

> [Authors]. Cross-cohort replication of a low-range ANLR mortality gradient and external evaluation of five-year risk prediction. [Journal, year, DOI].

## License and contact

Code is provided under the MIT License. Data retain the terms imposed by their original providers. Correspondence: `[lead author email]`.
