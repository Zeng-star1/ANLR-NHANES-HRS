#!/usr/bin/env Rscript

# Primary 60-month NHANES association analysis plus raw and P99-trimmed
# sensitivity specifications. HRS counterparts are run from 04 in an approved
# local environment. Scientific constants are fixed below and documented in
# docs/ANALYSIS_DECISIONS.md.
options(stringsAsFactors = FALSE, warn = 1, scipen = 999, width = 180)
source(file.path("config", "paths.R"))
source(file.path("R", "locked", "phase2_association_functions.R"), local = TRUE)
source(file.path("R", "locked", "phase4b_helpers.R"), local = TRUE)
phase2_assert_packages()

CFG <- list(
  expected_n = 12646L,
  expected_deaths = 734L,
  lower = 0.606382979,
  upper = 6.75,
  trim_cut = 6.75,
  expected_trim_excluded = 125L,
  knots = c(0.996226415, 1.867924528, 2.578571429, 4.4),
  reference = 2.20,
  breakpoint = 2.19,
  covariates = c("AGE", "RACE_f", "EDUCATION_f", "MARITAL_f", "PIR", "BMI", "DRINKING_f", "SMOKING_f", "HYPERTENSION_f", "DIABETES_f")
)

if (!file.exists(PATHS$nhanes_analysis)) stop("Run R/01_build_nhanes_cohort.R first.", call. = FALSE)
d <- as.data.frame(readr::read_csv(PATHS$nhanes_analysis, show_col_types = FALSE, progress = FALSE), check.names = FALSE)
required <- c("ANLR", "permth_int", "mortstat", "Weight", "SDMVPSU", "SDMVSTRA", "AGE", "RACE", "EDUCATION", "MARITAL.STATUS", "PIR", "BMI", "DRINKING", "SMOKING", "HYPERTENSION", "DIABETES")
if (length(setdiff(required, names(d)))) stop("NHANES input-field validation failed: ", paste(setdiff(required, names(d)), collapse = ", "), call. = FALSE)
if (nrow(d) != CFG$expected_n) stop("NHANES row-count validation failed; do not continue.", call. = FALSE)
d$time_5y <- pmin(as.numeric(d$permth_int), 60)
d$event_5y <- as.integer(as.numeric(d$mortstat) == 1 & as.numeric(d$permth_int) <= 60)
if (sum(d$event_5y) != CFG$expected_deaths) stop("NHANES event-count validation failed; do not continue.", call. = FALSE)
d$weight <- as.numeric(d$Weight)
d$stratum <- as.numeric(d$SDMVSTRA)
d$psu <- as.numeric(d$SDMVPSU)
d$RACE_f <- factor(d$RACE)
d$EDUCATION_f <- factor(d$EDUCATION)
d$MARITAL_f <- factor(d$MARITAL.STATUS)
d$DRINKING_f <- factor(d$DRINKING)
d$SMOKING_f <- factor(d$SMOKING)
d$HYPERTENSION_f <- factor(d$HYPERTENSION)
d$DIABETES_f <- factor(d$DIABETES)

raw <- as.numeric(d$ANLR)
if (sum(raw > CFG$trim_cut, na.rm = TRUE) != CFG$expected_trim_excluded) stop("NHANES P99-tail validation failed; do not continue.", call. = FALSE)
winsorized <- pmin(pmax(raw, CFG$lower), CFG$upper)
trim_keep <- is.finite(raw) & raw <= CFG$trim_cut

result <- list(
  phase2_analyze_specification(d, winsorized, "NHANES", "winsorized_primary", CFG$covariates, CFG$knots, CFG$reference, CFG$breakpoint),
  phase2_analyze_specification(d, raw, "NHANES", "raw_sensitivity", CFG$covariates, CFG$knots, CFG$reference, CFG$breakpoint),
  phase2_analyze_specification(d[trim_keep, , drop = FALSE], raw[trim_keep], "NHANES", "trimmed_sensitivity", CFG$covariates, CFG$knots, CFG$reference, CFG$breakpoint)
)
out <- file.path(PATHS$results, "association")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
readr::write_csv(do.call(rbind, lapply(result, `[[`, "tests")), file.path(out, "rcs_tests.csv"))
readr::write_csv(do.call(rbind, lapply(result, `[[`, "effects")), file.path(out, "effects.csv"))
readr::write_csv(do.call(rbind, lapply(result, `[[`, "curve")), file.path(out, "rcs_curves.csv"))
readr::write_csv(do.call(rbind, lapply(result, function(x) x$breakpoint$summary)), file.path(out, "breakpoints.csv"))
readr::write_csv(rbind(
  phase2_leverage(d, winsorized, raw, "NHANES", "winsorized_primary", CFG$knots),
  phase2_leverage(d, raw, raw, "NHANES", "raw_sensitivity", CFG$knots),
  phase2_leverage(d[trim_keep, , drop = FALSE], raw[trim_keep], raw[trim_keep], "NHANES", "trimmed_sensitivity", CFG$knots)
), file.path(out, "leverage.csv"))
message("NHANES association outputs written to ", out)
