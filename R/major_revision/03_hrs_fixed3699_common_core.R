#!/usr/bin/env Rscript
# HRS FIXED-3,699 COMMON-CORE SENSITIVITY — APPROVED LOCAL ENVIRONMENT ONLY.
# Requires RUN_HRS <- TRUE and valid external HRS paths in untracked config/paths.R.
# Reuses the exact original cohort-specific complete-case mask (n = 3,699; 631 deaths)
# to separate covariate-set changes from sample-composition changes.
# Participant rows and HHID/PN remain in memory; only disclosure-controlled aggregate summaries are written.

options(stringsAsFactors = FALSE, warn = 1, scipen = 999, width = 180,
        survey.lonely.psu = "adjust")

source(file.path("config", "paths.R"))
if (!isTRUE(RUN_HRS)) {
  stop("Set RUN_HRS <- TRUE in untracked config/paths.R only after confirming HRS data authorization.", call. = FALSE)
}
env_text <- function(name, default) {
  z <- Sys.getenv(name, unset = "")
  if (nzchar(z)) z else default
}

CFG <- list(
  vbs_path = env_text("MATREV_HRS_VBS_PATH", PATHS$hrs_vbs),
  rand_path = env_text("MATREV_HRS_RAND_PATH", PATHS$hrs_rand),
  tracker_path = env_text("MATREV_HRS_TRACKER_PATH", PATHS$hrs_tracker),
  fat2016_path = env_text("MATREV_HRS_FAT2016_PATH", PATHS$hrs_fat2016),
  output_root = env_text("MATREV_HRS_OUTPUT_ROOT", file.path(PATHS$results, "major_revision", "hrs_aggregate")),
  lower = 0.606382979,
  upper = 6.75,
  knots = c(0.996226415, 1.867924528, 2.578571429, 4.4),
  reference = 2.20,
  segmentation = 2.19,
  small_cell = 10L,
  expected_n = 3699L,
  expected_deaths = 631L,
  cohort_covariates = c("AGE", "MARITAL.STATUS", "PIR", "DIABETES", "TOTAL.CANCER",
                        "TC_mg", "SBU", "NE_P", "WBC", "MONO", "CVD_problem"),
  common_covariates = c("AGE", "MARITAL.STATUS", "PIR", "DIABETES")
)

input_paths <- c(CFG$vbs_path, CFG$rand_path, CFG$tracker_path, CFG$fat2016_path)
code_paths <- file.path("R", "locked", c(
  "hrs_core_functions.R",
  "phase2_association_functions.R",
  "reviewer_revision_association_helpers.R"
))
if (any(!nzchar(input_paths)) || any(!file.exists(c(input_paths, code_paths)))) {
  stop("One or more configured HRS input or locked helper paths do not exist.", call. = FALSE)
}
required_packages <- c("haven", "dplyr", "readr", "survival", "survey", "Hmisc")
missing <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Install required R packages: ", paste(missing, collapse = ", "), call. = FALSE)

old_define <- Sys.getenv("FT02X_DEFINE_ONLY", unset = NA_character_)
Sys.setenv(FT02X_DEFINE_ONLY = "TRUE")
source(code_paths[[1L]], local = .GlobalEnv, encoding = "UTF-8")
if (is.na(old_define)) Sys.unsetenv("FT02X_DEFINE_ONLY") else Sys.setenv(FT02X_DEFINE_ONLY = old_define)
source(code_paths[[2L]], local = .GlobalEnv, encoding = "UTF-8")
source(code_paths[[3L]], local = .GlobalEnv, encoding = "UTF-8")

run_dir <- file.path(CFG$output_root, paste0("hrs_fixed3699_common_core_", format(Sys.time(), "%Y%m%d_%H%M%S")))
if (dir.exists(run_dir) || file.exists(run_dir) || !dir.create(run_dir, recursive = TRUE, showWarnings = FALSE)) {
  stop("Cannot create non-overwriting aggregate output directory.", call. = FALSE)
}
log_path <- file.path(run_dir, "run_log.txt")
log_msg <- function(...) {
  z <- paste(format(Sys.time(), "%Y-%m-%d %H:%M:%S %z"), paste(..., collapse = " "), sep = " | ")
  cat(z, "\n")
  cat(z, "\n", file = log_path, append = TRUE)
}
safe_write <- function(x, filename) {
  x <- as.data.frame(x, check.names = FALSE)
  if (nrow(x) > 1000L) stop("Aggregate-size boundary blocked ", filename, call. = FALSE)
  forbidden_names <- c("hhid", "pn", "seqn", "combined_id", "participant_id", "row_id", "row_index", "prediction", "risk", "event", "time")
  if (any(tolower(names(x)) %in% forbidden_names)) stop("Identifier or row-level output boundary blocked ", filename, call. = FALSE)
  count_cols <- grep("(^n$|_n$|events|deaths)", names(x), ignore.case = TRUE, value = TRUE)
  for (nm in count_cols) {
    z <- suppressWarnings(as.numeric(x[[nm]]))
    flag <- is.finite(z) & z > 0 & z < CFG$small_cell
    if (any(flag)) {
      x[[nm]][flag] <- NA
      x[[paste0(nm, "_suppression")]] <- ifelse(flag, "SUPPRESSED_LT10", "")
    }
  }
  path <- file.path(run_dir, filename)
  if (file.exists(path)) stop("Refusing to overwrite ", filename, call. = FALSE)
  readr::write_csv(x, path, na = "")
}

write_status_and_stop <- function(status, reason) {
  safe_write(data.frame(
    status = status, reason = reason,
    participant_rows_written = FALSE, identifiers_written = FALSE,
    prediction_model_fitted = FALSE, feature_selection_performed = FALSE,
    tuning_performed = FALSE, recalibration_performed = FALSE,
    breakpoint_search_performed = FALSE, stringsAsFactors = FALSE
  ), "08_run_status.csv")
  log_msg(status, reason)
  stop(reason, call. = FALSE)
}

SOURCE_SPEC <- list(
  VBS = c("hhid", "pn", "palb", "palym", "paneu", "pamon", "pbun", "pchol", "pneut", "pwbc", "pvbs_n_days"),
  RAND = c("hhid", "pn", "ragender", "r13agey_e", "r13mstat", "h13inpovr", "r13diabe", "r13cancre"),
  TRACKER = c("HHID", "PN", "PIWYEAR", "PIWMONTH", "VBS16VALID", "KNOWNDECEASEDYR", "KNOWNDECEASEDMO",
              "KNOWNDECEASEDSOURCE", "LASTALIVEYR", "LASTALIVEMO", "LASTALIVESOURCE", "PVBSWGTR", "STRATUM", "SECU"),
  FAT2016 = c("hhid", "pn", "pc036", "pc053")
)
path_map <- list(VBS = CFG$vbs_path, RAND = CFG$rand_path, TRACKER = CFG$tracker_path, FAT2016 = CFG$fat2016_path)

log_msg("HRS fixed-3699 common-core sensitivity started; aggregate outputs only.")
sources <- lapply(names(SOURCE_SPEC), function(nm) read_selected_source(path_map[[nm]], SOURCE_SPEC[[nm]], nm, log_msg))
names(sources) <- names(SOURCE_SPEC)
prepared <- lapply(names(sources), function(nm) prepare_source_for_join(sources[[nm]], nm))
names(prepared) <- names(sources)
if (!all(vapply(prepared, function(z) all(z$integrity$one_person_per_row), logical(1)))) {
  write_status_and_stop("SOURCE_INTEGRITY_FAILED", "Source identifier integrity failed.")
}
joined <- join_hrs_sources(prepared)
hrs <- joined$data
if (nrow(hrs) != 9934L) write_status_and_stop("SOURCE_COHORT_FAILED", "VBS-left-join row count differs from the locked analysis.")

continuous_features <- c("ANLR", "AGE", "PIR", "TC_mg", "SBU", "NE_P", "WBC", "MONO")
categorical_features <- setdiff(FIXED_FEATURES, continuous_features)
artifact_stub <- list(preprocessing = list(
  continuous_features = continuous_features,
  continuous = setNames(lapply(continuous_features, function(x) list(median = NA_real_)), continuous_features),
  categorical = setNames(lapply(categorical_features, function(x) list(mode = NA_real_)), categorical_features)
))
fb <- build_feature_frames(hrs, artifact_stub)
src <- fb$source
male <- !is.na(src$ragender) & src$ragender == 1
vbs_valid <- !is.na(src$VBS16VALID) & src$VBS16VALID == 1
candidate <- male & fb$anlr_valid & vbs_valid
outcome <- construct_followup_scenario(hrs, TIMING_SCENARIOS[TIMING_SCENARIOS$scenario == "PRIMARY_MIDPOINT", , drop = FALSE])
final <- candidate & outcome$outcome_usable
if (sum(male) != 4066L || sum(candidate) != 3937L || sum(final) != 3869L || sum(final & outcome$event_5y == 1L) != 643L) {
  write_status_and_stop("PREDICTION_COHORT_FAILED", "Locked HRS prediction cohort did not reproduce.")
}

idx <- which(final)
prediction <- fb$features[idx, , drop = FALSE]
prediction_outcome <- outcome[idx, , drop = FALSE]
prediction_weights <- data.frame(
  weight = as.numeric(src$PVBSWGTR[idx]),
  stratum = as.numeric(src$STRATUM[idx]),
  psu = as.numeric(src$SECU[idx])
)
pred <- data.frame(
  time_5y = prediction_outcome$time_5y,
  event_5y = prediction_outcome$event_5y,
  prediction,
  prediction_weights,
  check.names = FALSE
)
age50_pred <- pred[is.finite(pred$AGE) & pred$AGE >= 50, , drop = FALSE]
if (nrow(age50_pred) != 3842L || sum(age50_pred$event_5y) != 643L) {
  write_status_and_stop("AGE50_PREDICTION_COHORT_FAILED", "Age >=50 prediction cohort did not reproduce.")
}

current_needed <- c("time_5y", "event_5y", "ANLR", CFG$cohort_covariates, "weight", "stratum", "psu")
current_cc <- stats::complete.cases(age50_pred[, current_needed, drop = FALSE]) &
  age50_pred$time_5y > 0 & age50_pred$weight > 0
age50_assoc <- age50_pred[current_cc, , drop = FALSE]
if (nrow(age50_assoc) != CFG$expected_n || sum(age50_assoc$event_5y) != CFG$expected_deaths) {
  write_status_and_stop("ORIGINAL_MASK_FAILED", "The original cohort-specific complete-case mask did not reproduce 3699 participants and 631 deaths.")
}

win <- function(x) pmin(pmax(as.numeric(x), CFG$lower), CFG$upper)
model_keep <- function(d, covariates) {
  needed <- c("time_5y", "event_5y", "ANLR", covariates, "weight", "stratum", "psu")
  stats::complete.cases(d[, needed, drop = FALSE]) &
    is.finite(d$time_5y) & d$time_5y > 0 &
    is.finite(d$weight) & d$weight > 0 &
    is.finite(d$stratum) & is.finite(d$psu)
}
cohort_keep_fixed <- model_keep(age50_assoc, CFG$cohort_covariates)
common_keep_fixed <- model_keep(age50_assoc, CFG$common_covariates)
cohort_positions <- which(current_cc)[cohort_keep_fixed]
common_positions <- which(current_cc)[common_keep_fixed]
identity_checks <- data.frame(
  check = c(
    "original_mask_n_equals_3699", "original_mask_deaths_equals_631",
    "cohort_model_keeps_every_fixed_row", "common_model_keeps_every_fixed_row",
    "fixed_model_positions_identical", "fixed_outcome_vectors_identical",
    "fixed_followup_vectors_identical", "fixed_survey_vectors_identical"
  ),
  pass = c(
    nrow(age50_assoc) == CFG$expected_n,
    sum(age50_assoc$event_5y) == CFG$expected_deaths,
    all(cohort_keep_fixed), all(common_keep_fixed),
    identical(cohort_positions, common_positions),
    identical(age50_assoc$event_5y[cohort_keep_fixed], age50_assoc$event_5y[common_keep_fixed]),
    identical(age50_assoc$time_5y[cohort_keep_fixed], age50_assoc$time_5y[common_keep_fixed]),
    identical(age50_assoc[cohort_keep_fixed, c("weight", "stratum", "psu"), drop = FALSE],
              age50_assoc[common_keep_fixed, c("weight", "stratum", "psu"), drop = FALSE])
  ),
  stringsAsFactors = FALSE
)
safe_write(identity_checks, "01_fixed_sample_identity_checks.csv")
if (!all(identity_checks$pass)) write_status_and_stop("FIXED_SAMPLE_IDENTITY_FAILED", "The two fixed-sample model inputs are not identical.")

warning_records <- list()
fit_captured <- function(label, covariates) {
  captured <- character(0)
  value <- withCallingHandlers(
    revision_fit_association(
      age50_assoc, win(age50_assoc$ANLR), "HRS", label, covariates,
      CFG$knots, CFG$reference, CFG$segmentation, min_events = 20L
    ),
    warning = function(w) captured <<- c(captured, conditionMessage(w))
  )
  warning_records[[label]] <<- captured
  value
}

original_fit <- tryCatch(
  fit_captured("original_cohort_specific_fixed3699", CFG$cohort_covariates),
  error = function(e) write_status_and_stop("ORIGINAL_MODEL_ERROR", conditionMessage(e))
)
original_warning <- warning_records[["original_cohort_specific_fixed3699"]]
if (any(grepl("did not converge|coefficient may be infinite", original_warning, ignore.case = TRUE))) {
  write_status_and_stop("ORIGINAL_MODEL_CONVERGENCE_WARNING", "The original reproduction emitted a convergence warning.")
}

extract_result_values <- function(z) {
  q4 <- z$effects[z$effects$parameterization == "quartile_Q4_vs_Q1", , drop = FALSE]
  low <- z$effects[z$effects$parameterization == "per_unit_below_2.19", , drop = FALSE]
  high <- z$effects[z$effects$parameterization == "per_unit_at_or_above_2.19", , drop = FALSE]
  below <- z$support[z$support$range == "below_2.19", , drop = FALSE]
  above <- z$support[z$support$range == "at_or_above_2.19", , drop = FALSE]
  c(
    n = z$tests$n, deaths = z$tests$deaths,
    overall_p = z$tests$overall_p, nonlinear_p = z$tests$nonlinear_p,
    q1_cut = z$tests$q1_cut, q2_cut = z$tests$q2_cut, q3_cut = z$tests$q3_cut,
    q4_hr = q4$HR, q4_lower = q4$lower, q4_upper = q4$upper, q4_p = q4$p,
    below_hr = low$HR, below_lower = low$lower, below_upper = low$upper, below_p = low$p,
    above_hr = high$HR, above_lower = high$lower, above_upper = high$upper, above_p = high$p,
    below_n = below$n, below_deaths = below$deaths, above_n = above$n, above_deaths = above$deaths
  )
}
expected_original <- c(
  n = 3699, deaths = 631,
  overall_p = 2.845497445217895e-8, nonlinear_p = 6.493495051458068e-8,
  q1_cut = 1.3875, q2_cut = 1.904, q3_cut = 2.50434782608696,
  q4_hr = 0.6732791760606334, q4_lower = 0.3891672661001228, q4_upper = 1.1648072394666964, q4_p = 0.15721887753920427,
  below_hr = 0.2941371172524455, below_lower = 0.2001502002647380, below_upper = 0.4322585919531611, below_p = 4.663317843672254e-10,
  above_hr = 0.8262220379720213, above_lower = 0.6681849016965373, above_upper = 1.0216376549326300, above_p = 0.07801299912360002,
  below_n = 2389, below_deaths = 474, above_n = 1310, above_deaths = 157
)
observed_original <- extract_result_values(original_fit)
count_items <- c("n", "deaths", "below_n", "below_deaths", "above_n", "above_deaths")
absolute_difference <- abs(observed_original - expected_original)
tolerance <- pmax(1e-12, abs(expected_original) * 1e-8)
tolerance[names(tolerance) %in% count_items] <- 0
pass <- ifelse(names(observed_original) %in% count_items,
               observed_original == expected_original,
               is.finite(observed_original) & absolute_difference <= tolerance)
reproduction <- data.frame(
  item = names(observed_original), observed = as.numeric(observed_original), expected = as.numeric(expected_original),
  absolute_difference = as.numeric(absolute_difference), tolerance = as.numeric(tolerance), pass = as.logical(pass),
  stringsAsFactors = FALSE
)
safe_write(reproduction, "02_original_model_reproduction.csv")
if (!all(reproduction$pass)) {
  write_status_and_stop("ORIGINAL_REPRODUCTION_FAILED", "The original cohort-specific model did not reproduce archived aggregate results.")
}

common_fit <- tryCatch(
  fit_captured("fixed_common_core", CFG$common_covariates),
  error = function(e) write_status_and_stop("COMMON_CORE_MODEL_ERROR", conditionMessage(e))
)
common_warning <- warning_records[["fixed_common_core"]]
if (any(grepl("did not converge|coefficient may be infinite", common_warning, ignore.case = TRUE))) {
  write_status_and_stop("COMMON_CORE_CONVERGENCE_WARNING", "The fixed-sample common-core model emitted a convergence warning.")
}
if (common_fit$tests$n != CFG$expected_n || common_fit$tests$deaths != CFG$expected_deaths) {
  write_status_and_stop("COMMON_CORE_SAMPLE_DRIFT", "The fixed common-core model did not retain 3699 participants and 631 deaths.")
}
if (!identical(original_fit$support$n, common_fit$support$n) || !identical(original_fit$support$deaths, common_fit$support$deaths)) {
  write_status_and_stop("COMMON_CORE_SUPPORT_DRIFT", "The fixed models differ in below/above-2.19 sample support.")
}

safe_write(rbind(original_fit$tests, common_fit$tests), "03_fixed_sample_association_tests.csv")
safe_write(rbind(original_fit$effects, common_fit$effects), "04_fixed_sample_association_effects.csv")
safe_write(rbind(original_fit$support, common_fit$support), "05_fixed_sample_support.csv")
safe_write(data.frame(
  analysis = c("original_cohort_specific_fixed3699", "fixed_common_core"),
  warning_count = c(length(original_warning), length(common_warning)),
  convergence_warning = c(
    any(grepl("did not converge|coefficient may be infinite", original_warning, ignore.case = TRUE)),
    any(grepl("did not converge|coefficient may be infinite", common_warning, ignore.case = TRUE))
  ),
  stringsAsFactors = FALSE
), "07_warning_summary.csv")
safe_write(data.frame(
  status = "PASS", original_model_reproduced = TRUE, fixed_sample_identity_passed = TRUE,
  fixed_sample_n = CFG$expected_n, fixed_sample_deaths = CFG$expected_deaths,
  participant_rows_written = FALSE, identifiers_written = FALSE,
  prediction_model_fitted = FALSE, feature_selection_performed = FALSE,
  tuning_performed = FALSE, recalibration_performed = FALSE,
  breakpoint_search_performed = FALSE, stringsAsFactors = FALSE
), "08_run_status.csv")
writeLines(capture.output(sessionInfo()), file.path(run_dir, "session_info.txt"), useBytes = TRUE)
log_msg("Completed fixed-3699 common-core sensitivity. Aggregate outputs only. Output:", run_dir)
