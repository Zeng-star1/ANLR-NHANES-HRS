#!/usr/bin/env Rscript
# HRS MAJOR-REVISION ASSOCIATION & FOLLOW-UP AUDIT — APPROVED LOCAL ENVIRONMENT ONLY.
# Requires RUN_HRS <- TRUE and valid external HRS paths in untracked config/paths.R.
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
  lower = 0.606382979, upper = 6.75,
  knots = c(0.996226415, 1.867924528, 2.578571429, 4.4),
  reference = 2.20, segmentation = 2.19, small_cell = 10L,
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

run_dir <- file.path(CFG$output_root, paste0("hrs_revision_association_", format(Sys.time(), "%Y%m%d_%H%M%S")))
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
  forbidden <- c("hhid", "pn", "seqn", "combined_id", "participant_id", "row_id", "prediction", "risk", "event", "time")
  if (any(tolower(names(x)) %in% forbidden)) stop("Identifier or row-level output boundary blocked ", filename, call. = FALSE)
  count_cols <- grep("(^n$|_n$|count|events|deaths)", names(x), ignore.case = TRUE, value = TRUE)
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

SOURCE_SPEC <- list(
  VBS = c("hhid", "pn", "palb", "palym", "paneu", "pamon", "pbun", "pchol", "pneut", "pwbc", "pvbs_n_days"),
  RAND = c("hhid", "pn", "ragender", "r13agey_e", "r13mstat", "h13inpovr", "r13diabe", "r13cancre"),
  TRACKER = c("HHID", "PN", "PIWYEAR", "PIWMONTH", "VBS16VALID", "KNOWNDECEASEDYR", "KNOWNDECEASEDMO",
              "KNOWNDECEASEDSOURCE", "LASTALIVEYR", "LASTALIVEMO", "LASTALIVESOURCE", "PVBSWGTR", "STRATUM", "SECU"),
  FAT2016 = c("hhid", "pn", "pc036", "pc053")
)
path_map <- list(VBS = CFG$vbs_path, RAND = CFG$rand_path, TRACKER = CFG$tracker_path, FAT2016 = CFG$fat2016_path)

log_msg("HRS major-revision association/follow-up audit started; aggregate outputs only.")
sources <- lapply(names(SOURCE_SPEC), function(nm) read_selected_source(path_map[[nm]], SOURCE_SPEC[[nm]], nm, log_msg))
names(sources) <- names(SOURCE_SPEC)
prepared <- lapply(names(sources), function(nm) prepare_source_for_join(sources[[nm]], nm))
names(prepared) <- names(sources)
if (!all(vapply(prepared, function(z) all(z$integrity$one_person_per_row), logical(1)))) {
  stop("Source identifier integrity failed.", call. = FALSE)
}
joined <- join_hrs_sources(prepared)
hrs <- joined$data
if (nrow(hrs) != 9934L) stop("VBS-left-join row count differs from the locked analysis.", call. = FALSE)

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
  stop("Locked HRS prediction cohort did not reproduce.", call. = FALSE)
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
  raw_followup_months = prediction_outcome$raw_followup_months,
  followup_source = prediction_outcome$followup_source,
  prediction,
  prediction_weights,
  check.names = FALSE
)
age50_pred <- pred[is.finite(pred$AGE) & pred$AGE >= 50, , drop = FALSE]
if (nrow(age50_pred) != 3842L || sum(age50_pred$event_5y) != 643L) {
  stop("Age >=50 prediction cohort did not reproduce.", call. = FALSE)
}

current_needed <- c("time_5y", "event_5y", "ANLR", CFG$cohort_covariates, "weight", "stratum", "psu")
current_cc <- stats::complete.cases(age50_pred[, current_needed, drop = FALSE]) &
  age50_pred$time_5y > 0 & age50_pred$weight > 0
age50_assoc <- age50_pred[current_cc, , drop = FALSE]
if (nrow(age50_assoc) != 3699L || sum(age50_assoc$event_5y) != 631L) {
  stop("Age >=50 association cohort did not reproduce.", call. = FALSE)
}

partition <- function(z, sample_name) {
  deaths <- z$event_5y == 1L
  early <- !deaths & z$raw_followup_months < 60
  survived <- !deaths & z$raw_followup_months >= 60
  if (any(deaths + early + survived != 1L)) stop("Follow-up partition failed for ", sample_name, call. = FALSE)
  data.frame(sample = sample_name, total_n = nrow(z), deaths_by_60_n = sum(deaths),
             event_free_through_60_n = sum(survived), early_censored_before_60_n = sum(early))
}
followup <- rbind(
  partition(age50_pred, "HRS_age_ge_50_prediction"),
  partition(age50_assoc, "HRS_age_ge_50_association")
)

win <- function(x) pmin(pmax(as.numeric(x), CFG$lower), CFG$upper)
sets <- list(
  age_ge_50_cohort_specific = list(data = age50_pred, covariates = CFG$cohort_covariates),
  age_ge_50_common_core = list(data = age50_pred, covariates = CFG$common_covariates),
  age_50_59_common_core = list(data = pred[is.finite(pred$AGE) & pred$AGE >= 50 & pred$AGE < 60, , drop = FALSE], covariates = CFG$common_covariates),
  age_ge_60_common_core = list(data = pred[is.finite(pred$AGE) & pred$AGE >= 60, , drop = FALSE], covariates = CFG$common_covariates)
)
results <- lapply(names(sets), function(nm) {
  x <- sets[[nm]]
  revision_fit_association(x$data, win(x$data$ANLR), "HRS", nm, x$covariates,
                           CFG$knots, CFG$reference, CFG$segmentation, min_events = 20L)
})
names(results) <- names(sets)
tests <- revision_flatten(results, "tests")
effects <- revision_flatten(results, "effects")
support <- revision_flatten(results, "support")
parts <- tests[tests$analysis %in% c("age_50_59_common_core", "age_ge_60_common_core"), , drop = FALSE]
if (sum(parts$n) != tests$n[tests$analysis == "age_ge_50_common_core"] ||
    sum(parts$deaths) != tests$deaths[tests$analysis == "age_ge_50_common_core"]) {
  stop("Disjoint age partitions do not reconcile within the common-core sample.", call. = FALSE)
}

source_idx <- idx[is.finite(prediction$AGE) & prediction$AGE >= 50]
vbs_days <- as.numeric(src$pvbs_n_days[source_idx])
timing <- data.frame(
  sample = "HRS_age_ge_50_prediction", n = length(source_idx),
  interval_days_n = sum(is.finite(vbs_days)), interval_days_mean = mean(vbs_days, na.rm = TRUE),
  interval_days_sd = stats::sd(vbs_days, na.rm = TRUE), interval_days_median = stats::median(vbs_days, na.rm = TRUE),
  interval_days_q1 = unname(stats::quantile(vbs_days, .25, na.rm = TRUE)),
  interval_days_q3 = unname(stats::quantile(vbs_days, .75, na.rm = TRUE)),
  interval_days_min = min(vbs_days, na.rm = TRUE), interval_days_max = max(vbs_days, na.rm = TRUE)
)
latest_month <- function(year, month, label) {
  year <- as.numeric(year); month <- as.numeric(month)
  ok <- is.finite(year) & is.finite(month) & month >= 1 & month <= 12
  code <- year[ok] * 12 + month[ok]
  if (!length(code)) return(data.frame(date_type = label, available_n = 0L, latest_year = NA, latest_month = NA))
  mx <- max(code)
  data.frame(date_type = label, available_n = sum(ok),
             latest_year = floor((mx - 1) / 12), latest_month = ((mx - 1) %% 12) + 1)
}
latest <- rbind(
  latest_month(hrs$KNOWNDECEASEDYR[source_idx], hrs$KNOWNDECEASEDMO[source_idx], "known_deceased"),
  latest_month(hrs$LASTALIVEYR[source_idx], hrs$LASTALIVEMO[source_idx], "last_alive")
)
source_distribution <- function(x, label) {
  x <- as.numeric(x); x <- x[is.finite(x)]
  if (!length(x)) {
    return(data.frame(source_field = character(0), source_code = character(0),
                      count_n = integer(0), stringsAsFactors = FALSE))
  }
  tab <- table(x, useNA = "no")
  data.frame(source_field = label, source_code = names(tab), count_n = as.integer(tab), stringsAsFactors = FALSE)
}
sources_out <- rbind(
  source_distribution(hrs$KNOWNDECEASEDSOURCE[source_idx], "KNOWNDECEASEDSOURCE"),
  source_distribution(hrs$LASTALIVESOURCE[source_idx], "LASTALIVESOURCE")
)

safe_write(do.call(rbind, lapply(prepared, `[[`, "integrity")), "00_source_identifier_integrity.csv")
safe_write(joined$audit, "01_vbs_left_join_audit.csv")
safe_write(followup, "02_followup_partition.csv")
safe_write(timing, "03_interview_to_vbs_interval.csv")
safe_write(latest, "04_latest_endpoint_month_year.csv")
safe_write(sources_out, "05_followup_source_distribution.csv")
safe_write(tests, "06_association_tests.csv")
safe_write(effects, "07_association_effects.csv")
safe_write(support, "08_below_2_19_support.csv")
safe_write(data.frame(
  status = "PASS", participant_rows_written = FALSE, identifiers_written = FALSE,
  prediction_model_fitted = FALSE, breakpoint_search_performed = FALSE,
  age_groups_disjoint = TRUE
), "09_run_status.csv")
writeLines(capture.output(sessionInfo()), file.path(run_dir, "session_info.txt"), useBytes = TRUE)
log_msg("Completed HRS major-revision association/follow-up audit. Output:", run_dir)
