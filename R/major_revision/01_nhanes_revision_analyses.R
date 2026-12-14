#!/usr/bin/env Rscript
# Public NHANES major-revision analyses:
# 1. Cycle-specific 60-month mortality follow-up and early-censoring audit (Table S7)
# 2. Cohort-specific and common-core association models in men aged >=50 years (Table S8)
# 3. Mutually exclusive 50-59-year and >=60-year common-core association models (Table S8, Figure S2)
# No HRS data or model is accessed by this script.

options(stringsAsFactors = FALSE, warn = 1, scipen = 999, width = 180,
        survey.lonely.psu = "adjust")

source(file.path("config", "paths.R"))
env_text <- function(name, default) {
  z <- Sys.getenv(name, unset = "")
  if (nzchar(z)) z else default
}

CFG <- list(
  input_csv = env_text("MAT_REV_NHANES_PATH", PATHS$nhanes_analysis),
  nhanes_raw = env_text("MAT_REV_NHANES_RAW", PATHS$nhanes_raw),
  output_dir = env_text(
    "MAT_REV_NHANES_OUTPUT",
    file.path(PATHS$results, "major_revision", paste0("nhanes_revision_", format(Sys.time(), "%Y%m%d_%H%M%S")))
  ),
  lower = 0.606382979, upper = 6.75,
  knots = c(0.996226415, 1.867924528, 2.578571429, 4.4),
  reference = 2.20, segmentation = 2.19,
  current_covariates = c("AGE", "RACE_f", "EDUCATION_f", "MARITAL_f", "PIR", "BMI",
                         "DRINKING_f", "SMOKING_f", "HYPERTENSION_f", "DIABETES_f"),
  common_covariates = c("AGE", "MARITAL_f", "PIR", "DIABETES_f")
)

code_paths <- file.path("R", "locked", c(
  "phase2_association_functions.R",
  "reviewer_revision_association_helpers.R"
))
required_paths <- c(CFG$input_csv, code_paths)
missing_paths <- required_paths[!file.exists(required_paths)]
if (length(missing_paths)) {
  stop("Configured public inputs or locked helpers are missing: ",
       paste(missing_paths, collapse = " | "), call. = FALSE)
}
required_packages <- c("survey", "survival", "Hmisc", "readr", "haven")
missing <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Install required R packages: ", paste(missing, collapse = ", "), call. = FALSE)

source(code_paths[[1L]], local = .GlobalEnv, encoding = "UTF-8")
source(code_paths[[2L]], local = .GlobalEnv, encoding = "UTF-8")

if (!dir.exists(CFG$output_dir) && !dir.create(CFG$output_dir, recursive = TRUE, showWarnings = FALSE)) {
  stop("Cannot create output directory.", call. = FALSE)
}
if (length(list.files(CFG$output_dir, all.files = TRUE, no.. = TRUE))) {
  stop("Output directory is not empty; refusing to overwrite.", call. = FALSE)
}
log_path <- file.path(CFG$output_dir, "run_log.txt")
log_msg <- function(...) {
  z <- paste(format(Sys.time(), "%Y-%m-%d %H:%M:%S %z"), paste(..., collapse = " "), sep = " | ")
  cat(z, "\n")
  cat(z, "\n", file = log_path, append = TRUE)
}
write_out <- function(x, filename) {
  path <- file.path(CFG$output_dir, filename)
  if (file.exists(path)) stop("Refusing to overwrite ", filename, call. = FALSE)
  readr::write_csv(as.data.frame(x, check.names = FALSE), path, na = "")
}

log_msg("Starting public NHANES major-revision analyses.")
d <- as.data.frame(readr::read_csv(CFG$input_csv, show_col_types = FALSE, progress = FALSE), check.names = FALSE)
required <- c("SEQN", "ANLR", "permth_int", "mortstat", "Weight", "SDMVPSU", "SDMVSTRA",
              "AGE", "RACE", "EDUCATION", "MARITAL.STATUS", "PIR", "BMI",
              "DRINKING", "SMOKING", "HYPERTENSION", "DIABETES")
if (length(setdiff(required, names(d)))) {
  stop("NHANES fields missing: ", paste(setdiff(required, names(d)), collapse = ", "), call. = FALSE)
}
if (nrow(d) != 12646L) stop("Locked NHANES row count differs.", call. = FALSE)
d$time_5y <- pmin(as.numeric(d$permth_int), 60)
d$event_5y <- as.integer(as.numeric(d$mortstat) == 1 & as.numeric(d$permth_int) <= 60)
if (sum(d$event_5y) != 734L) stop("Locked NHANES 60-month event count differs.", call. = FALSE)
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

# Recover survey cycle from public demographic XPT files in PATHS$nhanes_raw
demo_files <- c("DEMO_E.XPT", "DEMO_F.XPT", "DEMO_G.XPT", "DEMO_H.XPT", "DEMO_I.XPT", "DEMO_J.XPT")
demo_paths <- vapply(demo_files, function(f) {
  hits <- list.files(CFG$nhanes_raw, pattern = paste0("^", f, "$"), recursive = TRUE, full.names = TRUE, ignore.case = TRUE)
  if (length(hits)) hits[[1L]] else ""
}, character(1))
if (any(!nzchar(demo_paths))) {
  stop("Run R/00_download_nhanes.R first so DEMO_E.XPT through DEMO_J.XPT exist under PATHS$nhanes_raw.", call. = FALSE)
}
cycle_map <- c(`5` = "2007-2008", `6` = "2009-2010", `7` = "2011-2012",
               `8` = "2013-2014", `9` = "2015-2016", `10` = "2017-2018")
demo <- do.call(rbind, lapply(demo_paths, function(fp) {
  x <- haven::read_xpt(fp)
  if (length(setdiff(c("SEQN", "SDDSRVYR"), names(x)))) {
    stop("Public demographic file lacks SEQN or SDDSRVYR: ", basename(fp), call. = FALSE)
  }
  x <- x[, c("SEQN", "SDDSRVYR"), drop = FALSE]
  data.frame(SEQN = as.numeric(x$SEQN), SDDSRVYR = as.integer(x$SDDSRVYR))
}))
if (anyDuplicated(demo$SEQN)) stop("Duplicate SEQN in demographic cycle map.", call. = FALSE)
idx_cycle <- match(as.numeric(d$SEQN), demo$SEQN)
if (anyNA(idx_cycle)) stop("Some analysis SEQN values are absent from public demographic files.", call. = FALSE)
d$cycle <- unname(cycle_map[as.character(demo$SDDSRVYR[idx_cycle])])
if (anyNA(d$cycle)) stop("Unexpected NHANES cycle code.", call. = FALSE)

age50 <- d[is.finite(d$AGE) & d$AGE >= 50, , drop = FALSE]
if (nrow(age50) != 6434L || sum(age50$event_5y) != 666L) stop("Age >=50 count gate failed.", call. = FALSE)
followup_class <- function(z) {
  event <- z$event_5y == 1L
  early <- !event & as.numeric(z$permth_int) < 60
  reached <- !event & as.numeric(z$permth_int) >= 60
  if (any(event + early + reached != 1L)) stop("Follow-up partition failed.", call. = FALSE)
  c(total_n = nrow(z), deaths_by_60_n = sum(event),
    event_free_through_60_n = sum(reached), early_censored_before_60_n = sum(early))
}
followup_rows <- list(data.frame(cohort = "NHANES", cycle = "All 2007-2018", as.list(followup_class(age50))))
for (cy in unname(cycle_map)) {
  z <- age50[age50$cycle == cy, , drop = FALSE]
  followup_rows[[length(followup_rows) + 1L]] <- data.frame(cohort = "NHANES", cycle = cy, as.list(followup_class(z)))
}
followup <- do.call(rbind, followup_rows)
if (any(followup$total_n != followup$deaths_by_60_n + followup$event_free_through_60_n + followup$early_censored_before_60_n)) {
  stop("Cycle partition reconciliation failed.", call. = FALSE)
}

win <- function(x) pmin(pmax(as.numeric(x), CFG$lower), CFG$upper)
analysis_sets <- list(
  age_ge_50_cohort_specific = list(data = age50, covariates = CFG$current_covariates),
  age_ge_50_common_core = list(data = age50, covariates = CFG$common_covariates),
  age_50_59_common_core = list(data = d[is.finite(d$AGE) & d$AGE >= 50 & d$AGE < 60, , drop = FALSE], covariates = CFG$common_covariates),
  age_ge_60_common_core = list(data = d[is.finite(d$AGE) & d$AGE >= 60, , drop = FALSE], covariates = CFG$common_covariates)
)
results <- lapply(names(analysis_sets), function(nm) {
  x <- analysis_sets[[nm]]
  revision_fit_association(x$data, win(x$data$ANLR), "NHANES", nm,
                           x$covariates, CFG$knots, CFG$reference,
                           CFG$segmentation, min_events = 20L)
})
names(results) <- names(analysis_sets)

tests <- revision_flatten(results, "tests")
effects <- revision_flatten(results, "effects")
support <- revision_flatten(results, "support")
if (tests$n[tests$analysis == "age_ge_50_cohort_specific"] != 6434L ||
    tests$deaths[tests$analysis == "age_ge_50_cohort_specific"] != 666L) {
  stop("Submitted association sample did not reproduce.", call. = FALSE)
}
part_n <- tests$n[tests$analysis %in% c("age_50_59_common_core", "age_ge_60_common_core")]
part_d <- tests$deaths[tests$analysis %in% c("age_50_59_common_core", "age_ge_60_common_core")]
if (sum(part_n) != 6434L || sum(part_d) != 666L) stop("Disjoint age partitions do not reconcile.", call. = FALSE)

write_out(followup, "01_followup_counts_by_cycle.csv")
write_out(tests, "02_association_tests.csv")
write_out(effects, "03_association_effects.csv")
write_out(support, "04_below_2_19_support.csv")
write_out(data.frame(
  item = c("status", "hrs_data_accessed", "breakpoint_search_performed",
           "age_partitions_reconcile", "age_ge_50_n", "age_ge_50_deaths"),
  value = c("PASS", FALSE, FALSE, TRUE, 6434L, 666L), stringsAsFactors = FALSE
), "05_run_status.csv")
writeLines(capture.output(sessionInfo()), file.path(CFG$output_dir, "session_info.txt"), useBytes = TRUE)
log_msg("Completed public NHANES major-revision analyses. Output:", CFG$output_dir)
