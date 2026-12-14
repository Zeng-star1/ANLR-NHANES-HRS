#!/usr/bin/env Rscript
# HRS POST-REVIEW COMPONENT-REPRESENTATION ANALYSIS — APPROVED LOCAL ENVIRONMENT ONLY.
# Requires RUN_HRS <- TRUE and valid external HRS & frozen NHANES artifact paths in untracked config/paths.R.
# Evaluates ANLR, albumin alone, NLR alone, and albumin + NLR as separate predictors
# sharing the identical 11 background predictors (including BUN) and NHANES-derived preprocessing.
# Participant rows remain in memory; only aggregate metrics and paired-bootstrap CIs are written.

options(stringsAsFactors = FALSE, warn = 1, scipen = 999, width = 180)

source(file.path("config", "paths.R"))
if (!isTRUE(RUN_HRS)) {
  stop("Set RUN_HRS <- TRUE in untracked config/paths.R only after confirming HRS data authorization.", call. = FALSE)
}
env_text <- function(name, default) {
  z <- Sys.getenv(name, unset = "")
  if (nzchar(z)) z else default
}
env_int <- function(name, default) {
  z <- suppressWarnings(as.integer(env_text(name, as.character(default))))
  if (is.na(z) || z < 1L) stop(name, " must be a positive integer.", call. = FALSE)
  z
}

CFG <- list(
  vbs_path = env_text("MATREV_HRS_VBS_PATH", PATHS$hrs_vbs),
  rand_path = env_text("MATREV_HRS_RAND_PATH", PATHS$hrs_rand),
  tracker_path = env_text("MATREV_HRS_TRACKER_PATH", PATHS$hrs_tracker),
  fat2016_path = env_text("MATREV_HRS_FAT2016_PATH", PATHS$hrs_fat2016),
  training_interface = env_text("MATREV_TRAINING_INTERFACE", PATHS$training_interface),
  representation_interface = env_text("MATREV_REPRESENTATION_INTERFACE", PATHS$representation_interface),
  frozen_model = env_text("MATREV_FROZEN_MODEL", PATHS$frozen_model),
  output_root = env_text("MATREV_HRS_OUTPUT_ROOT", file.path(PATHS$results, "major_revision", "hrs_aggregate")),
  bootstrap_reps = env_int("MATREV_BOOTSTRAP_REPS", 500L),
  seed = 20260815L,
  small_cell = 10L
)

input_paths <- c(CFG$vbs_path, CFG$rand_path, CFG$tracker_path, CFG$fat2016_path)
artifact_paths <- c(training = CFG$training_interface, representation = CFG$representation_interface, artifact = CFG$frozen_model)
code_paths <- file.path("R", "locked", c("hrs_core_functions.R", "hrs_v4_helpers.R"))
if (any(!nzchar(c(input_paths, artifact_paths))) || any(!file.exists(c(input_paths, code_paths, artifact_paths)))) {
  stop("One or more configured HRS input, frozen artifact, or locked helper paths do not exist.", call. = FALSE)
}
required <- c("haven", "dplyr", "readr", "survival", "survey", "ranger", "Hmisc")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Install required R packages: ", paste(missing, collapse = ", "), call. = FALSE)

old_define <- Sys.getenv("FT02X_DEFINE_ONLY", unset = NA_character_)
Sys.setenv(FT02X_DEFINE_ONLY = "TRUE")
source(code_paths[[1L]], local = .GlobalEnv, encoding = "UTF-8")
if (is.na(old_define)) Sys.unsetenv("FT02X_DEFINE_ONLY") else Sys.setenv(FT02X_DEFINE_ONLY = old_define)
source(code_paths[[2L]], local = .GlobalEnv, encoding = "UTF-8")

training <- readRDS(artifact_paths[["training"]])
representation <- readRDS(artifact_paths[["representation"]])
artifact <- readRDS(artifact_paths[["artifact"]])
if (training$manifest$n != 12646L || training$manifest$events_5y != 734L ||
    training$manifest$sorted_seqn_sha256 != "1c64bd2d232a331948009c94017e2f0b8542a71a90a7bddd54a0c7cc3cc89bb0") {
  stop("Frozen NHANES training interface failed integrity checks.", call. = FALSE)
}
if (representation$manifest$sorted_seqn_sha256 != training$manifest$sorted_seqn_sha256) {
  stop("Representation interface row identity differs.", call. = FALSE)
}

run_dir <- file.path(CFG$output_root, paste0("hrs_revision_components_", format(Sys.time(), "%Y%m%d_%H%M%S")))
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
  forbidden <- c("hhid", "pn", "seqn", "combined_id", "participant_id", "row_id", "prediction", "risk", "event", "time")
  if (any(tolower(names(x)) %in% forbidden)) stop("Identifier or row-level output boundary blocked ", filename, call. = FALSE)
  if (nrow(x) > 1000L) stop("Aggregate-size boundary blocked ", filename, call. = FALSE)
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

log_msg("HRS post-review component-representation analysis started; participant rows remain in memory.")
sources <- lapply(names(SOURCE_SPEC), function(nm) read_selected_source(path_map[[nm]], SOURCE_SPEC[[nm]], nm, log_msg))
names(sources) <- names(SOURCE_SPEC)
prepared <- lapply(names(sources), function(nm) prepare_source_for_join(sources[[nm]], nm))
names(prepared) <- names(sources)
if (!all(vapply(prepared, function(z) all(z$integrity$one_person_per_row), logical(1)))) {
  stop("Source identifier integrity failed.", call. = FALSE)
}
hrs <- join_hrs_sources(prepared)$data
if (nrow(hrs) != 9934L) stop("VBS-left-join row count differs from the locked analysis.", call. = FALSE)

fb <- build_feature_frames(hrs, artifact)
src <- fb$source
male <- !is.na(src$ragender) & src$ragender == 1
vbs_valid <- !is.na(src$VBS16VALID) & src$VBS16VALID == 1
candidate <- male & fb$anlr_valid & vbs_valid
outcome <- construct_followup_scenario(hrs, TIMING_SCENARIOS[TIMING_SCENARIOS$scenario == "PRIMARY_MIDPOINT", , drop = FALSE])
final <- candidate & outcome$outcome_usable
if (sum(male) != 4066L || sum(candidate) != 3937L || sum(final) != 3869L || sum(final & outcome$event_5y == 1L) != 643L) {
  stop("Frozen parent HRS cohort/event counts failed.", call. = FALSE)
}
age50 <- final & is.finite(fb$features$AGE) & fb$features$AGE >= 50
if (sum(age50) != 3842L || sum(age50 & outcome$event_5y == 1L) != 643L) {
  stop("Age >=50 HRS evaluation cohort failed.", call. = FALSE)
}

idx <- which(age50)
hrs_raw <- fb$features[idx, , drop = FALSE]
hrs_model <- apply_frozen_preprocessing(hrs_raw, artifact$preprocessing)
hrs_time <- outcome$time_5y[idx]
hrs_event <- outcome$event_5y[idx]
full_risk <- predict_rsf_risk(artifact$models$rsf_primary, hrs_model, 60)
normalize_metric_names <- function(z) {
  names(z) <- sub("\\.risk$", "", names(z))
  z
}
full_point <- normalize_metric_names(evaluate_model_point(hrs_time, hrs_event, full_risk))

expected_full <- c(
  harrell_c = 0.7831172585862679,
  auc_60_ipcw = 0.8040514748426396,
  average_precision_60_ipcw = 0.5195561752471558,
  brier_60_ipcw = 0.11260874884703759,
  calibration_slope_cox = 1.0059172081748649,
  observed_expected_ratio = 1.0656020286787173
)
equivalence <- data.frame(
  item = c("n", "deaths", names(expected_full)),
  observed = c(length(idx), sum(hrs_event), as.numeric(full_point[names(expected_full)])),
  expected = c(3842, 643, as.numeric(expected_full)),
  stringsAsFactors = FALSE
)
equivalence$absolute_difference <- abs(equivalence$observed - equivalence$expected)
equivalence$tolerance <- c(0, 0, rep(1e-10, length(expected_full)))
equivalence$pass <- equivalence$absolute_difference <= equivalence$tolerance
safe_write(equivalence, "00_full_anlr_equivalence.csv")
if (!isTRUE(all(equivalence$pass))) {
  stop("Age >=50 full-ANLR model did not reproduce archived performance; alternatives were not evaluated.", call. = FALSE)
}
log_msg("Full ANLR equivalence PASS; alternative component representations released.")

fit_rsf <- function(model_columns, extra = NULL, seed = CFG$seed) {
  d <- training$transformed_training_data
  if (!is.null(extra)) d <- cbind(d, extra)
  f <- stats::as.formula(paste("survival::Surv(time_5y,event_5y)~", paste(sprintf("`%s`", model_columns), collapse = "+")))
  set.seed(seed)
  ranger::ranger(
    f, data = d[, c("time_5y", "event_5y", model_columns), drop = FALSE],
    num.trees = 300L, mtry = 3L, min.node.size = 15L, splitrule = "logrank",
    replace = TRUE, sample.fraction = 1, case.weights = d$Weight, importance = "none",
    seed = seed, num.threads = 1L, write.forest = TRUE, keep.inbag = FALSE,
    respect.unordered.factors = "order", verbose = FALSE
  )
}
scale_with <- function(x, p) {
  x <- as.numeric(x); x[!is.finite(x)] <- NA; x[is.na(x)] <- p$median
  x <- pmin(pmax(x, p$lower_p01), p$upper_p99)
  (x - p$center) / p$scale
}
base_cols <- setdiff(training$manifest$model_column_order, "ANLR")
train_rep <- data.frame(
  albumin = scale_with(representation$components$albumin, representation$preprocessing$albumin),
  NLR = scale_with(representation$components$NLR, representation$preprocessing$NLR)
)
hrs_rep <- data.frame(
  albumin = scale_with(as.numeric(src$palb[idx]), representation$preprocessing$albumin),
  NLR = scale_with(as.numeric(src$paneu[idx]) / as.numeric(src$palym[idx]), representation$preprocessing$NLR)
)
specs <- list(
  ANLR = c(base_cols, "ANLR"),
  albumin = c(base_cols, "albumin"),
  NLR = c(base_cols, "NLR"),
  albumin_plus_NLR = c(base_cols, "albumin", "NLR")
)
risks <- list(ANLR = full_risk)
for (nm in setdiff(names(specs), "ANLR")) {
  component_cols <- intersect(c("albumin", "NLR"), specs[[nm]])
  fit <- fit_rsf(specs[[nm]], train_rep[, component_cols, drop = FALSE], CFG$seed)
  score <- cbind(hrs_model[, base_cols, drop = FALSE], hrs_rep[, component_cols, drop = FALSE])
  score <- score[, specs[[nm]], drop = FALSE]
  risks[[nm]] <- predict_rsf_risk(fit, score, 60)
}
metrics_keep <- names(expected_full)
point <- do.call(rbind, lapply(names(risks), function(m) {
  z <- normalize_metric_names(evaluate_model_point(hrs_time, hrs_event, risks[[m]]))
  data.frame(model = m, metric = metrics_keep, estimate = as.numeric(z[metrics_keep]),
             n = length(idx), deaths_by_60 = sum(hrs_event), stringsAsFactors = FALSE)
}))
safe_write(point, "01_component_model_point_metrics.csv")

# Shared paired participant bootstrap (seed = 20260915)
set.seed(CFG$seed + 100L)
boot_rows <- vector("list", CFG$bootstrap_reps)
for (b in seq_len(CFG$bootstrap_reps)) {
  ii <- sample.int(length(idx), length(idx), replace = TRUE)
  boot_rows[[b]] <- do.call(rbind, lapply(names(risks), function(m) {
    z <- tryCatch(normalize_metric_names(evaluate_model_point(hrs_time[ii], hrs_event[ii], risks[[m]][ii])),
                  error = function(e) setNames(rep(NA_real_, length(metrics_keep)), metrics_keep))
    data.frame(replicate = b, model = m, metric = metrics_keep,
               estimate = as.numeric(z[metrics_keep]), stringsAsFactors = FALSE)
  }))
  if (b %% 50L == 0L) log_msg("Paired participant bootstrap", b, "/", CFG$bootstrap_reps)
}
boot <- do.call(rbind, boot_rows)
intervals <- do.call(rbind, lapply(split(boot, interaction(boot$model, boot$metric, drop = TRUE)), function(z) {
  data.frame(model = z$model[[1L]], metric = z$metric[[1L]],
             ci_lower = unname(stats::quantile(z$estimate, .025, na.rm = TRUE, type = 6)),
             ci_upper = unname(stats::quantile(z$estimate, .975, na.rm = TRUE, type = 6)),
             successful_replicates = sum(is.finite(z$estimate)), stringsAsFactors = FALSE)
}))
absolute <- merge(point, intervals, by = c("model", "metric"), all.x = TRUE, sort = FALSE)
safe_write(absolute, "02_component_model_metrics_with_95CI.csv")

paired <- list()
for (alt in setdiff(names(risks), "ANLR")) {
  for (metric in c("auc_60_ipcw", "brier_60_ipcw")) {
    a <- boot[boot$model == alt & boot$metric == metric, c("replicate", "estimate")]
    r <- boot[boot$model == "ANLR" & boot$metric == metric, c("replicate", "estimate")]
    names(a)[2L] <- "alternative"
    names(r)[2L] <- "ANLR"
    z <- merge(a, r, by = "replicate", sort = TRUE)
    if (metric == "auc_60_ipcw") {
      delta <- z$alternative - z$ANLR
      orientation <- "ALTERNATIVE_MINUS_ANLR_POSITIVE_FAVORS_ALTERNATIVE"
    } else {
      delta <- z$ANLR - z$alternative
      orientation <- "ANLR_MINUS_ALTERNATIVE_BRIER_POSITIVE_FAVORS_ALTERNATIVE"
    }
    alt_point <- point$estimate[point$model == alt & point$metric == metric]
    ref_point <- point$estimate[point$model == "ANLR" & point$metric == metric]
    delta_point <- if (metric == "auc_60_ipcw") alt_point - ref_point else ref_point - alt_point
    paired[[paste(alt, metric)]] <- data.frame(
      alternative = alt, reference = "ANLR", metric = metric, orientation = orientation,
      alternative_estimate = alt_point, ANLR_estimate = ref_point, delta_estimate = delta_point,
      ci_lower = unname(stats::quantile(delta, .025, na.rm = TRUE, type = 6)),
      ci_upper = unname(stats::quantile(delta, .975, na.rm = TRUE, type = 6)),
      successful_replicates = sum(is.finite(delta)), requested_replicates = CFG$bootstrap_reps,
      n = length(idx), deaths_by_60 = sum(hrs_event), stringsAsFactors = FALSE
    )
  }
}
safe_write(do.call(rbind, paired), "03_paired_deltas_vs_ANLR.csv")
safe_write(data.frame(
  status = "PASS", analysis_label = "post_review_component_representation",
  HRS_tuning = FALSE, HRS_feature_selection = FALSE, HRS_scaling_estimation = FALSE,
  HRS_imputation_estimation = FALSE, participant_rows_written = FALSE,
  identifiers_written = FALSE, same_bootstrap_indices = TRUE,
  bootstrap_reps = CFG$bootstrap_reps, seed = CFG$seed
), "04_run_status.csv")
writeLines(capture.output(sessionInfo()), file.path(run_dir, "session_info.txt"), useBytes = TRUE)
log_msg("Completed HRS post-review component-representation analysis. Output:", run_dir)
