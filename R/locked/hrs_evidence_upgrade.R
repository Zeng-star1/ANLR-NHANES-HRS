#!/usr/bin/env Rscript
# RESEARCHER MANUAL EXECUTION ONLY. Codex must never execute this script.
# Participant rows and identifiers remain in memory. Only aggregate outputs are written.
options(stringsAsFactors = FALSE, warn = 1, scipen = 999, width = 160)

script_arg <- sub("^--file=", "", commandArgs(trailingOnly = FALSE)[grep("^--file=", commandArgs(trailingOnly = FALSE))])
script_dir <- normalizePath(dirname(script_arg), winslash = "/", mustWork = TRUE)
package_root <- normalizePath(file.path(script_dir, "..", ".."), winslash = "/", mustWork = TRUE)

env_text <- function(name, default) { z <- Sys.getenv(name, unset = ""); if (nzchar(z)) z else default }
env_int <- function(name, default) { z <- suppressWarnings(as.integer(env_text(name, as.character(default)))); if (is.na(z) || z < 0L) stop(name, " must be a nonnegative integer.", call. = FALSE); z }
normalize_safe <- function(path) tolower(gsub("\\\\", "/", normalizePath(path, winslash = "/", mustWork = FALSE)))
is_forbidden <- function(path) grepl("/hrs_external_validation/00_raw(/|$)", normalize_safe(path))

CONFIG_IS <- list(
  vbs_path = env_text("IS2C_HRS_VBS_PATH", ""),
  rand_path = env_text("IS2C_HRS_RAND_PATH", ""),
  tracker_path = env_text("IS2C_HRS_TRACKER_PATH", ""),
  fat2016_path = env_text("IS2C_HRS_FAT2016_PATH", ""),
  output_root = env_text("IS2C_HRS_OUTPUT_ROOT", file.path(package_root, "outputs", "hrs_aggregate")),
  bootstrap_reps = env_int("IS2C_HRS_BOOTSTRAP_REPS", 500L), seed = 20260815L,
  knots = c(0.996226415, 1.867924528, 2.578571429, 4.4), reference = 2.2,
  dca_thresholds = seq(.01, .30, .01), small_cell = 10L
)
input_paths <- unlist(CONFIG_IS[c("vbs_path", "rand_path", "tracker_path", "fat2016_path")], use.names = FALSE)
if (any(vapply(c(input_paths, CONFIG_IS$output_root), is_forbidden, logical(1)))) stop("A configured path enters prohibited HRS_external_validation/00_raw.", call. = FALSE)
if (any(!file.exists(input_paths))) stop("One or more researcher-configured HRS input files do not exist.", call. = FALSE)

required <- c("haven", "dplyr", "readr", "survival", "survey", "ranger", "Hmisc")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Install required R packages: ", paste(missing, collapse = ", "), call. = FALSE)

base_source <- file.path(script_dir, "hrs_core_functions.R")
old_define <- Sys.getenv("FT02X_DEFINE_ONLY", unset = NA_character_)
Sys.setenv(FT02X_DEFINE_ONLY = "TRUE")
source(base_source, local = .GlobalEnv, encoding = "UTF-8")
if (is.na(old_define)) Sys.unsetenv("FT02X_DEFINE_ONLY") else Sys.setenv(FT02X_DEFINE_ONLY = old_define)
source(file.path(script_dir, "full_model_equivalence_gate.R"), local = TRUE)
source(file.path(script_dir, "hrs_v4_helpers.R"), local = TRUE)

training <- readRDS(env_text("IS2C_TRAINING_INTERFACE_PATH", file.path(package_root, "outputs", "interfaces", "NHANES_FINAL_TRAINING_INTERFACE.rds")))
representation <- readRDS(env_text("IS2C_REPRESENTATION_INTERFACE_PATH", file.path(package_root, "outputs", "interfaces", "NHANES_REPRESENTATION_INTERFACE.rds")))
artifact <- readRDS(env_text("IS2C_FROZEN_ARTIFACT_PATH", file.path(package_root, "outputs", "frozen_model", "frozen_nhanes_legacy12_model.rds")))
if (training$manifest$n != 12646L || training$manifest$events_5y != 734L ||
    training$manifest$sorted_seqn_sha256 != "1c64bd2d232a331948009c94017e2f0b8542a71a90a7bddd54a0c7cc3cc89bb0") stop("NHANES_FINAL_TRAINING_INTERFACE_GATE failed.", call. = FALSE)
if (representation$manifest$sorted_seqn_sha256 != training$manifest$sorted_seqn_sha256) stop("Representation-row gate failed.", call. = FALSE)

run_dir <- file.path(CONFIG_IS$output_root, paste0("hrs_iscience_evidence_upgrade_", format(Sys.time(), "%Y%m%d_%H%M%S")))
if (dir.exists(run_dir) || file.exists(run_dir) || !dir.create(run_dir, recursive = TRUE, showWarnings = FALSE)) stop("Cannot create a new aggregate output directory.", call. = FALSE)
log_path <- file.path(run_dir, "run_log.txt")
log_msg <- function(...) { z <- paste(format(Sys.time(), "%Y-%m-%d %H:%M:%S %z"), paste(..., collapse = " "), sep = " | "); cat(z, "\n"); cat(z, "\n", file = log_path, append = TRUE) }
forbidden_cols <- c("hhid", "pn", "seqn", "combined_id", "participant_id", "row_id", "prediction", "risk", "event", "time")
safe_write <- function(x, filename) {
  x <- as.data.frame(x, check.names = FALSE)
  if (any(tolower(names(x)) %in% forbidden_cols)) stop("Aggregate-only output gate blocked ", filename, call. = FALSE)
  if (nrow(x) > 1000L) stop("Aggregate-sized output gate blocked ", filename, call. = FALSE)
  count_cols <- grep("(^n$|_n$|count|events|deaths)", names(x), ignore.case = TRUE, value = TRUE)
  for (nm in count_cols) { z <- suppressWarnings(as.numeric(x[[nm]])); idx <- is.finite(z) & z > 0 & z < CONFIG_IS$small_cell; x[[nm]][idx] <- NA; if (any(idx)) x[[paste0(nm, "_suppression")]] <- ifelse(idx, "SUPPRESSED_LT10", "") }
  readr::write_csv(x, file.path(run_dir, filename), na = "")
}

SOURCE_SPEC <- list(
  VBS = c("hhid", "pn", "palb", "palym", "paneu", "pamon", "pbun", "pchol", "pneut", "pwbc", "pvbs_n_days"),
  RAND = c("hhid", "pn", "ragender", "r13agey_e", "r13mstat", "h13inpovr", "r13diabe", "r13cancre"),
  TRACKER = c("HHID", "PN", "PIWYEAR", "PIWMONTH", "VBS16VALID", "KNOWNDECEASEDYR", "KNOWNDECEASEDMO", "KNOWNDECEASEDSOURCE", "LASTALIVEYR", "LASTALIVEMO", "LASTALIVESOURCE", "PVBSWGTR", "STRATUM", "SECU"),
  FAT2016 = c("hhid", "pn", "pc036", "pc053")
)
path_map <- list(VBS = CONFIG_IS$vbs_path, RAND = CONFIG_IS$rand_path, TRACKER = CONFIG_IS$tracker_path, FAT2016 = CONFIG_IS$fat2016_path)
log_msg("Manual HRS evidence-upgrade started; participant rows remain in memory.")
sources <- lapply(names(SOURCE_SPEC), function(nm) read_selected_source(path_map[[nm]], SOURCE_SPEC[[nm]], nm, log_msg)); names(sources) <- names(SOURCE_SPEC)
prepared <- lapply(names(sources), function(nm) prepare_source_for_join(sources[[nm]], nm)); names(prepared) <- names(sources)
if (!all(vapply(prepared, function(z) all(z$integrity$one_person_per_row), logical(1)))) stop("Source ID integrity gate failed.", call. = FALSE)
hrs <- join_hrs_sources(prepared)$data
if (nrow(hrs) != 9934L) stop("VBS left-join row-count gate failed.", call. = FALSE)
fb <- build_feature_frames(hrs, artifact)
src <- fb$source
male <- !is.na(src$ragender) & src$ragender == 1
vbs_valid <- !is.na(src$VBS16VALID) & src$VBS16VALID == 1
candidate <- male & fb$anlr_valid & vbs_valid
outcome <- construct_followup_scenario(hrs, TIMING_SCENARIOS[TIMING_SCENARIOS$scenario == "PRIMARY_MIDPOINT", , drop = FALSE])
final <- candidate & outcome$outcome_usable
# These counts match published Figure 1 and verify that the user's HRS extract
# reproduces the study cohort. Different HRS versions or extraction rules can
# yield different counts; disable this check to continue with such an extract.
EXPECTED_HRS_COUNTS <- list(
  male = 4066L,
  candidate = 3937L,
  final = 3869L,
  events_5y = 643L
)
if (isTRUE(getOption("anlr.verify_cohort_counts", TRUE))) {
  observed <- list(
    male = sum(male),
    candidate = sum(candidate),
    final = sum(final),
    events_5y = sum(final & outcome$event_5y == 1L)
  )
  mismatch <- names(observed)[
    vapply(
      names(observed),
      function(k) !identical(observed[[k]], EXPECTED_HRS_COUNTS[[k]]),
      logical(1)
    )
  ]
  if (length(mismatch)) {
    message("HRS cohort counts differ from the published analysis:")
    for (k in mismatch) {
      message(sprintf(
        "  %s: expected %d, observed %d",
        k, EXPECTED_HRS_COUNTS[[k]], observed[[k]]
      ))
    }
    stop(
      "Set options(anlr.verify_cohort_counts = FALSE) to proceed with a ",
      "differently derived HRS extract.",
      call. = FALSE
    )
  }
}
idx <- which(final)
hrs_raw <- fb$features[idx, , drop = FALSE]
hrs_model <- apply_frozen_preprocessing(hrs_raw, artifact$preprocessing)
hrs_time <- outcome$time_5y[idx]; hrs_event <- outcome$event_5y[idx]
full_risk <- predict_rsf_risk(artifact$models$rsf_primary, hrs_model, 60)
full_point <- evaluate_model_point(hrs_time, hrs_event, full_risk)
eq_gate <- assert_full_model_equivalence(full_point, length(idx), sum(hrs_event), 1e-10)
safe_write(eq_gate, "01_full_model_equivalence_gate.csv")
log_msg("Full model equivalence check PASS; reduced and representation analyses evaluated.")

fit_rsf <- function(model_columns, extra = NULL, seed = CONFIG_IS$seed) {
  d <- training$transformed_training_data
  if (!is.null(extra)) d <- cbind(d, extra)
  f <- stats::as.formula(paste("survival::Surv(time_5y,event_5y)~", paste(sprintf("`%s`", model_columns), collapse = "+")))
  set.seed(seed)
  ranger::ranger(f, data = d[, c("time_5y", "event_5y", model_columns), drop = FALSE], num.trees = 300L, mtry = 3L,
    min.node.size = 15L, splitrule = "logrank", replace = TRUE, sample.fraction = 1,
    case.weights = d$Weight, importance = "none", seed = seed, num.threads = 1L,
    write.forest = TRUE, keep.inbag = FALSE, respect.unordered.factors = "order", verbose = FALSE)
}
base_cols <- setdiff(training$manifest$model_column_order, "ANLR")
reduced_fit <- fit_rsf(base_cols)
reduced_risk <- predict_rsf_risk(reduced_fit, hrs_model[, base_cols, drop = FALSE], 60)
risks_ablation <- list(full = full_risk, reduced = reduced_risk)
ablation_point <- do.call(rbind, lapply(names(risks_ablation), function(m) {
  z <- evaluate_model_point(hrs_time, hrs_event, risks_ablation[[m]])
  data.frame(model = m, metric = names(z), estimate = as.numeric(z), n = length(idx), deaths = sum(hrs_event), stringsAsFactors = FALSE)
}))
safe_write(ablation_point, "02_external_ablation_metrics.csv")

scale_with <- function(x, p) { x <- as.numeric(x); x[!is.finite(x)] <- NA; x[is.na(x)] <- p$median; x <- pmin(pmax(x, p$lower_p01), p$upper_p99); (x - p$center) / p$scale }
train_rep <- data.frame(albumin = scale_with(representation$components$albumin, representation$preprocessing$albumin), NLR = scale_with(representation$components$NLR, representation$preprocessing$NLR))
hrs_albumin_raw <- as.numeric(src$palb[idx]); hrs_nlr_raw <- as.numeric(src$paneu[idx]) / as.numeric(src$palym[idx])
hrs_rep <- data.frame(albumin = scale_with(hrs_albumin_raw, representation$preprocessing$albumin), NLR = scale_with(hrs_nlr_raw, representation$preprocessing$NLR))
specs <- list(base_ANLR = c(base_cols, "ANLR"), base_albumin = c(base_cols, "albumin"), base_NLR = c(base_cols, "NLR"), base_albumin_NLR = c(base_cols, "albumin", "NLR"))
rep_risks <- list(base_ANLR = full_risk)
for (nm in setdiff(names(specs), "base_ANLR")) {
  extras <- train_rep[, intersect(c("albumin", "NLR"), specs[[nm]]), drop = FALSE]
  fit <- fit_rsf(specs[[nm]], extras, CONFIG_IS$seed)
  score <- cbind(hrs_model[, base_cols, drop = FALSE], hrs_rep[, intersect(c("albumin", "NLR"), specs[[nm]]), drop = FALSE])
  score <- score[, specs[[nm]], drop = FALSE]
  rep_risks[[nm]] <- predict_rsf_risk(fit, score, 60)
}
rep_point <- do.call(rbind, lapply(names(rep_risks), function(m) { z <- evaluate_model_point(hrs_time, hrs_event, rep_risks[[m]]); data.frame(model = m, metric = names(z), estimate = as.numeric(z), n = length(idx), deaths = sum(hrs_event), stringsAsFactors = FALSE) }))
safe_write(rep_point, "03_representation_metrics.csv")

# Paired bootstrap: all metrics remain paired on identical resampled HRS rows.
set.seed(CONFIG_IS$seed + 100L)
boot_rows <- vector("list", CONFIG_IS$bootstrap_reps)
dca_boot_rows <- vector("list", CONFIG_IS$bootstrap_reps)
all_risks <- c(risks_ablation, rep_risks)
for (b in seq_len(CONFIG_IS$bootstrap_reps)) {
  ii <- sample.int(length(idx), length(idx), replace = TRUE)
  met <- lapply(all_risks, function(r) tryCatch(evaluate_model_point(hrs_time[ii], hrs_event[ii], r[ii]), error = function(e) rep(NA_real_, 10L)))
  boot_rows[[b]] <- do.call(rbind, lapply(names(met), function(m) data.frame(replicate = b, model = m, metric = names(met[[m]]), estimate = as.numeric(met[[m]]))))
  dc <- make_dca_curve(hrs_time[ii], hrs_event[ii], list(full = full_risk[ii], reduced = reduced_risk[ii]), CONFIG_IS$dca_thresholds)
  dc_full <- dc[dc$model == "full", c("threshold", "net_benefit"), drop = FALSE]
  dc_reduced <- dc[dc$model == "reduced", c("threshold", "net_benefit"), drop = FALSE]
  names(dc_full)[2L] <- "full"
  names(dc_reduced)[2L] <- "reduced"
  dc_pair <- merge(dc_full, dc_reduced, by = "threshold", sort = TRUE)
  if (nrow(dc_pair) != length(CONFIG_IS$dca_thresholds)) stop("Bootstrap DCA threshold alignment failed.", call. = FALSE)
  dca_boot_rows[[b]] <- data.frame(replicate = b, threshold = dc_pair$threshold,
                                   full_minus_reduced = dc_pair$full - dc_pair$reduced,
                                   stringsAsFactors = FALSE)
  if (b %% 50L == 0L) log_msg("Paired bootstrap", b, "/", CONFIG_IS$bootstrap_reps)
}
boot <- do.call(rbind, boot_rows)
dca_boot <- do.call(rbind, dca_boot_rows)
boot_summary <- do.call(rbind, lapply(split(boot, interaction(boot$model, boot$metric, drop = TRUE)), function(z) data.frame(model = z$model[[1L]], metric = z$metric[[1L]], ci_lower = unname(stats::quantile(z$estimate, .025, na.rm = TRUE, type = 6)), ci_upper = unname(stats::quantile(z$estimate, .975, na.rm = TRUE, type = 6)), successful_replicates = sum(is.finite(z$estimate)))))
safe_write(boot_summary, "04_paired_bootstrap_intervals.csv")
paired_outputs <- write_v4_paired_outputs(
  boot = boot, ablation_point = ablation_point, rep_point = rep_point,
  dca_boot = dca_boot, reps = CONFIG_IS$bootstrap_reps, safe_write = safe_write
)
dca <- make_dca_curve(hrs_time, hrs_event, risks_ablation, CONFIG_IS$dca_thresholds)
dca$model_role[is.na(dca$model_role)] <- dca$model[is.na(dca$model_role)]
safe_write(dca, "05_external_ablation_dca.csv")
calibration_groups <- make_calibration_groups(hrs_time, hrs_event, risks_ablation, groups = 10L)
calibration_groups$model_role[is.na(calibration_groups$model_role)] <- calibration_groups$model[is.na(calibration_groups$model_role)]
safe_write(calibration_groups, "13_external_ablation_grouped_calibration.csv")

# Direct HRS ANLR association, using explicit complete cases for the declared variables only.
assoc <- data.frame(time_5y = hrs_time, event_5y = hrs_event, hrs_raw,
  weight = as.numeric(src$PVBSWGTR[idx]), stratum = as.numeric(src$STRATUM[idx]), psu = as.numeric(src$SECU[idx]), check.names = FALSE)
adj <- setdiff(names(hrs_raw), "ANLR")
needed <- c("time_5y", "event_5y", "ANLR", adj, "weight", "stratum", "psu")
cc <- stats::complete.cases(assoc[, needed, drop = FALSE]) & assoc$weight > 0
ad <- assoc[cc, needed, drop = FALSE]
if (nrow(ad) < 100L || sum(ad$event_5y) < 50L) stop("Direct association sample/event gate failed.", call. = FALSE)
basis <- Hmisc::rcspline.eval(ad$ANLR, knots = CONFIG_IS$knots, inclx = TRUE)
colnames(basis) <- c("ANLR_linear", "ANLR_rcs1", "ANLR_rcs2")
ad <- cbind(ad, basis)
des <- survey::svydesign(ids = ~psu, strata = ~stratum, weights = ~weight, nest = TRUE, data = ad)
rhs <- paste(c(colnames(basis), sprintf("`%s`", adj)), collapse = "+")
fit_rcs <- survey::svycoxph(stats::as.formula(paste("survival::Surv(time_5y,event_5y)~", rhs)), design = des)
overall <- survey::regTermTest(fit_rcs, ~ANLR_linear + ANLR_rcs1 + ANLR_rcs2)
nonlinear <- survey::regTermTest(fit_rcs, ~ANLR_rcs1 + ANLR_rcs2)
assoc_tests <- data.frame(analysis = "HRS_full_survey_design", n = nrow(ad), deaths = sum(ad$event_5y),
  overall_p = overall$p, nonlinearity_p = nonlinear$p, knots = paste(CONFIG_IS$knots, collapse = "|"), reference = CONFIG_IS$reference, stringsAsFactors = FALSE)
safe_write(assoc_tests, "06_direct_anlr_rcs_tests.csv")
grid_x <- seq(max(min(ad$ANLR), CONFIG_IS$knots[[1L]]), min(max(ad$ANLR), CONFIG_IS$knots[[4L]]), length.out = 100L)
refrow <- lapply(ad[, adj, drop = FALSE], function(z) if (all(z %in% c(0, 1, NA))) as.numeric(names(sort(table(z), decreasing = TRUE))[[1L]]) else stats::median(z, na.rm = TRUE))
newd <- as.data.frame(refrow)[rep(1, length(grid_x)), , drop = FALSE]
gb <- Hmisc::rcspline.eval(grid_x, knots = CONFIG_IS$knots, inclx = TRUE); colnames(gb) <- colnames(basis)
newd <- cbind(newd, gb)
rb <- Hmisc::rcspline.eval(CONFIG_IS$reference, knots = CONFIG_IS$knots, inclx = TRUE); colnames(rb) <- colnames(basis)
refd <- cbind(as.data.frame(refrow), rb)
coef_names <- names(stats::coef(fit_rcs))
if (is.null(coef_names) || anyNA(coef_names) || any(coef_names == "") || anyDuplicated(coef_names)) {
  stop("RCS prediction grid coefficient-name gate failed.", call. = FALSE)
}
X_all <- stats::model.matrix(delete.response(stats::terms(fit_rcs)), newd)
Xr_all <- stats::model.matrix(delete.response(stats::terms(fit_rcs)), refd)
missing_grid_columns <- union(setdiff(coef_names, colnames(X_all)), setdiff(coef_names, colnames(Xr_all)))
if (length(missing_grid_columns)) {
  stop("RCS prediction grid is missing fitted coefficient column(s): ", paste(missing_grid_columns, collapse = ", "), call. = FALSE)
}
X <- X_all[, coef_names, drop = FALSE]
Xr <- Xr_all[, coef_names, drop = FALSE]
deltaX <- sweep(X, 2, Xr[1, ], "-")
if (ncol(deltaX) != length(stats::coef(fit_rcs))) stop("RCS prediction grid alignment gate failed.", call. = FALSE)
lp <- as.numeric(deltaX %*% stats::coef(fit_rcs)); se <- sqrt(rowSums((deltaX %*% stats::vcov(fit_rcs)) * deltaX))
safe_write(data.frame(ANLR = grid_x, HR = exp(lp), lower = exp(lp - 1.96 * se), upper = exp(lp + 1.96 * se)), "07_direct_anlr_rcs_grid.csv")
ph <- tryCatch(survival::cox.zph(fit_rcs), error = function(e) NULL)
if (!is.null(ph)) safe_write(data.frame(term = rownames(ph$table), chisq = ph$table[, "chisq"], df = ph$table[, "df"], p = ph$table[, "p"]), "08_direct_anlr_ph_diagnostics.csv")

run_v4_association_sensitivities(
  hrs = hrs, fb = fb, candidate = candidate, primary_outcome = outcome,
  training = training, knots = CONFIG_IS$knots, reference = CONFIG_IS$reference,
  safe_write = safe_write
)
write_v4_cross_cohort(training, hrs_raw, hrs_event, safe_write)

safe_write(data.frame(
  item = c("status", "hrs_person_rows_written", "identifiers_written", "full_equivalence",
           "paired_ablation_deltas", "paired_dca_deltas", "association_sensitivities",
           "cross_cohort_table", "nhanes_row_hash"),
  value = c("RUN_COMPLETE", FALSE, FALSE, TRUE, TRUE, TRUE, TRUE, TRUE,
            training$manifest$sorted_seqn_sha256), stringsAsFactors = FALSE),
  "09_run_status.csv")
writeLines(c(
  "# HRS iScience integration handoff", "", "Status: RUN_COMPLETE.", "",
  "The full-model equivalence check passed before reduced or representation analyses.",
  "Paired metric deltas, paired DCA deltas, grouped calibration, association sensitivities,",
  "cross-cohort summaries, and aggregate-only privacy status are included for result routing."
), file.path(run_dir, "MANUSCRIPT_INTEGRATION_HANDOFF.md"), useBytes = TRUE)
log_msg("Completed HRS evidence upgrade. Aggregate output directory:", run_dir)
write_v4_manifest(run_dir, safe_write)
message("Aggregate output directory: ", run_dir)
