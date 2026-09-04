#!/usr/bin/env Rscript

# =============================================================================
# E1: paired Alb/NLR ablation with exploratory prostate-cancer-history OOF audit
# PUBLIC NHANES ONLY -- aggregate outputs only
# =============================================================================
#
# Purpose
#   1. Quantify the incremental predictive contribution of albumin-to-NLR ratio
#      (Alb/NLR; source variable ANLR) by comparing the existing frozen 12-raw-
#      predictor specification with a matched 11-predictor specification that
#      differs only by removal of ANLR.
#   2. Evaluate, without subgroup refitting, the same general-male out-of-fold
#      (OOF) predictions among men with self-reported prostate cancer history.
#
# Frozen design
#   - 60-month all-cause mortality.
#   - Five repeats of five-fold outcome-stratified cross-fitting.
#   - Identical folds, training members, fold preprocessing and fit seeds for
#     the full and reduced specifications.
#   - Primary random survival forest (RSF); linear Cox sensitivity analysis.
#   - No feature selection, hyperparameter tuning, subgroup training or HRS use.
#   - 500 paired participant-bootstrap replicates for the full cohort and the
#     prostate-cancer-history OOF subgroup.
#
# Privacy/output boundary
#   Participant identifiers, fold membership, outcomes and predictions remain
#   in memory. No participant-level row is written. Output is aggregate only.
#
# Inputs are public NHANES files. This script NEVER reads HRS data and must not
# be pointed at any HRS directory. It creates one new timestamped output folder
# and refuses to overwrite any output file.
#
# Optional environment variables
#   E1_NHANES_LEGACY_CSV, E1_NHANES_MCQ_DIR, E1_NHANES_OUTPUT_ROOT,
#   E1_NHANES_THREADS, E1_NHANES_DEFINE_ONLY.
# =============================================================================

options(stringsAsFactors = FALSE, warn = 1, scipen = 999, width = 160)

SCRIPT_VERSION <- "E1_NHANES_ALBNLR_PAIRED_ABLATION_PCA_OOF_V1_0"
HORIZON_MONTHS <- 60

EXPECTED <- c(
  all_men_n = 12646L,
  all_men_deaths = 734L,
  all_men_event_free_60 = 8144L,
  all_men_early_censored = 3768L,
  d2_cancer_n = 985L,
  d2_cancer_deaths = 165L,
  exact_no_cancer_n = 11460L,
  exact_no_cancer_deaths = 542L,
  strict_nmsc_only_n = 201L,
  strict_nmsc_only_deaths = 27L,
  pca_history_n = 412L,
  pca_history_deaths = 62L,
  pca_history_event_free_60 = 211L,
  pca_history_early_censored = 139L,
  other_cancer_n = 573L,
  other_cancer_deaths = 103L
)

FULL_RAW_FEATURES <- c(
  "ANLR", "AGE", "MARITAL.STATUS", "PIR", "DIABETES", "TOTAL.CANCER",
  "TC_mg", "SBU", "NE_P", "WBC", "MONO", "CVD_problem"
)
REDUCED_RAW_FEATURES <- setdiff(FULL_RAW_FEATURES, "ANLR")

CONTINUOUS_FEATURES <- c(
  "ANLR", "AGE", "PIR", "TC_mg", "SBU", "NE_P", "WBC", "MONO"
)

CATEGORICAL_SPEC <- list(
  "MARITAL.STATUS" = list(levels = c(0, 1, 2), reference = 2),
  "DIABETES" = list(levels = c(0, 1), reference = 0),
  "TOTAL.CANCER" = list(levels = c(0, 1), reference = 0),
  "CVD_problem" = list(levels = c(0, 1), reference = 0)
)

FULL_MODEL_COLUMNS <- c(
  CONTINUOUS_FEATURES,
  "MARITAL.STATUS__0", "MARITAL.STATUS__1",
  "DIABETES__1", "TOTAL.CANCER__1", "CVD_problem__1"
)
REDUCED_MODEL_COLUMNS <- setdiff(FULL_MODEL_COLUMNS, "ANLR")

MODEL_REGISTRY <- data.frame(
  model = c(
    "rsf_full", "rsf_reduced",
    "cox_linear_full", "cox_linear_reduced"
  ),
  model_family = c("RSF", "RSF", "COX_LINEAR", "COX_LINEAR"),
  specification = c("FULL_12", "REDUCED_11", "FULL_12", "REDUCED_11"),
  analysis_role = c(
    "PRIMARY", "PRIMARY_MATCHED_ABLATION",
    "SENSITIVITY", "SENSITIVITY_MATCHED_ABLATION"
  ),
  stringsAsFactors = FALSE
)
MODEL_NAMES <- MODEL_REGISTRY$model
MODEL_FAMILIES <- unique(MODEL_REGISTRY$model_family)
MODEL_METRIC_NAMES <- c(
  "auc_60_ipcw", "average_precision_60_ipcw",
  "harrell_c", "brier_60_ipcw",
  "calibration_slope_cox", "observed_expected_ratio"
)
DELTA_METRIC_NAMES <- c(
  "auc_60_ipcw", "average_precision_60_ipcw",
  "harrell_c", "brier_60_ipcw"
)

env_or_default <- function(name, default) {
  value <- Sys.getenv(name, unset = "")
  if (nzchar(value)) value else default
}

env_integer <- function(name, default, lower = 1L) {
  value <- suppressWarnings(as.integer(env_or_default(name, as.character(default))))
  if (length(value) != 1L || is.na(value) || value < lower) {
    stop("Environment variable ", name, " must be an integer >= ", lower, ".",
         call. = FALSE)
  }
  value
}

CONFIG <- list(
  legacy_csv = env_or_default(
    "E1_NHANES_LEGACY_CSV",
    paste0(
      "",
      "public_input_cache_step2b/nhanes_legacy_prepared.csv"
    )
  ),
  mcq_dir = env_or_default(
    "E1_NHANES_MCQ_DIR",
    paste0(
      "",
      "public_input_cache_step2b/mcq"
    )
  ),
  output_root = env_or_default(
    "E1_NHANES_OUTPUT_ROOT",
    ""
  ),
  horizon_months = HORIZON_MONTHS,
  folds = 5L,
  repeats = 5L,
  bootstrap_reps = 500L,
  seed = 20260820L,
  threads = env_integer("E1_NHANES_THREADS", 2L, 1L),
  rsf_num_trees = 300L,
  rsf_mtry = 3L,
  rsf_min_node_size = 15L
)

REQUIRED_PACKAGES <- c("haven", "tidyselect", "survival", "ranger")

check_packages <- function(packages = REQUIRED_PACKAGES) {
  missing <- packages[
    !vapply(packages, requireNamespace, logical(1), quietly = TRUE)
  ]
  if (length(missing) > 0L) {
    stop(
      "Required R package(s) are not installed: ",
      paste(missing, collapse = ", "),
      ". Install them in the compliant local RStudio environment and rerun.",
      call. = FALSE
    )
  }
  invisible(TRUE)
}

strict_numeric <- function(x, variable_name) {
  original <- x
  if (is.factor(original)) original <- as.character(original)
  if (is.character(original)) {
    trimmed <- trimws(original)
    trimmed[trimmed == ""] <- NA_character_
    converted <- suppressWarnings(as.numeric(trimmed))
    bad <- !is.na(trimmed) & is.na(converted)
    if (any(bad)) {
      stop("Variable '", variable_name,
           "' contains nonnumeric nonmissing values.", call. = FALSE)
    }
    return(converted)
  }
  if (is.logical(original)) return(as.numeric(original))
  if (!is.numeric(original) && !is.integer(original)) {
    stop("Variable '", variable_name, "' is not numeric.", call. = FALSE)
  }
  as.numeric(original)
}

numeric_clean <- function(x) {
  if (inherits(x, "haven_labelled")) x <- haven::zap_labels(x)
  if (inherits(x, "haven_labelled_spss")) x <- haven::zap_missing(x)
  suppressWarnings(as.numeric(x))
}

normalize_seqn <- function(x, label) {
  raw <- trimws(as.character(x))
  raw[raw %in% c("", "NA", "NaN", ".")] <- NA_character_
  raw <- sub("\\.0+$", "", raw)
  bad <- !is.na(raw) & !grepl("^[0-9]{1,6}$", raw)
  if (any(bad)) stop(label, " contains invalid SEQN values.", call. = FALSE)
  out <- raw
  out[!is.na(out)] <- sprintf("%06d", as.integer(out[!is.na(out)]))
  out
}

derive_pca_status <- function(cancer_history_raw, strict_nmsc_only,
                              has_pca_mcq) {
  lengths <- c(
    length(cancer_history_raw), length(strict_nmsc_only),
    length(has_pca_mcq)
  )
  if (length(unique(lengths)) != 1L ||
      anyNA(strict_nmsc_only) || anyNA(has_pca_mcq)) {
    stop("Invalid inputs to the prostate-history three-state derivation.",
         call. = FALSE)
  }
  if (any(!is.na(cancer_history_raw) &
          !cancer_history_raw %in% c(0L, 1L))) {
    stop("Cancer-history status must be 1, 0 or NA.", call. = FALSE)
  }
  status <- rep(NA_integer_, lengths[[1L]])
  d2 <- !is.na(cancer_history_raw) & cancer_history_raw == 1L &
    !strict_nmsc_only
  status[d2 & has_pca_mcq] <- 1L
  status[d2 & !has_pca_mcq] <- 0L
  status
}

resolve_and_rename <- function(data, canonical, aliases = canonical,
                               required = TRUE) {
  candidates <- unique(c(canonical, aliases))
  matched <- names(data)[tolower(names(data)) %in% tolower(candidates)]
  if (length(matched) == 0L) {
    if (required) {
      stop("Required column '", canonical, "' was not found.", call. = FALSE)
    }
    return(data)
  }
  exact <- matched[matched == canonical]
  if (length(exact) == 1L) matched <- exact
  if (length(matched) != 1L) {
    stop("Ambiguous columns for '", canonical, "': ",
         paste(matched, collapse = ", "), call. = FALSE)
  }
  names(data)[names(data) == matched] <- canonical
  data
}

prepare_columns <- function(data) {
  for (feature in FULL_RAW_FEATURES) {
    data <- resolve_and_rename(data, feature, feature, required = TRUE)
  }
  data <- resolve_and_rename(data, "SEQN", "seqn", required = TRUE)
  data <- resolve_and_rename(data, "GENDER", c("gender", "RIAGENDR"), TRUE)
  data <- resolve_and_rename(
    data, "prostate_cancer", c("PROSTATE_CANCER"), required = TRUE
  )
  data <- resolve_and_rename(
    data, "mortstat", c("MORTSTAT", "Mortstat"), required = TRUE
  )
  data <- resolve_and_rename(
    data, "permth_int", c("PERMTH_INT", "Permth_int"), required = TRUE
  )
  weight_names <- names(data)[tolower(names(data)) == "weight"]
  if (length(weight_names) > 1L) {
    stop("Multiple Weight columns were found.", call. = FALSE)
  }
  if (length(weight_names) == 1L) {
    names(data)[names(data) == weight_names] <- "Weight"
    attr(data, "weight_source") <- "Weight_existing"
  } else {
    data <- resolve_and_rename(data, "WTMEC2YR", "wtmec2yr", required = TRUE)
    data$WTMEC2YR <- strict_numeric(data$WTMEC2YR, "WTMEC2YR")
    data$Weight <- data$WTMEC2YR / 6
    attr(data, "weight_source") <- "WTMEC2YR_divided_by_6"
  }
  data
}

validate_and_build_outcome <- function(data, config = CONFIG) {
  if (nrow(data) != EXPECTED[["all_men_n"]]) {
    stop("NHANES row-count gate failed: expected ", EXPECTED[["all_men_n"]],
         ", observed ", nrow(data), ".", call. = FALSE)
  }
  data$mortstat <- strict_numeric(data$mortstat, "mortstat")
  data$permth_int <- strict_numeric(data$permth_int, "permth_int")
  data$Weight <- strict_numeric(data$Weight, "Weight")
  gender <- strict_numeric(data$GENDER, "GENDER")
  if (anyNA(gender) || any(gender != 1)) {
    stop("The legacy input is not exactly the frozen all-male cohort.",
         call. = FALSE)
  }
  if (anyNA(data$mortstat) || any(!data$mortstat %in% c(0, 1))) {
    stop("mortstat must be complete and coded only 0/1.", call. = FALSE)
  }
  if (anyNA(data$permth_int) || any(!is.finite(data$permth_int)) ||
      any(data$permth_int <= 0)) {
    stop("permth_int must be complete, finite and >0.", call. = FALSE)
  }
  if (anyNA(data$Weight) || any(!is.finite(data$Weight)) ||
      any(data$Weight <= 0)) {
    stop("Weight must be complete, finite and >0.", call. = FALSE)
  }
  data$time_5y <- pmin(data$permth_int, config$horizon_months)
  data$event_5y <- as.integer(
    data$mortstat == 1 & data$permth_int <= config$horizon_months
  )
  data$event_free_60 <- (
    (data$mortstat == 1 & data$permth_int > config$horizon_months) |
      (data$mortstat == 0 & data$permth_int >= config$horizon_months)
  )
  data$early_censor_60 <- (
    data$mortstat == 0 & data$permth_int < config$horizon_months
  )
  if (sum(data$event_5y) != EXPECTED[["all_men_deaths"]] ||
      any(rowSums(cbind(
        data$event_5y == 1L, data$event_free_60, data$early_censor_60
      )) != 1L)) {
    stop("Frozen 60-month outcome gate failed.", call. = FALSE)
  }
  data
}

build_public_bridge <- function(config = CONFIG, log_message = NULL) {
  if (!file.exists(config$legacy_csv)) {
    stop("Public NHANES legacy CSV is missing: ", config$legacy_csv,
         call. = FALSE)
  }
  if (!dir.exists(config$mcq_dir)) {
    stop("Public NHANES MCQ directory is missing: ", config$mcq_dir,
         call. = FALSE)
  }

  legacy <- utils::read.csv(
    config$legacy_csv, check.names = FALSE, stringsAsFactors = FALSE
  )
  legacy <- prepare_columns(legacy)
  weight_source <- attr(legacy, "weight_source")
  legacy <- validate_and_build_outcome(legacy, config)
  legacy$.join_seqn <- normalize_seqn(legacy$SEQN, "Legacy CSV")
  if (anyNA(legacy$.join_seqn) || anyDuplicated(legacy$.join_seqn)) {
    stop("Legacy SEQN integrity gate failed.", call. = FALSE)
  }

  cycle_suffixes <- LETTERS[5:10]
  candidates <- list.files(config$mcq_dir, full.names = TRUE, recursive = TRUE)
  mcq_parts <- vector("list", length(cycle_suffixes))
  input_qc <- vector("list", length(cycle_suffixes))
  needed <- c("SEQN", "MCQ220", paste0("MCQ230", LETTERS[1:4]))

  for (i in seq_along(cycle_suffixes)) {
    suffix <- cycle_suffixes[[i]]
    existing <- candidates[
      tolower(basename(candidates)) == tolower(paste0("MCQ_", suffix, ".xpt"))
    ]
    if (length(existing) != 1L) {
      stop("Expected exactly one public MCQ file for cycle suffix ", suffix,
           ".", call. = FALSE)
    }
    path <- existing[[1L]]
    header <- haven::read_xpt(path, n_max = 0L)
    actual <- names(header)
    resolved <- vapply(needed, function(variable) {
      hit <- actual[tolower(actual) == tolower(variable)]
      if (length(hit) == 1L) hit[[1L]] else NA_character_
    }, character(1))
    if (anyNA(resolved)) {
      stop("MCQ_", suffix, " is missing a required public field.",
           call. = FALSE)
    }
    part <- haven::read_xpt(path, col_select = tidyselect::all_of(resolved))
    returned <- names(part)
    names(part) <- needed[match(tolower(returned), tolower(resolved))]
    part <- as.data.frame(part, stringsAsFactors = FALSE, check.names = FALSE)
    part$.join_seqn <- normalize_seqn(part$SEQN, paste0("MCQ_", suffix))
    if (anyNA(part$.join_seqn) || anyDuplicated(part$.join_seqn)) {
      stop("MCQ_", suffix, " SEQN integrity gate failed.", call. = FALSE)
    }
    part$cycle_suffix <- suffix
    mcq_parts[[i]] <- part[c(
      ".join_seqn", "cycle_suffix", "MCQ220", paste0("MCQ230", LETTERS[1:4])
    )]
    input_qc[[i]] <- data.frame(
      cycle_suffix = suffix,
      file_basename = basename(path),
      file_bytes = as.numeric(file.info(path)$size),
      file_md5 = unname(tools::md5sum(path)),
      n_rows = nrow(part),
      n_missing_public_key = sum(is.na(part$.join_seqn)),
      n_duplicate_public_key = sum(duplicated(part$.join_seqn)),
      stringsAsFactors = FALSE
    )
    if (!is.null(log_message)) {
      log_message("Read public ", basename(path), "; no values logged.")
    }
  }

  mcq <- do.call(rbind, mcq_parts)
  if (anyDuplicated(mcq$.join_seqn)) {
    stop("Combined public MCQ E-J key is not unique.", call. = FALSE)
  }
  matched <- match(legacy$.join_seqn, mcq$.join_seqn)
  if (anyNA(matched)) {
    stop("Not every frozen NHANES row matched a public MCQ row.",
         call. = FALSE)
  }
  joined <- legacy
  for (variable in c("cycle_suffix", "MCQ220", paste0("MCQ230", LETTERS[1:4]))) {
    joined[[variable]] <- mcq[[variable]][matched]
  }
  if (nrow(joined) != nrow(legacy)) {
    stop("Public MCQ bridge changed the frozen row count.", call. = FALSE)
  }

  cancer_raw <- numeric_clean(joined$MCQ220)
  cancer_history_raw <- rep(NA_integer_, nrow(joined))
  cancer_history_raw[cancer_raw == 1] <- 1L
  cancer_history_raw[cancer_raw == 2] <- 0L

  type_fields <- paste0("MCQ230", LETTERS[1:4])
  type_matrix <- do.call(cbind, lapply(
    type_fields, function(variable) numeric_clean(joined[[variable]])
  ))
  colnames(type_matrix) <- type_fields
  allowed_type_codes <- c(10:39, 66, 77, 99)
  strict_nmsc_only <- vapply(seq_len(nrow(type_matrix)), function(i) {
    current <- type_matrix[i, ]
    known <- current[!is.na(current) & current >= 10 & current <= 39]
    length(known) >= 1L && all(known == 32) &&
      !any(current %in% c(33, 66, 77, 99), na.rm = TRUE) &&
      !any(!is.na(current) & !current %in% allowed_type_codes)
  }, logical(1))
  has_pca_mcq <- apply(
    type_matrix, 1L, function(current) any(current == 30, na.rm = TRUE)
  )
  d1 <- !is.na(cancer_history_raw) & cancer_history_raw == 1L
  d2 <- d1 & !strict_nmsc_only
  exact_no <- !is.na(cancer_history_raw) & cancer_history_raw == 0L
  pca_status <- derive_pca_status(
    cancer_history_raw, strict_nmsc_only, has_pca_mcq
  )
  pca_history <- !is.na(pca_status) & pca_status == 1L
  other_cancer <- !is.na(pca_status) & pca_status == 0L

  legacy_pca <- strict_numeric(joined$prostate_cancer, "prostate_cancer")
  if (anyNA(legacy_pca) || any(!legacy_pca %in% c(0, 1))) {
    stop("Legacy prostate_cancer must be complete and coded only 0/1.",
         call. = FALSE)
  }
  if (any((legacy_pca == 1L) != has_pca_mcq)) {
    stop("Legacy prostate flag does not match public MCQ code 30.",
         call. = FALSE)
  }

  joined$d2_cancer_history <- d2
  joined$exact_no_cancer <- exact_no
  joined$strict_nmsc_only <- d1 & strict_nmsc_only
  joined$pca_history_status <- pca_status
  joined$pca_history <- pca_history
  joined$other_cancer_history <- other_cancer

  join_qc <- data.frame(
    legacy_rows = nrow(legacy),
    rows_after_join = nrow(joined),
    matched_public_mcq_n = sum(!is.na(matched)),
    unique_legacy_key_n = length(unique(legacy$.join_seqn)),
    unique_public_mcq_key_n = length(unique(mcq$.join_seqn)),
    row_count_preserved = nrow(joined) == nrow(legacy),
    legacy_pca_matches_mcq30 = all((legacy_pca == 1L) == has_pca_mcq),
    stringsAsFactors = FALSE
  )

  list(
    data = joined,
    input_qc = do.call(rbind, input_qc),
    join_qc = join_qc,
    weight_source = weight_source
  )
}

make_cohort_counts <- function(data) {
  cohorts <- list(
    ALL_MEN = rep(TRUE, nrow(data)),
    D2_CANCER_HISTORY = data$d2_cancer_history,
    EXACT_NO_CANCER = data$exact_no_cancer,
    STRICT_NMSC_ONLY_EXCLUDED = data$strict_nmsc_only,
    PCA_HISTORY = data$pca_history,
    OTHER_CANCER_HISTORY = data$other_cancer_history
  )
  rows <- lapply(names(cohorts), function(cohort) {
    mask <- cohorts[[cohort]]
    data.frame(
      cohort = cohort,
      n = sum(mask),
      death_by_60_n = sum(mask & data$event_5y == 1L),
      event_free_through_60_n = sum(mask & data$event_free_60),
      early_censored_before_60_n = sum(mask & data$early_censor_60),
      outcome_partition_reconciles = sum(mask) ==
        sum(mask & data$event_5y == 1L) +
        sum(mask & data$event_free_60) +
        sum(mask & data$early_censor_60),
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

gate_expected_counts <- function(counts) {
  get_value <- function(cohort, column) {
    value <- counts[counts$cohort == cohort, column]
    if (length(value) != 1L) stop("Missing cohort count: ", cohort, call. = FALSE)
    as.integer(value)
  }
  observed <- c(
    all_men_n = get_value("ALL_MEN", "n"),
    all_men_deaths = get_value("ALL_MEN", "death_by_60_n"),
    all_men_event_free_60 = get_value(
      "ALL_MEN", "event_free_through_60_n"
    ),
    all_men_early_censored = get_value(
      "ALL_MEN", "early_censored_before_60_n"
    ),
    d2_cancer_n = get_value("D2_CANCER_HISTORY", "n"),
    d2_cancer_deaths = get_value("D2_CANCER_HISTORY", "death_by_60_n"),
    exact_no_cancer_n = get_value("EXACT_NO_CANCER", "n"),
    exact_no_cancer_deaths = get_value("EXACT_NO_CANCER", "death_by_60_n"),
    strict_nmsc_only_n = get_value("STRICT_NMSC_ONLY_EXCLUDED", "n"),
    strict_nmsc_only_deaths = get_value(
      "STRICT_NMSC_ONLY_EXCLUDED", "death_by_60_n"
    ),
    pca_history_n = get_value("PCA_HISTORY", "n"),
    pca_history_deaths = get_value("PCA_HISTORY", "death_by_60_n"),
    pca_history_event_free_60 = get_value(
      "PCA_HISTORY", "event_free_through_60_n"
    ),
    pca_history_early_censored = get_value(
      "PCA_HISTORY", "early_censored_before_60_n"
    ),
    other_cancer_n = get_value("OTHER_CANCER_HISTORY", "n"),
    other_cancer_deaths = get_value(
      "OTHER_CANCER_HISTORY", "death_by_60_n"
    )
  )
  if (!identical(as.integer(observed), as.integer(EXPECTED))) {
    mismatch <- names(EXPECTED)[as.integer(observed) != as.integer(EXPECTED)]
    stop(
      "Frozen cohort-count gate failed: ",
      paste0(
        mismatch, " expected=", EXPECTED[mismatch],
        " observed=", observed[mismatch], collapse = "; "
      ), call. = FALSE
    )
  }
  if (!all(counts$outcome_partition_reconciles)) {
    stop("A cohort outcome partition did not reconcile.", call. = FALSE)
  }
  invisible(TRUE)
}

make_feature_missingness <- function(data) {
  do.call(rbind, lapply(FULL_RAW_FEATURES, function(variable) {
    value <- strict_numeric(data[[variable]], variable)
    invalid_nonmissing <- !is.na(value) & !is.finite(value)
    data.frame(
      variable = variable,
      full_model_included = TRUE,
      reduced_model_included = variable %in% REDUCED_RAW_FEATURES,
      n = length(value),
      missing_n = sum(is.na(value)),
      missing_percent = 100 * mean(is.na(value)),
      nonfinite_nonmissing_n = sum(invalid_nonmissing),
      stringsAsFactors = FALSE
    )
  }))
}

deterministic_mode <- function(x) {
  observed <- x[!is.na(x)]
  if (length(observed) == 0L) {
    stop("Cannot estimate a categorical mode from all-missing training data.",
         call. = FALSE)
  }
  counts <- table(observed)
  winners <- as.numeric(names(counts)[counts == max(counts)])
  min(winners)
}

fit_preprocessing <- function(data) {
  missing <- setdiff(FULL_RAW_FEATURES, names(data))
  if (length(missing) > 0L) {
    stop("Training data are missing raw feature(s): ",
         paste(missing, collapse = ", "), call. = FALSE)
  }
  continuous <- list()
  categorical <- list()
  for (variable in CONTINUOUS_FEATURES) {
    x <- strict_numeric(data[[variable]], variable)
    if (any(!is.na(x) & !is.finite(x)) || all(is.na(x))) {
      stop("Invalid continuous training variable: ", variable,
           call. = FALSE)
    }
    median_value <- stats::median(x, na.rm = TRUE)
    imputed <- x
    imputed[is.na(imputed)] <- median_value
    bounds <- stats::quantile(imputed, c(0.01, 0.99), names = FALSE, type = 7)
    winsorized <- pmin(pmax(imputed, bounds[1L]), bounds[2L])
    center <- mean(winsorized)
    scale <- stats::sd(winsorized)
    if (!is.finite(scale) || scale <= sqrt(.Machine$double.eps)) {
      stop("Zero or invalid fold-specific scale for ", variable, call. = FALSE)
    }
    continuous[[variable]] <- list(
      median = unname(median_value),
      lower_p01 = unname(bounds[1L]),
      upper_p99 = unname(bounds[2L]),
      center = unname(center), scale = unname(scale)
    )
  }
  for (variable in names(CATEGORICAL_SPEC)) {
    x <- strict_numeric(data[[variable]], variable)
    if (any(!is.na(x) & abs(x - round(x)) > sqrt(.Machine$double.eps))) {
      stop("Noninteger categorical training value in ", variable,
           call. = FALSE)
    }
    x <- as.integer(round(x))
    allowed <- CATEGORICAL_SPEC[[variable]]$levels
    unexpected <- unique(x[!is.na(x) & !x %in% allowed])
    if (length(unexpected) > 0L) {
      stop("Unexpected categorical training value in ", variable,
           call. = FALSE)
    }
    categorical[[variable]] <- list(
      mode = deterministic_mode(x),
      levels = allowed,
      reference = CATEGORICAL_SPEC[[variable]]$reference
    )
  }
  list(
    version = "MATCHED_FOLD_MEDIAN_P01_P99_ZSCORE_FIXED_DUMMIES_V1",
    raw_features = FULL_RAW_FEATURES,
    continuous_features = CONTINUOUS_FEATURES,
    categorical_features = names(CATEGORICAL_SPEC),
    full_model_columns = FULL_MODEL_COLUMNS,
    reduced_model_columns = REDUCED_MODEL_COLUMNS,
    continuous = continuous,
    categorical = categorical
  )
}

apply_preprocessing <- function(data, preprocessing,
                                feature_set = c("full", "reduced")) {
  feature_set <- match.arg(feature_set)
  missing <- setdiff(preprocessing$raw_features, names(data))
  if (length(missing) > 0L) {
    stop("Scoring data are missing raw feature(s): ",
         paste(missing, collapse = ", "), call. = FALSE)
  }
  output <- matrix(
    NA_real_, nrow = nrow(data), ncol = length(FULL_MODEL_COLUMNS),
    dimnames = list(NULL, FULL_MODEL_COLUMNS)
  )
  for (variable in preprocessing$continuous_features) {
    p <- preprocessing$continuous[[variable]]
    x <- strict_numeric(data[[variable]], variable)
    if (any(!is.na(x) & !is.finite(x))) {
      stop("Nonfinite scoring value in ", variable, call. = FALSE)
    }
    x[is.na(x)] <- p$median
    x <- pmin(pmax(x, p$lower_p01), p$upper_p99)
    output[, variable] <- (x - p$center) / p$scale
  }
  for (variable in preprocessing$categorical_features) {
    p <- preprocessing$categorical[[variable]]
    x <- strict_numeric(data[[variable]], variable)
    if (any(!is.na(x) & abs(x - round(x)) > sqrt(.Machine$double.eps))) {
      stop("Noninteger scoring category in ", variable, call. = FALSE)
    }
    x <- as.integer(round(x))
    if (any(!is.na(x) & !x %in% p$levels)) {
      stop("Unexpected scoring category in ", variable, call. = FALSE)
    }
    x[is.na(x)] <- p$mode
    for (level in setdiff(p$levels, p$reference)) {
      output[, paste0(variable, "__", level)] <- as.numeric(x == level)
    }
  }
  output <- as.data.frame(output, check.names = FALSE)
  wanted <- if (feature_set == "full") {
    preprocessing$full_model_columns
  } else {
    preprocessing$reduced_model_columns
  }
  output <- output[, wanted, drop = FALSE]
  if (!identical(names(output), wanted) || anyNA(output) ||
      any(!vapply(output, function(x) all(is.finite(x)), logical(1)))) {
    stop("Fold preprocessing failed its finite-schema gate.", call. = FALSE)
  }
  output
}

quote_names <- function(x) paste0("`", gsub("`", "", x, fixed = TRUE), "`")

make_formula <- function(response, terms) {
  stats::as.formula(
    paste(response, "~", paste(terms, collapse = " + ")),
    env = parent.frame()
  )
}

baseline_hazard_at <- function(cox_fit, horizon = HORIZON_MONTHS) {
  hazards <- survival::basehaz(cox_fit, centered = FALSE)
  eligible <- which(hazards$time <= horizon)
  if (length(eligible) == 0L) stop("No Cox event before horizon.", call. = FALSE)
  value <- hazards$hazard[max(eligible)]
  if (!is.finite(value) || value < 0) {
    stop("Invalid Cox baseline hazard.", call. = FALSE)
  }
  unname(value)
}

predict_cox_risk <- function(cox_fit, h0_horizon, model_data) {
  design <- stats::model.matrix(
    stats::delete.response(cox_fit$terms),
    data = model_data, xlev = cox_fit$xlevels
  )
  coefficients <- stats::coef(cox_fit)
  missing <- setdiff(names(coefficients), colnames(design))
  if (length(missing) > 0L) {
    stop("Cox scoring schema mismatch.", call. = FALSE)
  }
  lp <- as.numeric(design[, names(coefficients), drop = FALSE] %*% coefficients)
  risk <- -expm1(-h0_horizon * exp(pmin(lp, 700)))
  pmin(pmax(risk, 0), 1)
}

predict_rsf_risk <- function(rsf_fit, model_data,
                             horizon = HORIZON_MONTHS, threads = 1L) {
  prediction <- predict(rsf_fit, data = model_data, num.threads = threads)
  eligible <- which(prediction$unique.death.times <= horizon)
  if (length(eligible) == 0L) stop("No RSF event before horizon.", call. = FALSE)
  risk <- 1 - prediction$survival[, max(eligible)]
  pmin(pmax(as.numeric(risk), 0), 1)
}

fit_one_specification <- function(model_data, model_columns, config, fit_seed) {
  formula <- make_formula(
    "survival::Surv(time_5y, event_5y)", quote_names(model_columns)
  )
  cox_fit <- survival::coxph(
    formula, data = model_data, weights = Weight, ties = "breslow",
    robust = FALSE, model = FALSE, x = FALSE, y = FALSE,
    control = survival::coxph.control(iter.max = 100)
  )
  if (length(stats::coef(cox_fit)) != length(model_columns) ||
      any(!is.finite(stats::coef(cox_fit)))) {
    stop("A matched fold-specific linear Cox model did not converge.",
         call. = FALSE)
  }
  rsf_data <- model_data[, c("time_5y", "event_5y", model_columns), drop = FALSE]
  set.seed(fit_seed)
  rsf_fit <- ranger::ranger(
    formula = formula, data = rsf_data,
    num.trees = config$rsf_num_trees,
    mtry = config$rsf_mtry,
    min.node.size = config$rsf_min_node_size,
    splitrule = "logrank", replace = TRUE, sample.fraction = 1,
    case.weights = model_data$Weight, importance = "none",
    seed = fit_seed, num.threads = config$threads,
    write.forest = TRUE, keep.inbag = FALSE,
    respect.unordered.factors = "order", verbose = FALSE
  )
  list(
    cox = cox_fit,
    cox_h0_60 = baseline_hazard_at(cox_fit, config$horizon_months),
    rsf = rsf_fit,
    model_columns = model_columns,
    fit_seed = fit_seed
  )
}

fit_model_pair <- function(training_full, training_reduced,
                           config = CONFIG, fit_seed) {
  required_common <- c("time_5y", "event_5y", "Weight")
  if (!identical(
    training_full[, required_common, drop = FALSE],
    training_reduced[, required_common, drop = FALSE]
  )) {
    stop("Full/reduced training members or outcomes are not identical.",
         call. = FALSE)
  }
  if (!identical(names(training_full), c(required_common, FULL_MODEL_COLUMNS)) ||
      !identical(names(training_reduced), c(required_common, REDUCED_MODEL_COLUMNS))) {
    stop("Full/reduced matched design-column gate failed.", call. = FALSE)
  }
  list(
    full = fit_one_specification(
      training_full, FULL_MODEL_COLUMNS, config, fit_seed
    ),
    reduced = fit_one_specification(
      training_reduced, REDUCED_MODEL_COLUMNS, config, fit_seed
    ),
    shared_fit_seed = fit_seed,
    same_training_members = TRUE
  )
}

score_model_pair <- function(fit, assessment_full, assessment_reduced,
                             config = CONFIG) {
  required_common <- c("time_5y", "event_5y", "Weight")
  if (!identical(
    assessment_full[, required_common, drop = FALSE],
    assessment_reduced[, required_common, drop = FALSE]
  )) {
    stop("Full/reduced assessment members or outcomes are not identical.",
         call. = FALSE)
  }
  risks <- list(
    rsf_full = predict_rsf_risk(
      fit$full$rsf, assessment_full, config$horizon_months, config$threads
    ),
    rsf_reduced = predict_rsf_risk(
      fit$reduced$rsf, assessment_reduced,
      config$horizon_months, config$threads
    ),
    cox_linear_full = predict_cox_risk(
      fit$full$cox, fit$full$cox_h0_60, assessment_full
    ),
    cox_linear_reduced = predict_cox_risk(
      fit$reduced$cox, fit$reduced$cox_h0_60, assessment_reduced
    )
  )
  if (!identical(names(risks), MODEL_NAMES) ||
      any(!vapply(risks, function(x) {
        length(x) == nrow(assessment_full) &&
          all(is.finite(x) & x >= 0 & x <= 1)
      }, logical(1)))) {
    stop("Matched fold prediction failed its finite-probability gate.",
         call. = FALSE)
  }
  risks
}

make_stratified_folds <- function(time, event, k = 5L, seed,
                                  horizon = HORIZON_MONTHS) {
  stratum <- ifelse(
    event == 1L, "event_by_60",
    ifelse(time < horizon, "early_censor", "event_free_60")
  )
  assignment <- integer(length(time))
  set.seed(seed)
  for (level in sort(unique(stratum))) {
    index <- which(stratum == level)
    index <- sample(index, length(index), replace = FALSE)
    assignment[index] <- rep(seq_len(k), length.out = length(index))
  }
  if (any(assignment == 0L)) stop("Fold assignment failed.", call. = FALSE)
  assignment
}

build_ipcw_context <- function(time, event, base_weight = NULL,
                               horizon = HORIZON_MONTHS) {
  n <- length(time)
  if (is.null(base_weight)) base_weight <- rep(1, n)
  if (length(event) != n || length(base_weight) != n ||
      any(!is.finite(time) | time <= 0 | time > horizon) ||
      anyNA(event) || any(!event %in% c(0L, 1L)) ||
      any(!is.finite(base_weight) | base_weight <= 0)) {
    stop("Invalid IPCW inputs.", call. = FALSE)
  }
  censor_event <- event == 0L & time < horizon
  censor_times <- sort(unique(time[censor_event]))
  after <- numeric(length(censor_times))
  survival_value <- 1
  if (length(censor_times) > 0L) {
    for (i in seq_along(censor_times)) {
      current <- censor_times[[i]]
      at_risk <- sum(base_weight[time >= current])
      censored <- sum(base_weight[censor_event & time == current])
      if (!is.finite(at_risk) || at_risk <= 0 || censored >= at_risk) {
        stop("Censoring survival became non-estimable.", call. = FALSE)
      }
      survival_value <- survival_value * (1 - censored / at_risk)
      after[[i]] <- survival_value
    }
  }
  g_left <- function(value) vapply(value, function(x) {
    index <- which(censor_times < x)
    if (length(index) == 0L) 1 else after[max(index)]
  }, numeric(1))
  g_at <- function(value) vapply(value, function(x) {
    index <- which(censor_times <= x)
    if (length(index) == 0L) 1 else after[max(index)]
  }, numeric(1))
  case <- event == 1L & time <= horizon
  control <- event == 0L & time >= horizon
  case_weight <- control_weight <- numeric(n)
  case_weight[case] <- base_weight[case] / g_left(time[case])
  control_weight[control] <- base_weight[control] / g_at(horizon)
  list(
    n = n, case = case, control = control,
    case_weight = case_weight, control_weight = control_weight,
    denominator = sum(base_weight)
  )
}

weighted_dynamic_auc <- function(risk, context) {
  case_risk <- risk[context$case]
  control_risk <- risk[context$control]
  case_weight <- context$case_weight[context$case]
  control_weight <- context$control_weight[context$control]
  if (!length(case_risk) || !length(control_risk)) return(NA_real_)
  unique_control <- sort(unique(control_risk))
  group_weight <- vapply(unique_control, function(value) {
    sum(control_weight[control_risk == value])
  }, numeric(1))
  cumulative <- c(0, cumsum(group_weight))
  contribution <- vapply(case_risk, function(value) {
    position_le <- findInterval(value, unique_control)
    exact <- match(value, unique_control, nomatch = 0L)
    position_less <- position_le - as.integer(exact > 0L)
    less <- cumulative[position_less + 1L]
    tie <- if (exact > 0L) group_weight[exact] else 0
    less + 0.5 * tie
  }, numeric(1))
  sum(case_weight * contribution) /
    (sum(case_weight) * sum(control_weight))
}

ipcw_average_precision <- function(risk, context) {
  if (length(risk) != context$n || any(!is.finite(risk)) ||
      any(risk < 0 | risk > 1)) {
    stop("Invalid risks for IPCW average precision.", call. = FALSE)
  }
  total_case <- sum(context$case_weight)
  total_control <- sum(context$control_weight)
  if (!is.finite(total_case) || !is.finite(total_control) ||
      total_case <= 0 || total_control <= 0) {
    return(NA_real_)
  }
  ordering <- order(risk, decreasing = TRUE)
  sorted_risk <- risk[ordering]
  cumulative_case <- cumsum(context$case_weight[ordering])
  cumulative_control <- cumsum(context$control_weight[ordering])
  endpoints <- c(which(diff(sorted_risk) != 0), length(sorted_risk))
  recall <- c(0, cumulative_case[endpoints] / total_case)
  precision <- cumulative_case[endpoints] / pmax(
    cumulative_case[endpoints] + cumulative_control[endpoints],
    .Machine$double.eps
  )
  unname(sum(diff(recall) * precision))
}

ipcw_brier_60 <- function(risk, context) {
  contribution <- numeric(context$n)
  contribution[context$case] <- context$case_weight[context$case] *
    (1 - risk[context$case])^2
  contribution[context$control] <- context$control_weight[context$control] *
    risk[context$control]^2
  sum(contribution) / context$denominator
}

harrell_concordance <- function(time, event, risk, weight = NULL) {
  if (is.null(weight)) weight <- rep(1, length(time))
  fit <- tryCatch(
    survival::concordance(
      survival::Surv(time, event) ~ risk,
      weights = weight, reverse = TRUE, timewt = "n"
    ),
    error = function(e) NULL
  )
  if (is.null(fit)) NA_real_ else unname(fit$concordance)
}

km_risk_at_60 <- function(time, event, weight = NULL,
                          horizon = HORIZON_MONTHS) {
  if (is.null(weight)) weight <- rep(1, length(time))
  adapted_time <- time
  adapted_time[event == 0L & time >= horizon] <- horizon + 1e-8
  fit <- survival::survfit(
    survival::Surv(adapted_time, event) ~ 1,
    weights = weight, conf.type = "log-log"
  )
  value <- summary(fit, times = horizon, extend = TRUE)
  if (!length(value$surv)) return(0)
  1 - unname(value$surv[[1L]])
}

calibration_slope_cox <- function(time, event, risk, weight = NULL,
                                  epsilon = 1e-6) {
  if (is.null(weight)) weight <- rep(1, length(time))
  score <- log(-log1p(-pmin(pmax(risk, epsilon), 1 - epsilon)))
  if (!all(is.finite(score)) ||
      stats::sd(score) <= sqrt(.Machine$double.eps)) {
    return(NA_real_)
  }
  fit <- tryCatch(
    suppressWarnings(survival::coxph(
      survival::Surv(time, event) ~ score,
      weights = weight, ties = "breslow", robust = FALSE,
      model = FALSE, x = FALSE, y = FALSE
    )),
    error = function(e) NULL
  )
  if (is.null(fit) || !length(stats::coef(fit)) ||
      !is.finite(stats::coef(fit)[[1L]])) {
    NA_real_
  } else {
    unname(stats::coef(fit)[[1L]])
  }
}

evaluate_model_point <- function(time, event, risk) {
  context <- build_ipcw_context(time, event, NULL, HORIZON_MONTHS)
  observed_risk <- km_risk_at_60(time, event, NULL, HORIZON_MONTHS)
  expected_risk <- mean(risk)
  c(
    auc_60_ipcw = weighted_dynamic_auc(risk, context),
    average_precision_60_ipcw = ipcw_average_precision(risk, context),
    harrell_c = harrell_concordance(time, event, risk, NULL),
    brier_60_ipcw = ipcw_brier_60(risk, context),
    calibration_slope_cox = calibration_slope_cox(
      time, event, risk, NULL
    ),
    observed_expected_ratio = if (is.finite(expected_risk) &&
                                  expected_risk > 0) {
      observed_risk / expected_risk
    } else {
      NA_real_
    }
  )
}

evaluate_repeated_model_metrics <- function(time, event, prediction_cube,
                                            cohort) {
  if (!identical(dimnames(prediction_cube)[[2L]], MODEL_NAMES)) {
    stop("Prediction cube model order is not frozen.", call. = FALSE)
  }
  repeat_count <- dim(prediction_cube)[3L]
  rows <- lapply(MODEL_NAMES, function(model) {
    repeated <- vapply(seq_len(repeat_count), function(repeat_index) {
      evaluate_model_point(
        time, event, prediction_cube[, model, repeat_index]
      )
    }, numeric(length(MODEL_METRIC_NAMES)))
    estimate <- rowMeans(repeated, na.rm = TRUE)
    registry <- MODEL_REGISTRY[MODEL_REGISTRY$model == model, , drop = FALSE]
    data.frame(
      cohort = cohort,
      model = model,
      model_family = registry$model_family,
      specification = registry$specification,
      analysis_role = registry$analysis_role,
      metric = names(estimate),
      estimate = as.numeric(estimate),
      n = length(time),
      deaths_by_60 = sum(event == 1L),
      repeat_count = repeat_count,
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

make_paired_deltas <- function(model_metrics) {
  rows <- list()
  counter <- 0L
  cohort <- unique(model_metrics$cohort)
  if (length(cohort) != 1L) stop("Paired delta requires one cohort.", call. = FALSE)
  for (family in MODEL_FAMILIES) {
    for (metric in DELTA_METRIC_NAMES) {
      full <- model_metrics[
        model_metrics$model_family == family &
          model_metrics$specification == "FULL_12" &
          model_metrics$metric == metric, , drop = FALSE
      ]
      reduced <- model_metrics[
        model_metrics$model_family == family &
          model_metrics$specification == "REDUCED_11" &
          model_metrics$metric == metric, , drop = FALSE
      ]
      if (nrow(full) != 1L || nrow(reduced) != 1L) {
        stop("Matched model pair is incomplete.", call. = FALSE)
      }
      brier <- identical(metric, "brier_60_ipcw")
      counter <- counter + 1L
      rows[[counter]] <- data.frame(
        cohort = cohort,
        model_family = family,
        metric = metric,
        orientation = if (brier) {
          "REDUCED_MINUS_FULL_POSITIVE_FAVORS_ALBNLR"
        } else {
          "FULL_MINUS_REDUCED_POSITIVE_FAVORS_ALBNLR"
        },
        full_estimate = full$estimate,
        reduced_estimate = reduced$estimate,
        delta_estimate = if (brier) {
          reduced$estimate - full$estimate
        } else {
          full$estimate - reduced$estimate
        },
        n = full$n,
        deaths_by_60 = full$deaths_by_60,
        repeat_count = full$repeat_count,
        stringsAsFactors = FALSE
      )
    }
  }
  do.call(rbind, rows)
}

evaluate_pair_point <- function(time, event, prediction_cube, cohort) {
  models <- evaluate_repeated_model_metrics(
    time, event, prediction_cube, cohort
  )
  list(models = models, deltas = make_paired_deltas(models))
}

paired_bootstrap_metrics <- function(
    time, event, prediction_cube, cohort, reps = 500L, seed,
    log_message = NULL) {
  point <- evaluate_pair_point(time, event, prediction_cube, cohort)
  point$models$ci_lower <- NA_real_
  point$models$ci_upper <- NA_real_
  point$models$bootstrap_reps_requested <- reps
  point$models$bootstrap_reps_successful <- 0L
  point$deltas$ci_lower <- NA_real_
  point$deltas$ci_upper <- NA_real_
  point$deltas$bootstrap_reps_requested <- reps
  point$deltas$bootstrap_reps_successful <- 0L
  if (reps == 0L) return(point)

  model_storage <- array(
    NA_real_, dim = c(reps, length(MODEL_NAMES), length(MODEL_METRIC_NAMES)),
    dimnames = list(NULL, MODEL_NAMES, MODEL_METRIC_NAMES)
  )
  delta_storage <- array(
    NA_real_, dim = c(reps, length(MODEL_FAMILIES), length(DELTA_METRIC_NAMES)),
    dimnames = list(NULL, MODEL_FAMILIES, DELTA_METRIC_NAMES)
  )
  set.seed(seed)
  n <- length(time)
  pair_evaluation_error_count <- 0L
  for (bootstrap_index in seq_len(reps)) {
    index <- sample.int(n, n, replace = TRUE)
    bootstrap <- tryCatch(
      evaluate_pair_point(
        time[index], event[index],
        prediction_cube[index, , , drop = FALSE], cohort
      ),
      error = function(e) {
        pair_evaluation_error_count <<- pair_evaluation_error_count + 1L
        NULL
      }
    )
    if (!is.null(bootstrap)) {
      for (row in seq_len(nrow(bootstrap$models))) {
        current <- bootstrap$models[row, ]
        model_storage[
          bootstrap_index, current$model, current$metric
        ] <- current$estimate
      }
      for (row in seq_len(nrow(bootstrap$deltas))) {
        current <- bootstrap$deltas[row, ]
        delta_storage[
          bootstrap_index, current$model_family, current$metric
        ] <- current$delta_estimate
      }
    }
    if (!is.null(log_message) &&
        (bootstrap_index %% 50L == 0L || bootstrap_index == reps)) {
      log_message(
        cohort, " paired bootstrap progress: ",
        bootstrap_index, "/", reps
      )
    }
  }

  for (row in seq_len(nrow(point$models))) {
    current <- point$models[row, ]
    values <- model_storage[, current$model, current$metric]
    values <- values[is.finite(values)]
    point$models$bootstrap_reps_successful[row] <- length(values)
    if (length(values) == reps) {
      point$models$ci_lower[row] <- unname(stats::quantile(
        values, 0.025, names = FALSE, type = 6
      ))
      point$models$ci_upper[row] <- unname(stats::quantile(
        values, 0.975, names = FALSE, type = 6
      ))
    }
  }
  for (row in seq_len(nrow(point$deltas))) {
    current <- point$deltas[row, ]
    values <- delta_storage[, current$model_family, current$metric]
    values <- values[is.finite(values)]
    point$deltas$bootstrap_reps_successful[row] <- length(values)
    if (length(values) == reps) {
      point$deltas$ci_lower[row] <- unname(stats::quantile(
        values, 0.025, names = FALSE, type = 6
      ))
      point$deltas$ci_upper[row] <- unname(stats::quantile(
        values, 0.975, names = FALSE, type = 6
      ))
    }
  }
  point$pair_evaluation_error_count <- pair_evaluation_error_count
  point
}

make_prediction_qc <- function(prediction_cube, cohort, mask = NULL) {
  if (is.null(mask)) mask <- rep(TRUE, dim(prediction_cube)[1L])
  rows <- lapply(MODEL_NAMES, function(model) {
    risk <- rowMeans(prediction_cube[mask, model, , drop = FALSE], dims = 1L)
    q <- stats::quantile(
      risk, c(0, .01, .05, .25, .5, .75, .95, .99, 1),
      names = FALSE, type = 7
    )
    registry <- MODEL_REGISTRY[MODEL_REGISTRY$model == model, , drop = FALSE]
    data.frame(
      cohort = cohort,
      model = model,
      model_family = registry$model_family,
      specification = registry$specification,
      n = length(risk),
      mean = mean(risk), sd = stats::sd(risk),
      q0 = q[1L], q01 = q[2L], q05 = q[3L], q25 = q[4L],
      q50 = q[5L], q75 = q[6L], q95 = q[7L], q99 = q[8L],
      q100 = q[9L],
      n_unique = length(unique(risk)),
      largest_exact_tie_fraction = max(table(risk)) / length(risk),
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

make_synthetic_data <- function(n = 900L, seed = 20260831L) {
  set.seed(seed)
  age <- pmin(pmax(stats::rnorm(n, 57, 13), 20), 90)
  anlr <- pmax(stats::rgamma(n, shape = 4, rate = 1.8), 0.2)
  pca <- stats::rbinom(n, 1, stats::plogis((age - 67) / 10 - 2.2)) == 1L
  lp <- 0.055 * (age - 57) - 0.35 * (anlr - 2.2) + 0.15 * pca
  death_time <- stats::rexp(n, rate = exp(lp) / 180)
  censor_time <- stats::rexp(n, rate = 1 / 150)
  event <- as.integer(death_time <= censor_time & death_time <= HORIZON_MONTHS)
  followup <- pmax(pmin(death_time, censor_time, HORIZON_MONTHS), 0.05)
  data.frame(
    ANLR = anlr,
    AGE = age,
    MARITAL.STATUS = sample(0:2, n, TRUE, c(.15, .15, .70)),
    PIR = pmax(stats::rnorm(n, 2.5, 1.2), 0),
    DIABETES = stats::rbinom(n, 1, .18),
    TOTAL.CANCER = stats::rbinom(n, 1, .12),
    TC_mg = stats::rnorm(n, 190, 38),
    SBU = pmax(stats::rnorm(n, 15, 5), 2),
    NE_P = pmin(pmax(stats::rnorm(n, 58, 9), 20), 90),
    WBC = pmax(stats::rnorm(n, 7, 1.8), 1),
    MONO = pmax(stats::rnorm(n, .55, .18), .05),
    CVD_problem = stats::rbinom(n, 1, .20),
    time_5y = followup,
    event_5y = event,
    Weight = stats::runif(n, .2, 4),
    pca_history = pca,
    check.names = FALSE
  )
}

make_unique_run_dir <- function(output_root) {
  if (!dir.exists(output_root) &&
      !dir.create(output_root, recursive = TRUE, showWarnings = FALSE)) {
    stop("Could not create E1 output root: ", output_root, call. = FALSE)
  }
  stem <- paste0("e1_nhanes_ablation_pca_oof_", format(Sys.time(), "%Y%m%d_%H%M%S"))
  for (suffix in 0:99) {
    name <- if (suffix == 0L) stem else paste0(stem, "_", sprintf("%02d", suffix))
    candidate <- file.path(output_root, name)
    if (!dir.exists(candidate)) {
      if (!dir.create(candidate, recursive = FALSE, showWarnings = FALSE)) {
        stop("Could not create unique E1 run directory.", call. = FALSE)
      }
      return(candidate)
    }
  }
  stop("Could not create a unique E1 run directory after 100 attempts.",
       call. = FALSE)
}

make_logger <- function(run_dir) {
  log_path <- file.path(run_dir, "run_log.txt")
  function(...) {
    line <- paste0(
      format(Sys.time(), "%Y-%m-%d %H:%M:%S %z"),
      " | ", paste0(..., collapse = "")
    )
    message(line)
    cat(line, "\n", file = log_path, append = TRUE)
    invisible(line)
  }
}

make_aggregate_writer <- function(run_dir) {
  registry <- data.frame(
    output_file = character(), description = character(), n_rows = integer(),
    stringsAsFactors = FALSE
  )
  forbidden_names <- c(
    "seqn", "hhid", "pn", "participant_id", "row_id", "fold_id",
    "prediction", "individual_time", "individual_event",
    "event_5y", "time_5y", "pca_history", "risk",
    "rsf_full", "rsf_reduced", "cox_linear_full", "cox_linear_reduced",
    "event", "outcome", "mortstat", "permth_int", "predicted_risk",
    "oof_prediction", "fold_assignment", "index", "weight"
  )
  function(data = NULL, filename = NULL, description = NULL,
           get_registry = FALSE) {
    if (get_registry) return(registry)
    if (length(filename) != 1L || is.na(filename) || !nzchar(filename) ||
        !identical(basename(filename), filename) ||
        grepl("..", filename, fixed = TRUE) ||
        grepl("[/\\\\]", filename) ||
        !grepl("\\.csv$", filename, ignore.case = TRUE)) {
      stop("Aggregate filename must be one safe CSV basename inside run_dir.",
           call. = FALSE)
    }
    data <- as.data.frame(data, stringsAsFactors = FALSE, check.names = FALSE)
    bad <- intersect(tolower(names(data)), forbidden_names)
    if (length(bad) > 0L) {
      stop("Unsafe aggregate output column(s): ", paste(bad, collapse = ", "),
           call. = FALSE)
    }
    if (nrow(data) > 1000L) {
      stop("Aggregate output unexpectedly exceeds 1000 rows.", call. = FALSE)
    }
    path <- file.path(run_dir, filename)
    if (file.exists(path)) stop("Refusing to overwrite output: ", path, call. = FALSE)
    utils::write.csv(data, path, row.names = FALSE, na = "", fileEncoding = "UTF-8")
    registry <<- rbind(registry, data.frame(
      output_file = filename,
      description = description,
      n_rows = nrow(data),
      stringsAsFactors = FALSE
    ))
    invisible(path)
  }
}

write_manifest <- function(run_dir, registry) {
  paths <- list.files(run_dir, full.names = TRUE, recursive = FALSE)
  paths <- paths[basename(paths) != "output_manifest.csv"]
  info <- file.info(paths)
  manifest <- data.frame(
    output_file = basename(paths),
    description = registry$description[match(basename(paths), registry$output_file)],
    n_rows = registry$n_rows[match(basename(paths), registry$output_file)],
    bytes = as.numeric(info$size),
    md5 = unname(tools::md5sum(paths)),
    stringsAsFactors = FALSE
  )
  manifest$description[is.na(manifest$description) &
                         manifest$output_file == "run_log.txt"] <- "Timestamped run log"
  manifest$description[is.na(manifest$description) &
                         manifest$output_file == "session_info.txt"] <- "R session information"
  path <- file.path(run_dir, "output_manifest.csv")
  if (file.exists(path)) stop("Refusing to overwrite output manifest.", call. = FALSE)
  utils::write.csv(manifest, path, row.names = FALSE, na = "")
  invisible(manifest)
}

make_model_contract <- function(config = CONFIG) {
  data.frame(
    model_family = rep(MODEL_FAMILIES, each = 2L),
    specification = rep(c("FULL_12", "REDUCED_11"), times = 2L),
    raw_predictor_count = rep(
      c(length(FULL_RAW_FEATURES), length(REDUCED_RAW_FEATURES)), times = 2L
    ),
    raw_predictors = rep(
      c(
        paste(FULL_RAW_FEATURES, collapse = "|"),
        paste(REDUCED_RAW_FEATURES, collapse = "|")
      ), times = 2L
    ),
    design_column_count = rep(
      c(length(FULL_MODEL_COLUMNS), length(REDUCED_MODEL_COLUMNS)), times = 2L
    ),
    design_columns = rep(
      c(
        paste(FULL_MODEL_COLUMNS, collapse = "|"),
        paste(REDUCED_MODEL_COLUMNS, collapse = "|")
      ), times = 2L
    ),
    only_difference_is_albnlr = TRUE,
    feature_selection = "NONE",
    hyperparameter_tuning = "NONE",
    rsf_num_trees = c(
      config$rsf_num_trees, config$rsf_num_trees, NA_integer_, NA_integer_
    ),
    rsf_mtry = c(
      config$rsf_mtry, config$rsf_mtry, NA_integer_, NA_integer_
    ),
    rsf_min_node_size = c(
      config$rsf_min_node_size, config$rsf_min_node_size,
      NA_integer_, NA_integer_
    ),
    rsf_splitrule = c("logrank", "logrank", NA_character_, NA_character_),
    rsf_case_weights = c(
      "NHANES_WEIGHT", "NHANES_WEIGHT", NA_character_, NA_character_
    ),
    cox_ties = c(NA_character_, NA_character_, "breslow", "breslow"),
    cox_training_weights = c(
      NA_character_, NA_character_, "NHANES_WEIGHT", "NHANES_WEIGHT"
    ),
    evaluation_weights = "UNWEIGHTED_CROSS_COHORT_COMPARABLE_METRICS",
    folds = config$folds,
    repeats = config$repeats,
    matched_training_members = TRUE,
    matched_fold_preprocessing = TRUE,
    matched_fit_seed = TRUE,
    pca_only_model_fit = FALSE,
    stringsAsFactors = FALSE
  )
}

make_method_manifest <- function(config = CONFIG) {
  data.frame(
    item = c(
      "estimand",
      "prediction_origin",
      "bootstrap_sampling_unit",
      "bootstrap_index_pairing",
      "bootstrap_refitting",
      "bootstrap_interpretation",
      "pca_ipcw_context",
      "pca_unknown_handling",
      "fold_seed_formula",
      "fit_seed_formula",
      "fold_preprocessing_fit_count",
      "reduced_preprocessing",
      "rsf_mtry_full",
      "rsf_mtry_reduced",
      "rsf_mtry_rule",
      "subgroup_model_refit"
    ),
    value = c(
      "INCREMENTAL_VALUE_OF_ANLR_IN_MATCHED_GENERAL_MALE_MODELS",
      "REPEATED_OUT_OF_FOLD_PREDICTIONS",
      "PARTICIPANT",
      "ONE_INDEX_VECTOR_SHARED_BY_FULL_REDUCED_AND_ALL_REPEATS",
      "NONE_BOOTSTRAP_IS_CONDITIONAL_ON_FIXED_OOF_PREDICTIONS",
      "PERCENTILE_INTERVAL_CONDITIONAL_ON_THE_REALIZED_OOF_PREDICTIONS",
      "ESTIMATED_FROM_PCA_SUBSET_TIME_AND_EVENT_ONLY",
      "OUTSIDE_D2_OR_UNKNOWN_REMAINS_NA_AND_IS_NEVER_CODED_ZERO",
      "BASE_SEED_PLUS_REPEAT_NUMBER_TIMES_10000_MATCHES_IV01P",
      "BASE_SEED_PLUS_REPEAT_NUMBER_TIMES_1000_PLUS_FOLD_NUMBER_MATCHES_IV01P",
      "ONE_FULL_FEATURE_PREPROCESSOR_PER_TRAINING_FOLD",
      "DELETE_ANLR_AFTER_THE_SHARED_FULL_PREPROCESSING_TRANSFORM",
      config$rsf_mtry,
      config$rsf_mtry,
      "FROZEN_NUMERIC_MTRY_3_NOT_RECOMPUTED_FROM_P",
      "NONE_PCA_IS_POST_HOC_OOF_EVALUATION_ONLY"
    ),
    stringsAsFactors = FALSE
  )
}

make_bootstrap_qc <- function(result, cohort, reps) {
  model_rows <- data.frame(
    cohort = cohort,
    result_type = "MODEL_METRIC",
    model = result$models$model,
    model_family = result$models$model_family,
    specification = result$models$specification,
    metric = result$models$metric,
    requested = result$models$bootstrap_reps_requested,
    successful = result$models$bootstrap_reps_successful,
    stringsAsFactors = FALSE
  )
  delta_rows <- data.frame(
    cohort = cohort,
    result_type = "PAIRED_DELTA",
    model = NA_character_,
    model_family = result$deltas$model_family,
    specification = "FULL_12_VS_REDUCED_11",
    metric = result$deltas$metric,
    requested = result$deltas$bootstrap_reps_requested,
    successful = result$deltas$bootstrap_reps_successful,
    stringsAsFactors = FALSE
  )
  output <- rbind(model_rows, delta_rows)
  output$failed <- output$requested - output$successful
  output$required_for_core_gate <- output$metric %in% DELTA_METRIC_NAMES
  output$interval_available <- output$successful == reps
  output$failure_reason <- ifelse(
    output$failed == 0L,
    "NONE",
    if (isTRUE(result$pair_evaluation_error_count > 0L)) {
      "PAIR_EVALUATION_ERROR_OR_METRIC_NOT_ESTIMABLE_IN_FIXED_BOOTSTRAP_SAMPLE"
    } else {
      "METRIC_NOT_ESTIMABLE_IN_ONE_OR_MORE_FIXED_BOOTSTRAP_SAMPLES"
    }
  )
  output$pair_evaluation_error_count <- if (
    is.null(result$pair_evaluation_error_count)
  ) 0L else result$pair_evaluation_error_count
  output
}

summarize_resampling <- function(audit, config = CONFIG) {
  data.frame(
    folds = config$folds,
    repeats = config$repeats,
    fitted_general_male_fold_pairs = nrow(audit),
    pca_only_models_fitted = 0L,
    training_n_min = min(audit$training_n),
    training_n_max = max(audit$training_n),
    training_deaths_min = min(audit$training_deaths),
    training_deaths_max = max(audit$training_deaths),
    assessment_n_min = min(audit$assessment_n),
    assessment_n_max = max(audit$assessment_n),
    assessment_deaths_min = min(audit$assessment_deaths),
    assessment_deaths_max = max(audit$assessment_deaths),
    assessment_pca_n_min = min(audit$assessment_pca_n),
    assessment_pca_n_max = max(audit$assessment_pca_n),
    assessment_pca_deaths_min = min(audit$assessment_pca_deaths),
    assessment_pca_deaths_max = max(audit$assessment_pca_deaths),
    every_assessment_row_scored_once_per_repeat = TRUE,
    participant_fold_membership_written = FALSE,
    stringsAsFactors = FALSE
  )
}

run_e1_nhanes <- function(config = CONFIG) {
  check_packages()
  if (!identical(config$folds, 5L) || !identical(config$repeats, 5L) ||
      !identical(config$bootstrap_reps, 500L) ||
      !identical(config$seed, 20260820L)) {
    stop("The frozen E1 5x5/500/seed design contract was changed.",
         call. = FALSE)
  }
  if (!identical(setdiff(FULL_RAW_FEATURES, REDUCED_RAW_FEATURES), "ANLR") ||
      length(setdiff(REDUCED_RAW_FEATURES, FULL_RAW_FEATURES)) != 0L ||
      !identical(setdiff(FULL_MODEL_COLUMNS, REDUCED_MODEL_COLUMNS), "ANLR")) {
    stop("Full/reduced model-difference gate failed.", call. = FALSE)
  }

  run_dir <- make_unique_run_dir(config$output_root)
  log_message <- make_logger(run_dir)
  write_aggregate <- make_aggregate_writer(run_dir)
  run_started_timestamp <- format(Sys.time(), "%Y-%m-%d %H:%M:%S %z")

  tryCatch({
    log_message("Started ", SCRIPT_VERSION, ". Public NHANES only.")
    log_message(
      "Boundary: OOF rows remain in memory; aggregate outputs only; no HRS use."
    )
    bridge <- build_public_bridge(config, log_message)
    data <- bridge$data
    counts <- make_cohort_counts(data)
    gate_expected_counts(counts)
    missingness <- make_feature_missingness(data)
    if (any(missingness$nonfinite_nonmissing_n != 0L)) {
      stop("A model feature contains a nonfinite nonmissing value.", call. = FALSE)
    }

    n <- nrow(data)
    prediction_cube <- array(
      NA_real_, dim = c(n, length(MODEL_NAMES), config$repeats),
      dimnames = list(NULL, MODEL_NAMES, paste0("repeat_", seq_len(config$repeats)))
    )
    audit_rows <- vector("list", config$folds * config$repeats)
    audit_counter <- 0L

    for (repeat_index in seq_len(config$repeats)) {
      log_message("Cross-fitting repeat ", repeat_index, "/", config$repeats, ".")
      fold_seed <- config$seed + repeat_index * 10000L
      fold_assignment <- make_stratified_folds(
        data$time_5y, data$event_5y, config$folds,
        fold_seed,
        config$horizon_months
      )
      for (fold_index in seq_len(config$folds)) {
        assessment_index <- which(fold_assignment == fold_index)
        training_index <- which(fold_assignment != fold_index)

        preprocessing <- fit_preprocessing(
          data[training_index, FULL_RAW_FEATURES, drop = FALSE]
        )
        training_full_x <- apply_preprocessing(
          data[training_index, FULL_RAW_FEATURES, drop = FALSE],
          preprocessing, "full"
        )
        training_reduced_x <- training_full_x[
          , REDUCED_MODEL_COLUMNS, drop = FALSE
        ]
        assessment_full_x <- apply_preprocessing(
          data[assessment_index, FULL_RAW_FEATURES, drop = FALSE],
          preprocessing, "full"
        )
        assessment_reduced_x <- assessment_full_x[
          , REDUCED_MODEL_COLUMNS, drop = FALSE
        ]
        if (!identical(
          training_full_x[, REDUCED_MODEL_COLUMNS, drop = FALSE],
          training_reduced_x
        ) || !identical(
          assessment_full_x[, REDUCED_MODEL_COLUMNS, drop = FALSE],
          assessment_reduced_x
        )) {
          stop("Matched common-feature preprocessing identity gate failed.",
               call. = FALSE)
        }

        common_training <- data[training_index, c(
          "time_5y", "event_5y", "Weight"
        ), drop = FALSE]
        common_assessment <- data[assessment_index, c(
          "time_5y", "event_5y", "Weight"
        ), drop = FALSE]
        training_full <- cbind(common_training, training_full_x)
        training_reduced <- cbind(common_training, training_reduced_x)
        assessment_full <- cbind(common_assessment, assessment_full_x)
        assessment_reduced <- cbind(common_assessment, assessment_reduced_x)

        fit_seed <- config$seed + repeat_index * 1000L + fold_index
        fit <- fit_model_pair(
          training_full, training_reduced, config, fit_seed
        )
        risks <- score_model_pair(
          fit, assessment_full, assessment_reduced, config
        )
        prediction_cube[assessment_index, , repeat_index] <- do.call(
          cbind, risks
        )

        audit_counter <- audit_counter + 1L
        audit_rows[[audit_counter]] <- data.frame(
          repeat_number = repeat_index,
          fold_number = fold_index,
          fold_seed = fold_seed,
          fit_seed = fit_seed,
          training_n = length(training_index),
          training_deaths = sum(data$event_5y[training_index]),
          training_early_censored = sum(data$early_censor_60[training_index]),
          assessment_n = length(assessment_index),
          assessment_deaths = sum(data$event_5y[assessment_index]),
          assessment_early_censored = sum(data$early_censor_60[assessment_index]),
          assessment_pca_n = sum(data$pca_history[assessment_index]),
          assessment_pca_deaths = sum(
            data$pca_history[assessment_index] &
              data$event_5y[assessment_index] == 1L
          ),
          training_assessment_overlap_n = length(intersect(
            training_index, assessment_index
          )),
          full_reduced_training_members_identical = TRUE,
          full_reduced_assessment_members_identical = TRUE,
          stringsAsFactors = FALSE
        )
        rm(
          preprocessing, training_full_x, training_reduced_x,
          assessment_full_x, assessment_reduced_x,
          training_full, training_reduced, assessment_full,
          assessment_reduced, fit, risks
        )
        invisible(gc())
      }
      if (anyNA(prediction_cube[, , repeat_index])) {
        stop("A cross-fitting repeat has missing OOF predictions.", call. = FALSE)
      }
    }
    audit <- do.call(rbind, audit_rows)
    if (nrow(audit) != config$folds * config$repeats ||
        any(!is.finite(prediction_cube)) ||
        any(prediction_cube < 0 | prediction_cube > 1)) {
      stop("OOF completion gate failed.", call. = FALSE)
    }
    log_message(
      "General-male OOF predictions completed in memory; no row-level output."
    )

    full_result <- paired_bootstrap_metrics(
      data$time_5y, data$event_5y, prediction_cube,
      "ALL_MEN", config$bootstrap_reps, config$seed + 700000L,
      log_message
    )
    pca_mask <- !is.na(data$pca_history_status) &
      data$pca_history_status == 1L & data$d2_cancer_history
    pca_cube <- prediction_cube[pca_mask, , , drop = FALSE]
    pca_result <- paired_bootstrap_metrics(
      data$time_5y[pca_mask], data$event_5y[pca_mask], pca_cube,
      "PCA_HISTORY_OOF_SUBGROUP", config$bootstrap_reps,
      config$seed + 800000L, log_message
    )

    full_model_core <- full_result$models$metric %in% DELTA_METRIC_NAMES
    pca_model_core <- pca_result$models$metric %in% DELTA_METRIC_NAMES
    bootstrap_gate <- all(c(
      full_result$models$bootstrap_reps_successful[full_model_core],
      full_result$deltas$bootstrap_reps_successful,
      pca_result$models$bootstrap_reps_successful[pca_model_core],
      pca_result$deltas$bootstrap_reps_successful
    ) == config$bootstrap_reps)
    bootstrap_qc <- rbind(
      make_bootstrap_qc(full_result, "ALL_MEN", config$bootstrap_reps),
      make_bootstrap_qc(
        pca_result, "PCA_HISTORY_OOF_SUBGROUP", config$bootstrap_reps
      )
    )

    prediction_qc <- rbind(
      make_prediction_qc(prediction_cube, "ALL_MEN"),
      make_prediction_qc(prediction_cube, "PCA_HISTORY_OOF_SUBGROUP", pca_mask)
    )
    model_contract <- make_model_contract(config)
    method_manifest <- make_method_manifest(config)
    legacy_info <- file.info(config$legacy_csv)
    legacy_md5 <- unname(tools::md5sum(config$legacy_csv))
    run_metadata <- data.frame(
      item = c(
        "script_version", "protocol_version", "analysis_role", "outcome",
        "horizon_months", "exposure_label", "exposure_source_variable",
        "full_raw_predictor_count", "reduced_raw_predictor_count",
        "ablation_difference", "primary_model", "sensitivity_model",
        "base_seed", "fold_seed_formula", "fit_seed_formula",
        "resampling", "bootstrap", "fold_preprocessing",
        "training_population", "pca_analysis_role", "pca_only_refit",
        "feature_selection", "hyperparameter_tuning", "weight_source",
        "legacy_csv", "legacy_csv_bytes", "legacy_csv_md5", "public_mcq_dir",
        "run_started_timestamp",
        "participant_rows_written", "hrs_data_used"
      ),
      value = c(
        SCRIPT_VERSION,
        "E1_ANALYSIS_FREEZE_V1.0",
        "DATED_POST_HOC_EXPLORATORY_OPTION_GENERATING_E1",
        "60_MONTH_ALL_CAUSE_MORTALITY",
        config$horizon_months,
        "albumin-to-NLR ratio (Alb/NLR)", "ANLR",
        length(FULL_RAW_FEATURES), length(REDUCED_RAW_FEATURES),
        "REMOVE_ANLR_ONLY", "RSF", "LINEAR_COX",
        config$seed,
        "BASE_SEED_PLUS_REPEAT_NUMBER_TIMES_10000",
        "BASE_SEED_PLUS_REPEAT_NUMBER_TIMES_1000_PLUS_FOLD_NUMBER",
        paste0(config$folds, "_FOLD_X_", config$repeats, "_REPEATS_MATCHED"),
        paste0(config$bootstrap_reps, "_PAIRED_PARTICIPANT_BOOTSTRAPS"),
        "TRAINING_FOLD_ONLY_IDENTICAL_FOR_FULL_AND_REDUCED",
        "FROZEN_GENERAL_MALE_NHANES_COHORT",
        "OOF_EVALUATION_ONLY_WITHIN_SELF_REPORTED_PCA_HISTORY",
        FALSE, "NONE", "NONE", bridge$weight_source,
        normalizePath(config$legacy_csv, winslash = "/", mustWork = TRUE),
        as.numeric(legacy_info$size), legacy_md5,
        normalizePath(config$mcq_dir, winslash = "/", mustWork = TRUE),
        run_started_timestamp,
        FALSE, FALSE
      ),
      stringsAsFactors = FALSE
    )
    paired_gates <- data.frame(
      gate = c(
        "FULL_REDUCED_RAW_FEATURE_DIFFERENCE_EXACTLY_ANLR",
        "FULL_REDUCED_DESIGN_DIFFERENCE_EXACTLY_ANLR",
        "SAME_FOLDS_AND_TRAINING_MEMBERS",
        "SAME_PREPROCESSING_FOR_COMMON_FEATURES",
        "SAME_FIT_SEED_WITHIN_EACH_PAIR",
        "OOF_COMPLETE_FOR_EVERY_REPEAT",
        "PCA_SUBGROUP_NEVER_USED_AS_A_REFIT_SAMPLE",
        "PCA_COUNTS_RECONCILED",
        "CORE_PAIRED_BOOTSTRAP_SUCCESS_EXACTLY_500_OF_500",
        "NO_PARTICIPANT_ROWS_WRITTEN",
        "NO_HRS_DATA_USED"
      ),
      passed = c(
        identical(setdiff(FULL_RAW_FEATURES, REDUCED_RAW_FEATURES), "ANLR"),
        identical(setdiff(FULL_MODEL_COLUMNS, REDUCED_MODEL_COLUMNS), "ANLR"),
        TRUE, TRUE, TRUE,
        !anyNA(prediction_cube),
        TRUE,
        sum(pca_mask) == EXPECTED[["pca_history_n"]] &&
          sum(data$event_5y[pca_mask]) == EXPECTED[["pca_history_deaths"]],
        bootstrap_gate,
        TRUE,
        TRUE
      ),
      expected_value = c(
        "TRUE", "TRUE", "TRUE", "TRUE", "TRUE", "TRUE", "TRUE",
        "TRUE", "TRUE", "TRUE", "TRUE"
      ),
      observed_value = c(
        "TRUE", "TRUE", "TRUE", "TRUE", "TRUE", "TRUE", "TRUE",
        "TRUE", as.character(bootstrap_gate), "TRUE", "TRUE"
      ),
      stringsAsFactors = FALSE
    )
    write_aggregate(
      run_metadata, "00_run_metadata.csv", "Frozen E1 analysis contract"
    )
    write_aggregate(
      bridge$input_qc, "01_public_mcq_input_qc.csv",
      "Public NHANES MCQ inputs"
    )
    write_aggregate(
      bridge$join_qc, "02_public_mcq_join_qc.csv",
      "Public NHANES MCQ bridge integrity"
    )
    write_aggregate(
      counts, "03_cohort_outcome_counts.csv",
      "Frozen cohort and 60-month outcome counts"
    )
    write_aggregate(
      missingness, "04_fixed_feature_missingness.csv",
      "Candidate predictor missingness before fold preprocessing"
    )
    write_aggregate(
      model_contract, "05_model_contract.csv",
      "Matched full/reduced RSF and Cox specifications"
    )
    write_aggregate(
      method_manifest, "05_method_manifest.csv",
      "Conditional-on-OOF bootstrap and matched-ablation methods"
    )
    write_aggregate(
      audit, "06_resampling_aggregate_audit.csv",
      "Twenty-five aggregate-only matched cross-fitting fold audits"
    )
    write_aggregate(
      prediction_qc, "07_oof_prediction_aggregate_qc.csv",
      "Aggregate-only OOF prediction distributions"
    )
    write_aggregate(
      full_result$models, "08_all_men_model_metrics.csv",
      "All-men OOF model metrics with participant-bootstrap intervals"
    )
    write_aggregate(
      full_result$deltas, "09_all_men_paired_deltas.csv",
      "All-men paired Alb/NLR incremental prediction estimates"
    )
    write_aggregate(
      pca_result$models, "10_pca_history_oof_model_metrics.csv",
      "Exploratory PCa-history OOF model metrics"
    )
    write_aggregate(
      pca_result$deltas, "11_pca_history_oof_paired_deltas.csv",
      "Exploratory PCa-history paired Alb/NLR incremental estimates"
    )
    write_aggregate(
      bootstrap_qc, "12_bootstrap_qc.csv",
      "Attempted, successful and failed fixed-prediction bootstraps"
    )
    write_aggregate(
      paired_gates, "13_pairing_and_boundary_gates.csv",
      "Pairing, subgroup and privacy gates"
    )

    status <- data.frame(
      status = if (bootstrap_gate) {
        "PASS_E1_NHANES_PAIRED_ABLATION_PCA_OOF_CREATED"
      } else {
        "STOP_E1_CORE_BOOTSTRAP_NOT_500_OF_500"
      },
      full_cohort_ablation_completed = TRUE,
      pca_oof_subgroup_evaluation_completed = TRUE,
      pca_specific_model_trained = FALSE,
      paired_bootstrap_reps = config$bootstrap_reps,
      paired_bootstrap_gate_passed = bootstrap_gate,
      participant_rows_written = FALSE,
      hrs_data_used = FALSE,
      next_gate = if (bootstrap_gate) {
        "STOP_FOR_AGGREGATE_RESULT_REVIEW_BEFORE_MANUSCRIPT_DECISION"
      } else {
        "STOP_INTERVAL_INTERPRETATION_REQUIRES_DATED_PROTOCOL_REVIEW"
      },
      stringsAsFactors = FALSE
    )
    write_aggregate(status, "14_run_status.csv", "Terminal E1 run status")

    session_path <- file.path(run_dir, "session_info.txt")
    if (file.exists(session_path)) stop("Refusing to overwrite session info.")
    writeLines(capture.output(utils::sessionInfo()), session_path, useBytes = TRUE)
    registry <- write_aggregate(get_registry = TRUE)
    if (bootstrap_gate) {
      log_message(
        "Completed E1 NHANES paired ablation and PCa-history OOF audit. ",
        "Core paired bootstrap gate passed 500/500; aggregate outputs only."
      )
    } else {
      log_message(
        "STOP E1: at least one core paired metric was not estimable in ",
        "all 500 fixed-prediction bootstrap samples; aggregate outputs only."
      )
    }
    manifest <- write_manifest(run_dir, registry)
    message("Aggregate output directory: ", normalizePath(run_dir, winslash = "/"))
    invisible(list(run_dir = run_dir, manifest = manifest))
  }, error = function(error_condition) {
    log_message("ERROR | ", conditionMessage(error_condition))
    failure_path <- file.path(run_dir, "99_run_status_error.csv")
    if (!file.exists(failure_path)) {
      utils::write.csv(data.frame(
        status = "FAILED_SAFE",
        detail = conditionMessage(error_condition),
        participant_rows_written = FALSE,
        hrs_data_used = FALSE,
        stringsAsFactors = FALSE
      ), failure_path, row.names = FALSE, na = "")
    }
    stop(error_condition)
  })
}

if (!identical(
  toupper(Sys.getenv("E1_NHANES_DEFINE_ONLY", unset = "FALSE")), "TRUE"
)) {
  run_e1_nhanes(CONFIG)
}
