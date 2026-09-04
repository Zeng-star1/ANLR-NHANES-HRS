# =============================================================================
# FT-02XP: External validation with censoring-aware precision-recall in HRS
# =============================================================================
#
# IMPORTANT DATA BOUNDARY
# - Run this script manually in RStudio on the researcher's computer.
# - Codex must not run this script on person-level HRS data.
# - HRS rows and HHID/PN remain in local memory only.
# - Only aggregate tables, aggregate plot data, figures, logs, and manifests
#   are written. No participant IDs, row-level predictions, or row-level
#   outcomes are written.
#
# SCIENTIFIC BOUNDARY
# - The exact FT-01 preprocessing, RSF, and two Cox models are unchanged.
# - Only the exploratory XGBoost-Cox booster and its paired centered Breslow
#   baseline come from the prespecified mean-normalized-weight FT-01X patch.
# - The obsolete raw-weight external XGBoost result remains quarantined.
# - HRS contributes no imputation values, scaling, feature selection, tuning,
#   model refitting, recalibration, threshold optimization, or cutoff search.
# - Primary HRS analysis is unweighted.
# - VBS-weighted, CVD-definition, and date-imprecision analyses are
#   prespecified sensitivity analyses.
# =============================================================================

options(stringsAsFactors = FALSE, warn = 1, scipen = 999, width = 140)

FT02_VERSION <- "FT02XP_HRS_EXTERNAL_VALIDATION_XGB_NORMALIZED_IPCW_PR_V1"
EXPECTED_FT01_VERSION <- "FT01X_NHANES_XGB_NORMALIZED_PATCH_V1_1"
EXPECTED_ARTIFACT_MD5 <- "c4d806aafcfc359842580eb9f6b3a70f"
EXPECTED_ARTIFACT_N <- 12646L
EXPECTED_ARTIFACT_EVENTS <- 734L
EXPECTED_XGB_WEIGHT_NORMALIZATION <- paste0(
  "divide_by_full_nhanes_weight_mean_preserve_relative_weights"
)
XGB_EXTERNAL_MIN_UNIQUE <- 100L
XGB_EXTERNAL_MAX_TIE_FRACTION <- 0.20
XGB_EXTERNAL_MIN_SD <- 1e-4
XGB_EXTERNAL_MIN_RANGE <- 0.02
HORIZON_MONTHS <- 60
MONTH_DAYS <- 365.25 / 12
RANDOM_SEED <- 20260816L
ID_NORMALIZATION_VERSION <- "NAME_MAPPED_CHARACTER_IDS_V2"

FIXED_FEATURES <- c(
  "ANLR", "AGE", "MARITAL.STATUS", "PIR", "DIABETES", "TOTAL.CANCER",
  "TC_mg", "SBU", "NE_P", "WBC", "MONO", "CVD_problem"
)

MODEL_ROLES <- c(
  rsf_primary = "Primary RSF",
  cox_linear_secondary = "Secondary linear Cox",
  cox_spline_supportive = "Supportive spline Cox",
  xgb_cox_exploratory = "Exploratory XGBoost-Cox"
)

env_or_default <- function(name, default) {
  value <- Sys.getenv(name, unset = "")
  if (nzchar(value)) value else default
}

env_integer <- function(name, default, lower = 0L) {
  value <- env_or_default(name, as.character(default))
  parsed <- suppressWarnings(as.integer(value))
  if (length(parsed) != 1L || is.na(parsed) || parsed < lower) {
    stop(name, " must be one integer >= ", lower, ".", call. = FALSE)
  }
  parsed
}

default_hrs_project <- ""
default_artifact <- ""

CONFIG <- list(
  project_root = env_or_default("HRS_PROJECT_ROOT", default_hrs_project),
  artifact_path = env_or_default("FT02X_FROZEN_ARTIFACT", default_artifact),
  expected_artifact_md5 = tolower(env_or_default(
    "FT02X_EXPECTED_ARTIFACT_MD5", EXPECTED_ARTIFACT_MD5
  )),
  output_root = env_or_default(
    "FT02X_OUTPUT_ROOT",
    file.path(
      default_hrs_project,
      "04_results",
      "FT02XP_XGB_NORMALIZED_EXTERNAL_VALIDATION_IPCW_PR_V1"
    )
  ),
  bootstrap_reps = env_integer("FT02X_BOOTSTRAP_REPS", 500L, lower = 0L),
  seed = env_integer("FT02X_RANDOM_SEED", RANDOM_SEED, lower = 1L),
  dca_thresholds = seq(0.01, 0.30, by = 0.01),
  roc_fpr_grid = seq(0, 1, by = 0.005),
  pr_recall_grid = seq(0, 1, by = 0.005),
  expected_vbs_n = 9934L,
  expected_male_n = 4066L,
  expected_anlr_eligible_n = 3937L,
  horizon_months = HORIZON_MONTHS
)

required_packages <- c(
  "haven", "dplyr", "readr", "survival", "ranger", "xgboost", "ggplot2",
  "patchwork"
)

check_packages <- function(packages = required_packages) {
  missing_packages <- packages[
    !vapply(packages, requireNamespace, logical(1), quietly = TRUE)
  ]
  if (length(missing_packages) > 0L) {
    stop(
      "Required R packages are not installed: ",
      paste(missing_packages, collapse = ", "),
      ". Install them in RStudio and rerun FT-02.",
      call. = FALSE
    )
  }
  if (utils::packageVersion("dplyr") < "1.1.0") {
    stop("dplyr >= 1.1.0 is required for one-to-one joins.", call. = FALSE)
  }
  invisible(TRUE)
}

make_unique_run_dir <- function(output_root) {
  if (!dir.exists(output_root)) {
    ok <- dir.create(output_root, recursive = TRUE, showWarnings = FALSE)
    if (!ok && !dir.exists(output_root)) {
      stop("Could not create FT-02 output root: ", output_root, call. = FALSE)
    }
  }
  stem <- paste0("hrs_external_", format(Sys.time(), "%Y%m%d_%H%M%S"))
  candidate <- file.path(output_root, stem)
  suffix <- 0L
  while (dir.exists(candidate)) {
    suffix <- suffix + 1L
    candidate <- file.path(output_root, sprintf("%s_%02d", stem, suffix))
  }
  ok <- dir.create(candidate, recursive = FALSE, showWarnings = FALSE)
  if (!ok || !dir.exists(candidate)) {
    stop("Could not create FT-02 run directory.", call. = FALSE)
  }
  normalizePath(candidate, winslash = "/", mustWork = TRUE)
}

new_logger <- function(log_path) {
  force(log_path)
  function(...) {
    text <- paste0(...)
    line <- paste0(
      format(Sys.time(), "%Y-%m-%d %H:%M:%S %z"), " | ", text
    )
    cat(line, "\n")
    cat(line, "\n", file = log_path, append = TRUE)
    invisible(line)
  }
}

write_status <- function(run_dir, status, detail = "") {
  writeLines(
    c(
      paste0("STATUS=", status),
      paste0("VERSION=", FT02_VERSION),
      paste0("TIME=", format(Sys.time(), "%Y-%m-%d %H:%M:%S %z")),
      paste0("DETAIL=", gsub("[\r\n]+", " ", detail))
    ),
    file.path(run_dir, "02_run_status.txt"),
    useBytes = TRUE
  )
}

FORBIDDEN_OUTPUT_COLUMNS <- c(
  "hhid", "pn", "rahhidpn", "combined_id", "participant_id",
  ".join_household", ".join_person", "row_id", "prediction",
  "event_5y_row", "time_5y_row"
)

write_safe_csv <- function(data, path) {
  if (!is.data.frame(data)) {
    stop("Safe CSV payload is not a data frame.", call. = FALSE)
  }
  if (any(tolower(names(data)) %in% tolower(FORBIDDEN_OUTPUT_COLUMNS))) {
    stop(
      "Refusing to write a table with a forbidden row-level or identifier column: ",
      basename(path),
      call. = FALSE
    )
  }
  if (file.exists(path)) {
    stop("Refusing to overwrite an FT-02 output: ", basename(path), call. = FALSE)
  }
  readr::write_csv(data, path, na = "")
  invisible(path)
}

manifest_rows <- function(values) {
  rows <- lapply(names(values), function(name) {
    value <- values[[name]]
    if (length(value) > 1L) value <- paste(value, collapse = "|")
    data.frame(
      item = name,
      value = if (length(value) == 0L || is.na(value)) "" else as.character(value),
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

validate_output_boundary <- function(config) {
  raw_dir <- file.path(config$project_root, "00_raw")
  normalize_text <- function(path) {
    tolower(gsub("\\\\", "/", normalizePath(
      path, winslash = "/", mustWork = FALSE
    )))
  }
  raw_text <- paste0(sub("/+$", "", normalize_text(raw_dir)), "/")
  output_text <- paste0(sub("/+$", "", normalize_text(config$output_root)), "/")
  if (startsWith(output_text, raw_text)) {
    stop("FT-02 output root must not be inside the HRS raw-data directory.", call. = FALSE)
  }
  invisible(TRUE)
}

# -----------------------------------------------------------------------------
# Frozen-artifact validation and scoring
# -----------------------------------------------------------------------------

strict_numeric <- function(x, variable_name) {
  if (inherits(x, "haven_labelled")) {
    x <- haven::zap_missing(x)
    x <- haven::zap_labels(x)
  }
  if (is.factor(x)) x <- as.character(x)
  if (is.character(x)) {
    trimmed <- trimws(x)
    trimmed[trimmed == ""] <- NA_character_
    converted <- suppressWarnings(as.numeric(trimmed))
    bad <- !is.na(trimmed) & is.na(converted)
    if (any(bad)) {
      stop(
        "Variable '", variable_name,
        "' contains nonnumeric nonmissing values.",
        call. = FALSE
      )
    }
    return(converted)
  }
  if (is.logical(x)) return(as.numeric(x))
  if (!is.numeric(x) && !is.integer(x)) {
    stop("Variable '", variable_name, "' is not numeric.", call. = FALSE)
  }
  as.numeric(x)
}

apply_frozen_preprocessing <- function(data, preprocessing) {
  missing_features <- setdiff(preprocessing$feature_order, names(data))
  if (length(missing_features) > 0L) {
    stop(
      "Scoring data are missing frozen features: ",
      paste(missing_features, collapse = ", "),
      call. = FALSE
    )
  }
  output <- matrix(
    NA_real_,
    nrow = nrow(data),
    ncol = length(preprocessing$model_columns),
    dimnames = list(NULL, preprocessing$model_columns)
  )
  for (variable in preprocessing$continuous_features) {
    parameters <- preprocessing$continuous[[variable]]
    x <- strict_numeric(data[[variable]], variable)
    if (any(!is.na(x) & !is.finite(x))) {
      stop("Nonfinite HRS value in ", variable, ".", call. = FALSE)
    }
    x[is.na(x)] <- parameters$median
    x <- pmin(pmax(x, parameters$lower_p01), parameters$upper_p99)
    output[, variable] <- (x - parameters$center) / parameters$scale
  }
  for (variable in preprocessing$categorical_features) {
    parameters <- preprocessing$categorical[[variable]]
    x <- strict_numeric(data[[variable]], variable)
    noninteger <- !is.na(x) &
      abs(x - round(x)) > sqrt(.Machine$double.eps)
    if (any(noninteger)) {
      stop("Noninteger HRS category in ", variable, ".", call. = FALSE)
    }
    x <- as.integer(round(x))
    unexpected <- sort(unique(
      x[!is.na(x) & !x %in% parameters$levels]
    ))
    if (length(unexpected) > 0L) {
      stop(
        "Unexpected HRS category in ", variable, ": ",
        paste(unexpected, collapse = ", "),
        call. = FALSE
      )
    }
    x[is.na(x)] <- parameters$mode
    for (level in setdiff(parameters$levels, parameters$reference)) {
      output[, paste0(variable, "__", level)] <- as.numeric(x == level)
    }
  }
  output <- as.data.frame(output, check.names = FALSE)
  if (!identical(names(output), preprocessing$model_columns)) {
    stop("Frozen model-matrix schema was not reproduced.", call. = FALSE)
  }
  if (anyNA(output) || any(!vapply(
    output, function(x) all(is.finite(x)), logical(1)
  ))) {
    stop("Frozen preprocessing produced invalid values.", call. = FALSE)
  }
  output
}

predict_cox_risk <- function(cox_fit, h0_horizon, model_data) {
  prediction_terms <- stats::delete.response(cox_fit$terms)
  design <- stats::model.matrix(
    prediction_terms, data = model_data, xlev = cox_fit$xlevels
  )
  coefficients <- stats::coef(cox_fit)
  missing_columns <- setdiff(names(coefficients), colnames(design))
  if (length(missing_columns) > 0L) {
    stop("Frozen Cox design matrix is incomplete.", call. = FALSE)
  }
  lp <- as.numeric(
    design[, names(coefficients), drop = FALSE] %*% coefficients
  )
  risk <- -expm1(-h0_horizon * exp(pmin(lp, 700)))
  risk <- pmin(pmax(risk, 0), 1)
  if (any(!is.finite(risk))) {
    stop("Frozen Cox prediction produced nonfinite risk.", call. = FALSE)
  }
  risk
}

predict_rsf_risk <- function(rsf_fit, model_data, horizon) {
  prediction <- stats::predict(rsf_fit, data = model_data, num.threads = 1L)
  eligible <- which(prediction$unique.death.times <= horizon)
  if (length(eligible) == 0L) {
    stop("Frozen RSF has no event time by the horizon.", call. = FALSE)
  }
  risk <- 1 - prediction$survival[, max(eligible)]
  risk <- pmin(pmax(as.numeric(risk), 0), 1)
  if (any(!is.finite(risk))) {
    stop("Frozen RSF prediction produced nonfinite risk.", call. = FALSE)
  }
  risk
}

predict_xgb_risk <- function(
    booster, model_data, baseline, horizon, model_columns) {
  eligible <- which(baseline$baseline_table$time <= horizon)
  h0 <- if (horizon == 60 && !is.null(baseline$h0_60)) {
    baseline$h0_60
  } else if (length(eligible) > 0L) {
    baseline$baseline_table$cumulative_hazard[max(eligible)]
  } else {
    0
  }
  matrix_data <- as.matrix(model_data[, model_columns, drop = FALSE])
  margin <- as.numeric(stats::predict(
    booster,
    xgboost::xgb.DMatrix(data = matrix_data),
    outputmargin = TRUE
  ))
  if (any(!is.finite(margin))) {
    stop("Frozen XGBoost prediction produced nonfinite margins.", call. = FALSE)
  }
  if (h0 == 0) return(rep(0, length(margin)))
  log_hazard <- log(h0) + margin - baseline$margin_center
  cumulative_hazard <- exp(pmin(log_hazard, log(.Machine$double.xmax)))
  risk <- -expm1(-cumulative_hazard)
  risk <- pmin(pmax(as.numeric(risk), 0), 1)
  if (any(!is.finite(risk))) {
    stop("Frozen XGBoost absolute-risk conversion failed.", call. = FALSE)
  }
  risk
}

validate_frozen_artifact <- function(path, expected_md5) {
  if (!file.exists(path)) {
    stop("Frozen FT-01 artifact not found: ", path, call. = FALSE)
  }
  observed_md5 <- tolower(unname(tools::md5sum(path)))
  if (!identical(observed_md5, tolower(expected_md5))) {
    stop(
      "Frozen artifact MD5 mismatch. Expected ", expected_md5,
      ", observed ", observed_md5, ".",
      call. = FALSE
    )
  }
  artifact <- readRDS(path)
  artifact_patched_components <- unique(unlist(strsplit(
    as.character(artifact$metadata$patched_components),
    "\\|",
    fixed = FALSE
  )))
  required_names <- c(
    "metadata", "fixed_features", "preprocessing", "models",
    "cox_baseline_cumulative_hazard_60", "xgb_cox_breslow_baseline"
  )
  if (!all(required_names %in% names(artifact)) ||
      !identical(artifact$metadata$version, EXPECTED_FT01_VERSION) ||
      !identical(as.integer(artifact$metadata$n_nhanes), EXPECTED_ARTIFACT_N) ||
      !identical(
        as.integer(artifact$metadata$events_5y_nhanes),
        EXPECTED_ARTIFACT_EVENTS
      ) ||
      !identical(as.integer(artifact$metadata$horizon_months), 60L) ||
      !identical(
        artifact$metadata$xgb_training_weight_normalization,
        EXPECTED_XGB_WEIGHT_NORMALIZATION
      ) ||
      !all(c(
        "xgb_cox_exploratory", "xgb_cox_breslow_baseline"
      ) %in% artifact_patched_components) ||
      !identical(artifact$fixed_features, FIXED_FEATURES) ||
      !identical(artifact$preprocessing$feature_order, FIXED_FEATURES) ||
      !identical(names(artifact$models), names(MODEL_ROLES)) ||
      !isFALSE(artifact$metadata$hrs_redevelopment_allowed) ||
      !isFALSE(artifact$metadata$row_level_training_data_included)) {
    stop("Frozen artifact failed the FT-02 structural gate.", call. = FALSE)
  }
  forbidden_cox <- c(
    "linear.predictors", "residuals", "weights", "y", "x", "model",
    "na.action", "influence"
  )
  forbidden_rsf <- c(
    "predictions", "survival", "chf", "case.weights", "weights",
    "inbag.counts"
  )
  if (any(forbidden_cox %in%
          names(artifact$models$cox_linear_secondary)) ||
      any(forbidden_cox %in%
          names(artifact$models$cox_spline_supportive)) ||
      any(forbidden_rsf %in% names(artifact$models$rsf_primary)) ||
      !inherits(artifact$models$xgb_cox_exploratory, "xgb.Booster") ||
      !is.finite(artifact$xgb_cox_breslow_baseline$h0_60) ||
      artifact$xgb_cox_breslow_baseline$h0_60 <= 0) {
    stop("Frozen artifact contains an invalid or row-bearing model object.", call. = FALSE)
  }
  attr(artifact, "validated_md5") <- observed_md5
  artifact
}

score_frozen_artifact <- function(artifact, feature_data) {
  model_data <- apply_frozen_preprocessing(
    feature_data, artifact$preprocessing
  )
  risks <- list(
    rsf_primary = predict_rsf_risk(
      artifact$models$rsf_primary,
      model_data,
      artifact$metadata$horizon_months
    ),
    cox_linear_secondary = predict_cox_risk(
      artifact$models$cox_linear_secondary,
      artifact$cox_baseline_cumulative_hazard_60$cox_linear_secondary,
      model_data
    ),
    cox_spline_supportive = predict_cox_risk(
      artifact$models$cox_spline_supportive,
      artifact$cox_baseline_cumulative_hazard_60$cox_spline_supportive,
      model_data
    ),
    xgb_cox_exploratory = predict_xgb_risk(
      artifact$models$xgb_cox_exploratory,
      model_data,
      artifact$xgb_cox_breslow_baseline,
      artifact$metadata$horizon_months,
      artifact$preprocessing$model_columns
    )
  )
  if (!identical(names(risks), names(MODEL_ROLES)) ||
      any(!vapply(risks, function(x) {
        length(x) == nrow(feature_data) &&
          all(is.finite(x) & x >= 0 & x <= 1)
      }, logical(1)))) {
    stop("Frozen artifact scoring failed its output gate.", call. = FALSE)
  }
  risks
}

# -----------------------------------------------------------------------------
# Restricted HRS source reading and VBS-left linkage
# -----------------------------------------------------------------------------

SOURCE_SPEC <- list(
  VBS = list(
    file_name = "vbs16v3.dta",
    columns = c(
      "hhid", "pn", "palb", "palym", "paneu", "pamon", "pbun",
      "pchol", "pneut", "pwbc", "pvbs_n_days"
    )
  ),
  RAND = list(
    file_name = "randhrs1992_2022v1.dta",
    columns = c(
      "hhid", "pn", "ragender", "r13agey_e", "r13mstat",
      "h13inpovr", "r13diabe", "r13cancre"
    )
  ),
  TRACKER = list(
    file_name = "trk2022tr_r.dta",
    columns = c(
      "HHID", "PN", "PIWYEAR", "PIWMONTH", "VBS16VALID",
      "KNOWNDECEASEDYR", "KNOWNDECEASEDMO", "KNOWNDECEASEDSOURCE",
      "LASTALIVEYR", "LASTALIVEMO", "LASTALIVESOURCE",
      "PVBSWGTR", "STRATUM", "SECU"
    )
  ),
  FAT2016 = list(
    file_name = "h16f2c.dta",
    columns = c("hhid", "pn", "pc036", "pc053")
  )
)

resolve_columns_case_insensitive <- function(available, requested, dataset) {
  resolved <- character(length(requested))
  for (index in seq_along(requested)) {
    match_index <- which(tolower(available) == tolower(requested[index]))
    if (length(match_index) != 1L) {
      stop(
        dataset, " field '", requested[index],
        "' is missing or ambiguous in the configured source release.",
        call. = FALSE
      )
    }
    resolved[index] <- available[match_index]
  }
  resolved
}

read_selected_source <- function(path, requested, dataset, log_message) {
  if (!file.exists(path)) {
    stop("Configured ", dataset, " source file is missing.", call. = FALSE)
  }
  header <- haven::read_dta(path, n_max = 0)
  actual <- resolve_columns_case_insensitive(names(header), requested, dataset)
  rm(header)
  log_message(
    "Reading ", length(actual), " prespecified columns from ", dataset,
    "; no source values will be logged."
  )
  data <- haven::read_dta(path, col_select = dplyr::all_of(actual))
  returned <- names(data)
  returned_to_actual <- match(tolower(returned), tolower(actual))
  if (anyNA(returned_to_actual) || anyDuplicated(returned_to_actual) > 0L ||
      length(returned_to_actual) != length(requested)) {
    stop(
      dataset,
      " returned an unexpected selected-column layout; no row values were logged.",
      call. = FALSE
    )
  }
  names(data) <- requested[returned_to_actual]
  if (!setequal(names(data), requested) || anyDuplicated(names(data)) > 0L) {
    stop(
      dataset,
      " selected columns could not be mapped uniquely by source name; ",
      "no row values were logged.",
      call. = FALSE
    )
  }
  data <- data[, requested, drop = FALSE]
  as.data.frame(data, check.names = FALSE)
}

normalize_identifier <- function(x, width, label) {
  value <- x
  if (inherits(value, "haven_labelled")) {
    value <- haven::zap_labels(value)
  }
  if (is.factor(value)) {
    value <- as.character(value)
  }
  missing <- is.na(value)
  character_value <- rep(NA_character_, length(value))
  observed <- !missing
  if (is.numeric(value)) {
    character_value[observed] <- format(
      value[observed], scientific = FALSE, trim = TRUE, digits = 22
    )
  } else {
    character_value[observed] <- as.character(value[observed])
  }
  character_value <- trimws(character_value)
  character_value <- sub("\\.0+$", "", character_value)
  missing <- missing | is.na(character_value) | character_value == ""
  valid <- !missing & grepl(
    paste0("^[0-9]{1,", width, "}$"), character_value
  )
  normalized <- rep(NA_character_, length(character_value))
  normalized[valid] <- vapply(
    character_value[valid],
    function(current) {
      paste0(strrep("0", width - nchar(current)), current)
    },
    character(1)
  )
  list(
    value = normalized,
    missing_n = sum(missing),
    invalid_n = sum(!missing & !valid),
    label = label
  )
}

prepare_source_for_join <- function(data, dataset) {
  names(data)[tolower(names(data)) == "hhid"] <- "hhid"
  names(data)[tolower(names(data)) == "pn"] <- "pn"
  if (sum(names(data) == "hhid") != 1L || sum(names(data) == "pn") != 1L) {
    stop(dataset, " linkage columns are not unique.", call. = FALSE)
  }
  hhid <- normalize_identifier(data$hhid, 6L, "HHID")
  pn <- normalize_identifier(data$pn, 3L, "PN")
  valid <- !is.na(hhid$value) & !is.na(pn$value)
  key <- paste(hhid$value[valid], pn$value[valid], sep = ":")
  duplicate_rows <- sum(duplicated(key))
  integrity <- data.frame(
    dataset = dataset,
    n_rows = nrow(data),
    n_missing_hhid = hhid$missing_n,
    n_invalid_hhid = hhid$invalid_n,
    n_missing_pn = pn$missing_n,
    n_invalid_pn = pn$invalid_n,
    n_duplicate_rows_beyond_first = duplicate_rows,
    one_person_per_row = (
      all(valid) && duplicate_rows == 0L && length(key) == nrow(data)
    ),
    stringsAsFactors = FALSE
  )
  prepared <- data[, setdiff(names(data), c("hhid", "pn")), drop = FALSE]
  prepared$.join_household <- hhid$value
  prepared$.join_person <- pn$value
  prepared <- prepared[
    c(".join_household", ".join_person",
      setdiff(names(prepared), c(".join_household", ".join_person")))
  ]
  list(data = prepared, integrity = integrity)
}

join_hrs_sources <- function(prepared_sources) {
  joined <- prepared_sources$VBS$data
  original_n <- nrow(joined)
  audits <- list()
  for (dataset in c("RAND", "TRACKER", "FAT2016")) {
    right <- prepared_sources[[dataset]]$data
    flag <- paste0(".matched_", tolower(dataset))
    right[[flag]] <- TRUE
    joined <- dplyr::left_join(
      joined,
      right,
      by = c(".join_household", ".join_person"),
      relationship = "one-to-one"
    )
    if (nrow(joined) != original_n) {
      stop("VBS row count changed during ", dataset, " join.", call. = FALSE)
    }
    matched <- !is.na(joined[[flag]]) & joined[[flag]]
    audits[[dataset]] <- data.frame(
      base_dataset = "VBS",
      joined_dataset = dataset,
      n_vbs_rows = original_n,
      n_matched = sum(matched),
      n_not_matched = sum(!matched),
      match_percent = 100 * mean(matched),
      row_count_invariant = TRUE,
      relationship = "one-to-one",
      stringsAsFactors = FALSE
    )
    if (any(!matched)) {
      stop(
        dataset,
        " did not match every VBS row in the locked source releases.",
        call. = FALSE
      )
    }
  }
  flags <- grep("^\\.matched_", names(joined), value = TRUE)
  joined <- joined[, setdiff(names(joined), flags), drop = FALSE]
  list(data = joined, audit = do.call(rbind, audits))
}

clean_source_numeric <- function(x, name) {
  if (inherits(x, "haven_labelled")) {
    x <- haven::zap_missing(x)
    x <- haven::zap_labels(x)
  }
  strict_numeric(x, name)
}

sanitize_continuous <- function(x, valid, variable) {
  invalid <- !is.na(x) & (!is.finite(x) | !valid(x))
  result <- x
  result[invalid] <- NA_real_
  list(
    values = result,
    invalid_n = as.integer(sum(invalid)),
    missing_n = as.integer(sum(is.na(result))),
    variable = variable
  )
}

map_marital <- function(x) {
  mapped <- rep(NA_real_, length(x))
  mapped[x %in% c(1, 2, 3)] <- 2
  mapped[x %in% c(4, 5, 6, 7)] <- 1
  mapped[x == 8] <- 0
  mapped
}

map_binary_01 <- function(x) {
  mapped <- rep(NA_real_, length(x))
  mapped[x == 0] <- 0
  mapped[x == 1] <- 1
  mapped
}

map_cvd <- function(pc036, pc053, include_possible_stroke = FALSE) {
  positive <- pc036 %in% c(1, 3) | pc053 %in% c(1, 3)
  if (include_possible_stroke) positive <- positive | pc053 == 2
  negative <- pc036 %in% c(4, 5) & pc053 %in% c(4, 5)
  mapped <- rep(NA_real_, length(pc036))
  mapped[negative] <- 0
  mapped[positive] <- 1
  mapped
}

suppressed_code_rows <- function(variable, x, allowed) {
  invalid <- x[!is.na(x) & !x %in% allowed]
  if (length(invalid) == 0L) {
    return(data.frame(
      variable = variable, raw_code = "", n = 0L,
      n_display = "0", suppression_status = "none",
      stringsAsFactors = FALSE
    ))
  }
  counts <- as.data.frame(table(invalid), stringsAsFactors = FALSE)
  names(counts) <- c("raw_code", "n")
  counts$variable <- variable
  counts$n_display <- ifelse(counts$n < 10L, "<10", as.character(counts$n))
  counts$suppression_status <- ifelse(
    counts$n < 10L, "n_lt_10_exact_count_suppressed", "not_suppressed"
  )
  counts$n[counts$n < 10L] <- NA_integer_
  counts[c("variable", "raw_code", "n", "n_display", "suppression_status")]
}

build_feature_frames <- function(data, artifact) {
  source <- list(
    palb = clean_source_numeric(data$palb, "palb"),
    palym = clean_source_numeric(data$palym, "palym"),
    paneu = clean_source_numeric(data$paneu, "paneu"),
    pamon = clean_source_numeric(data$pamon, "pamon"),
    pbun = clean_source_numeric(data$pbun, "pbun"),
    pchol = clean_source_numeric(data$pchol, "pchol"),
    pneut = clean_source_numeric(data$pneut, "pneut"),
    pwbc = clean_source_numeric(data$pwbc, "pwbc"),
    pvbs_n_days = clean_source_numeric(data$pvbs_n_days, "pvbs_n_days"),
    ragender = clean_source_numeric(data$ragender, "ragender"),
    r13agey_e = clean_source_numeric(data$r13agey_e, "r13agey_e"),
    r13mstat = clean_source_numeric(data$r13mstat, "r13mstat"),
    h13inpovr = clean_source_numeric(data$h13inpovr, "h13inpovr"),
    r13diabe = clean_source_numeric(data$r13diabe, "r13diabe"),
    r13cancre = clean_source_numeric(data$r13cancre, "r13cancre"),
    VBS16VALID = clean_source_numeric(data$VBS16VALID, "VBS16VALID"),
    pc036 = clean_source_numeric(data$pc036, "pc036"),
    pc053 = clean_source_numeric(data$pc053, "pc053"),
    PVBSWGTR = clean_source_numeric(data$PVBSWGTR, "PVBSWGTR"),
    STRATUM = clean_source_numeric(data$STRATUM, "STRATUM"),
    SECU = clean_source_numeric(data$SECU, "SECU")
  )

  palb <- sanitize_continuous(source$palb, function(x) x > 0, "palb")
  palym <- sanitize_continuous(source$palym, function(x) x >= 0, "palym")
  paneu <- sanitize_continuous(source$paneu, function(x) x > 0, "paneu")
  pamon <- sanitize_continuous(source$pamon, function(x) x >= 0, "pamon")
  pbun <- sanitize_continuous(source$pbun, function(x) x > 0, "pbun")
  pchol <- sanitize_continuous(source$pchol, function(x) x > 0, "pchol")
  pneut <- sanitize_continuous(
    source$pneut, function(x) x >= 0 & x <= 100, "pneut"
  )
  pwbc <- sanitize_continuous(source$pwbc, function(x) x > 0, "pwbc")
  age <- sanitize_continuous(
    source$r13agey_e, function(x) x >= 18 & x <= 120, "r13agey_e"
  )
  pir <- sanitize_continuous(
    source$h13inpovr, function(x) x >= 0, "h13inpovr"
  )

  anlr <- rep(NA_real_, nrow(data))
  anlr_valid <- !is.na(palb$values) & !is.na(palym$values) &
    !is.na(paneu$values)
  anlr[anlr_valid] <- (
    palb$values[anlr_valid] * palym$values[anlr_valid] /
      paneu$values[anlr_valid]
  )

  features <- data.frame(
    ANLR = anlr,
    AGE = age$values,
    MARITAL.STATUS = map_marital(source$r13mstat),
    PIR = pir$values,
    DIABETES = map_binary_01(source$r13diabe),
    TOTAL.CANCER = map_binary_01(source$r13cancre),
    TC_mg = pchol$values,
    SBU = pbun$values,
    NE_P = pneut$values,
    WBC = pwbc$values,
    MONO = pamon$values,
    CVD_problem = map_cvd(source$pc036, source$pc053, FALSE),
    check.names = FALSE
  )
  features_cvd_sensitivity <- features
  features_cvd_sensitivity$CVD_problem <- map_cvd(
    source$pc036, source$pc053, TRUE
  )

  continuous_audits <- list(
    palb, palym, paneu, pamon, pbun, pchol, pneut, pwbc, age, pir
  )
  invalid_summary <- do.call(rbind, lapply(continuous_audits, function(x) {
    data.frame(
      source_variable = x$variable,
      invalid_to_missing_n = x$invalid_n,
      missing_after_validity_n = x$missing_n,
      stringsAsFactors = FALSE
    )
  }))

  unexpected <- do.call(rbind, list(
    suppressed_code_rows("ragender", source$ragender, c(1, 2)),
    suppressed_code_rows("r13mstat", source$r13mstat, 1:8),
    suppressed_code_rows("r13diabe", source$r13diabe, c(0, 1)),
    suppressed_code_rows("r13cancre", source$r13cancre, c(0, 1)),
    suppressed_code_rows("VBS16VALID", source$VBS16VALID, c(0, 1)),
    suppressed_code_rows("pc036", source$pc036, c(1, 2, 3, 4, 5, 8, 9)),
    suppressed_code_rows("pc053", source$pc053, c(1, 2, 3, 4, 5, 8, 9))
  ))

  missingness <- do.call(rbind, lapply(FIXED_FEATURES, function(variable) {
    preprocessing <- if (variable %in%
                         artifact$preprocessing$continuous_features) {
      artifact$preprocessing$continuous[[variable]]
    } else {
      artifact$preprocessing$categorical[[variable]]
    }
    data.frame(
      feature = variable,
      n_total = nrow(features),
      n_missing_before_frozen_imputation = sum(is.na(features[[variable]])),
      percent_missing_before_frozen_imputation =
        100 * mean(is.na(features[[variable]])),
      frozen_imputation_type = if (
        variable %in% artifact$preprocessing$continuous_features
      ) "NHANES_median" else "NHANES_mode",
      frozen_imputation_value = if (
        variable %in% artifact$preprocessing$continuous_features
      ) preprocessing$median else preprocessing$mode,
      hrs_imputation_estimated = FALSE,
      stringsAsFactors = FALSE
    )
  }))

  list(
    source = source,
    features = features,
    features_cvd_sensitivity = features_cvd_sensitivity,
    anlr_valid = anlr_valid,
    invalid_summary = invalid_summary,
    unexpected_codes = unexpected,
    missingness = missingness
  )
}

# -----------------------------------------------------------------------------
# Mortality follow-up with prespecified month-imprecision sensitivity bounds
# -----------------------------------------------------------------------------

whole_number_valid <- function(x) {
  !is.na(x) & is.finite(x) &
    abs(x - round(x)) <= sqrt(.Machine$double.eps)
}

date_from_month <- function(year, month, position = c("midpoint", "first", "last")) {
  position <- match.arg(position)
  n <- length(year)
  output <- as.Date(rep(NA_character_, n))
  valid <- whole_number_valid(year) & whole_number_valid(month) &
    year >= 1900 & year <= 2200 & month >= 1 & month <= 12
  if (!any(valid)) return(output)
  first <- as.Date(sprintf(
    "%04d-%02d-01",
    as.integer(round(year[valid])),
    as.integer(round(month[valid]))
  ))
  selected <- switch(
    position,
    first = first,
    midpoint = first + 14L,
    last = as.Date(format(first + 32L, "%Y-%m-01")) - 1L
  )
  output[valid] <- selected
  output
}

TIMING_SCENARIOS <- data.frame(
  scenario = c(
    "PRIMARY_MIDPOINT",
    "SHORT_FOLLOWUP_BOUND",
    "LONG_FOLLOWUP_BOUND"
  ),
  interview_month_position = c("midpoint", "last", "first"),
  endpoint_month_position = c("midpoint", "first", "last"),
  role = c(
    "primary",
    "sensitivity_baseline_latest_endpoint_earliest",
    "sensitivity_baseline_earliest_endpoint_latest"
  ),
  stringsAsFactors = FALSE
)

construct_followup_scenario <- function(data, scenario_row) {
  fields <- c(
    "PIWYEAR", "PIWMONTH", "pvbs_n_days",
    "KNOWNDECEASEDYR", "KNOWNDECEASEDMO", "KNOWNDECEASEDSOURCE",
    "LASTALIVEYR", "LASTALIVEMO", "LASTALIVESOURCE"
  )
  missing_fields <- setdiff(fields, names(data))
  if (length(missing_fields) > 0L) {
    stop(
      "Follow-up source fields are missing: ",
      paste(missing_fields, collapse = ", "),
      call. = FALSE
    )
  }
  x <- lapply(fields, function(field) {
    clean_source_numeric(data[[field]], field)
  })
  names(x) <- fields
  n <- nrow(data)

  baseline_interview <- date_from_month(
    x$PIWYEAR,
    x$PIWMONTH,
    scenario_row$interview_month_position
  )
  interval_valid <- whole_number_valid(x$pvbs_n_days) &
    x$pvbs_n_days >= 0
  baseline <- as.Date(rep(NA_character_, n))
  baseline_valid <- !is.na(baseline_interview) & interval_valid
  baseline[baseline_valid] <- baseline_interview[baseline_valid] +
    as.integer(round(x$pvbs_n_days[baseline_valid]))

  death_date <- date_from_month(
    x$KNOWNDECEASEDYR,
    x$KNOWNDECEASEDMO,
    scenario_row$endpoint_month_position
  )
  last_alive_date <- date_from_month(
    x$LASTALIVEYR,
    x$LASTALIVEMO,
    scenario_row$endpoint_month_position
  )

  result <- data.frame(
    time_5y = rep(NA_real_, n),
    event_5y = rep(NA_integer_, n),
    outcome_usable = rep(FALSE, n),
    followup_source = rep("EXCLUDED", n),
    eligible_death_source = rep(NA_integer_, n),
    exclusion_reason = rep(NA_character_, n),
    raw_followup_months = rep(NA_real_, n),
    stringsAsFactors = FALSE
  )

  for (i in seq_len(n)) {
    if (!baseline_valid[i]) {
      result$exclusion_reason[i] <- if (!interval_valid[i]) {
        "INVALID_PVBS_N_DAYS"
      } else {
        "INVALID_BASELINE_MONTH_OR_YEAR"
      }
      next
    }

    death_fields_present <- any(!is.na(c(
      x$KNOWNDECEASEDYR[i],
      x$KNOWNDECEASEDMO[i],
      x$KNOWNDECEASEDSOURCE[i]
    )))

    if (death_fields_present) {
      source_valid <- whole_number_valid(x$KNOWNDECEASEDSOURCE[i]) &&
        x$KNOWNDECEASEDSOURCE[i] %in% 1:4
      if (!source_valid) {
        result$exclusion_reason[i] <- "INELIGIBLE_OR_MISSING_DEATH_SOURCE"
        next
      }
      if (whole_number_valid(x$KNOWNDECEASEDMO[i]) &&
          x$KNOWNDECEASEDMO[i] == 98) {
        result$exclusion_reason[i] <- "DEATH_MONTH_UNKNOWN_CODE_98"
        next
      }
      death_valid <- !is.na(death_date[i]) &
        whole_number_valid(x$KNOWNDECEASEDYR[i]) &
        whole_number_valid(x$KNOWNDECEASEDMO[i])
      if (!death_valid) {
        result$exclusion_reason[i] <- "INVALID_DEATH_MONTH_OR_YEAR"
        next
      }
      followup <- as.numeric(death_date[i] - baseline[i]) / MONTH_DAYS
      if (!is.finite(followup) || followup <= 0) {
        result$exclusion_reason[i] <- "NONPOSITIVE_DEATH_FOLLOWUP"
        next
      }
      result$raw_followup_months[i] <- followup
      result$time_5y[i] <- min(followup, HORIZON_MONTHS)
      result$event_5y[i] <- as.integer(followup <= HORIZON_MONTHS)
      result$outcome_usable[i] <- TRUE
      result$eligible_death_source[i] <- as.integer(
        round(x$KNOWNDECEASEDSOURCE[i])
      )
      result$followup_source[i] <- if (followup <= HORIZON_MONTHS) {
        "ELIGIBLE_DEATH_BY_60"
      } else {
        "KNOWN_DEATH_AFTER_60"
      }
      next
    }

    last_source_valid <- whole_number_valid(x$LASTALIVESOURCE[i]) &&
      x$LASTALIVESOURCE[i] %in% 1:4
    last_date_valid <- !is.na(last_alive_date[i]) &
      whole_number_valid(x$LASTALIVEYR[i]) &
      whole_number_valid(x$LASTALIVEMO[i])
    if (!last_source_valid || !last_date_valid) {
      result$exclusion_reason[i] <- "NO_USABLE_LAST_ALIVE_DATE"
      next
    }
    followup <- as.numeric(last_alive_date[i] - baseline[i]) / MONTH_DAYS
    if (!is.finite(followup) || followup <= 0) {
      result$exclusion_reason[i] <- "NONPOSITIVE_LAST_ALIVE_FOLLOWUP"
      next
    }
    result$raw_followup_months[i] <- followup
    result$time_5y[i] <- min(followup, HORIZON_MONTHS)
    result$event_5y[i] <- 0L
    result$outcome_usable[i] <- TRUE
    result$followup_source[i] <- if (followup < HORIZON_MONTHS) {
      "LAST_ALIVE_EARLY_CENSOR"
    } else {
      "REACHED_60_EVENT_FREE"
    }
  }

  if (any(result$outcome_usable & (
      is.na(result$time_5y) | !is.finite(result$time_5y) |
      result$time_5y <= 0 | result$time_5y > HORIZON_MONTHS |
      is.na(result$event_5y) | !result$event_5y %in% c(0L, 1L)
  ))) {
    stop("Constructed HRS outcome failed its internal validity gate.", call. = FALSE)
  }
  result
}

summarize_outcome <- function(outcome, candidate_mask, scenario, role) {
  eligible <- candidate_mask & outcome$outcome_usable
  excluded <- candidate_mask & !outcome$outcome_usable
  data.frame(
    scenario = scenario,
    role = role,
    candidate_cohort_n = sum(candidate_mask),
    usable_outcome_n = sum(eligible),
    excluded_outcome_n = sum(excluded),
    deaths_by_60_n = sum(
      eligible & outcome$event_5y == 1L, na.rm = TRUE
    ),
    event_free_through_60_n = sum(
      eligible & outcome$followup_source %in%
        c("REACHED_60_EVENT_FREE", "KNOWN_DEATH_AFTER_60"),
      na.rm = TRUE
    ),
    early_censor_n = sum(
      eligible & outcome$followup_source == "LAST_ALIVE_EARLY_CENSOR",
      na.rm = TRUE
    ),
    median_raw_followup_months = if (any(eligible)) {
      stats::median(outcome$raw_followup_months[eligible], na.rm = TRUE)
    } else {
      NA_real_
    },
    stringsAsFactors = FALSE
  )
}

summarize_outcome_exclusions <- function(outcome, candidate_mask, scenario) {
  reasons <- outcome$exclusion_reason[candidate_mask & !outcome$outcome_usable]
  reasons[is.na(reasons)] <- "UNSPECIFIED"
  if (length(reasons) == 0L) {
    return(data.frame(
      scenario = scenario, exclusion_reason = "NONE",
      n = 0L, n_display = "0", suppression_status = "none",
      stringsAsFactors = FALSE
    ))
  }
  counts <- as.data.frame(table(reasons), stringsAsFactors = FALSE)
  names(counts) <- c("exclusion_reason", "n")
  counts$scenario <- scenario
  counts$n_display <- ifelse(counts$n < 10L, "<10", as.character(counts$n))
  counts$suppression_status <- ifelse(
    counts$n < 10L, "n_lt_10_exact_count_suppressed", "not_suppressed"
  )
  counts$n[counts$n < 10L] <- NA_integer_
  counts[c(
    "scenario", "exclusion_reason", "n", "n_display",
    "suppression_status"
  )]
}

feature_missingness_by_stage <- function(features, artifact, masks) {
  rows <- list()
  counter <- 0L
  for (stage in names(masks)) {
    mask <- masks[[stage]]
    for (variable in FIXED_FEATURES) {
      counter <- counter + 1L
      frozen_value <- if (
        variable %in% artifact$preprocessing$continuous_features
      ) {
        artifact$preprocessing$continuous[[variable]]$median
      } else {
        artifact$preprocessing$categorical[[variable]]$mode
      }
      rows[[counter]] <- data.frame(
        stage = stage,
        feature = variable,
        n_stage = sum(mask),
        n_missing_before_frozen_imputation = sum(
          mask & is.na(features[[variable]])
        ),
        percent_missing_before_frozen_imputation = if (sum(mask) > 0L) {
          100 * mean(is.na(features[[variable]][mask]))
        } else {
          NA_real_
        },
        frozen_imputation_source = "NHANES_FT01",
        frozen_imputation_value = frozen_value,
        hrs_parameter_estimation = FALSE,
        stringsAsFactors = FALSE
      )
    }
  }
  do.call(rbind, rows)
}

# -----------------------------------------------------------------------------
# Censoring-aware point metrics and bootstrap intervals
# -----------------------------------------------------------------------------

build_ipcw_context <- function(time, event, base_weight = NULL, horizon = 60) {
  n <- length(time)
  if (is.null(base_weight)) base_weight <- rep(1, n)
  if (length(event) != n || length(base_weight) != n ||
      any(!is.finite(time) | time <= 0 | time > horizon) ||
      anyNA(event) || any(!event %in% c(0L, 1L)) ||
      any(!is.finite(base_weight) | base_weight <= 0)) {
    stop("Invalid IPCW metric inputs.", call. = FALSE)
  }
  censor_event <- event == 0L & time < horizon
  censor_times <- sort(unique(time[censor_event]))
  before <- after <- numeric(length(censor_times))
  survival_value <- 1
  if (length(censor_times) > 0L) {
    for (index in seq_along(censor_times)) {
      current_time <- censor_times[index]
      at_risk <- sum(base_weight[time >= current_time])
      censored <- sum(base_weight[censor_event & time == current_time])
      before[index] <- survival_value
      if (!is.finite(at_risk) || at_risk <= 0 ||
          !is.finite(censored) || censored < 0 || censored >= at_risk) {
        stop("Censoring survival became non-estimable.", call. = FALSE)
      }
      survival_value <- survival_value * (1 - censored / at_risk)
      after[index] <- survival_value
    }
  }
  g_left <- function(value) {
    if (length(censor_times) == 0L) return(rep(1, length(value)))
    vapply(value, function(x) {
      index <- which(censor_times < x)
      if (length(index) == 0L) 1 else after[max(index)]
    }, numeric(1))
  }
  g_at <- function(value) {
    if (length(censor_times) == 0L) return(rep(1, length(value)))
    vapply(value, function(x) {
      index <- which(censor_times <= x)
      if (length(index) == 0L) 1 else after[max(index)]
    }, numeric(1))
  }
  case <- event == 1L & time <= horizon
  control <- event == 0L & time >= horizon
  case_ipcw <- rep(0, n)
  control_ipcw <- rep(0, n)
  case_ipcw[case] <- base_weight[case] / g_left(time[case])
  g_horizon <- g_at(horizon)
  control_ipcw[control] <- base_weight[control] / g_horizon
  list(
    n = n,
    time = time,
    event = event,
    base_weight = base_weight,
    case = case,
    control = control,
    case_weight = case_ipcw,
    control_weight = control_ipcw,
    g_horizon = unname(g_horizon),
    denominator = sum(base_weight)
  )
}

weighted_dynamic_auc <- function(risk, context) {
  case_risk <- risk[context$case]
  control_risk <- risk[context$control]
  case_weight <- context$case_weight[context$case]
  control_weight <- context$control_weight[context$control]
  if (length(case_risk) == 0L || length(control_risk) == 0L ||
      sum(case_weight) <= 0 || sum(control_weight) <= 0) {
    return(NA_real_)
  }
  ordering <- order(control_risk)
  sorted_risk <- control_risk[ordering]
  sorted_weight <- control_weight[ordering]
  unique_risk <- unique(sorted_risk)
  group_weight <- vapply(unique_risk, function(value) {
    sum(sorted_weight[sorted_risk == value])
  }, numeric(1))
  cumulative <- c(0, cumsum(group_weight))
  contribution <- vapply(case_risk, function(value) {
    position_le <- findInterval(value, unique_risk)
    exact <- match(value, unique_risk, nomatch = 0L)
    position_less <- position_le - as.integer(exact > 0L)
    less_weight <- cumulative[position_less + 1L]
    tie_weight <- if (exact > 0L) group_weight[exact] else 0
    less_weight + 0.5 * tie_weight
  }, numeric(1))
  numerator <- sum(case_weight * contribution)
  denominator <- sum(case_weight) * sum(control_weight)
  unname(numerator / denominator)
}

trapezoid_auc <- function(false_positive_rate, true_positive_rate) {
  if (length(false_positive_rate) != length(true_positive_rate) ||
      length(false_positive_rate) < 2L ||
      any(!is.finite(false_positive_rate)) ||
      any(!is.finite(true_positive_rate)) ||
      is.unsorted(false_positive_rate, strictly = FALSE)) {
    stop("Invalid ROC coordinates for trapezoidal integration.", call. = FALSE)
  }
  increments <- diff(false_positive_rate)
  heights <- (
    head(true_positive_rate, -1L) + tail(true_positive_rate, -1L)
  ) / 2
  unname(sum(increments * heights))
}

weighted_dynamic_roc <- function(
    risk, context, fpr_grid = seq(0, 1, by = 0.005)
) {
  if (length(risk) != context$n || any(!is.finite(risk)) ||
      any(risk < 0 | risk > 1)) {
    stop("Invalid frozen-model risks for the IPCW ROC curve.", call. = FALSE)
  }
  if (length(fpr_grid) < 2L || any(!is.finite(fpr_grid)) ||
      any(fpr_grid < 0 | fpr_grid > 1) ||
      is.unsorted(fpr_grid, strictly = TRUE) ||
      fpr_grid[1] != 0 || tail(fpr_grid, 1L) != 1) {
    stop(
      "The privacy-safe ROC FPR grid must be strictly increasing from 0 to 1.",
      call. = FALSE
    )
  }

  case_risk <- risk[context$case]
  control_risk <- risk[context$control]
  case_weight <- context$case_weight[context$case]
  control_weight <- context$control_weight[context$control]
  total_case_weight <- sum(case_weight)
  total_control_weight <- sum(control_weight)
  if (length(case_risk) == 0L || length(control_risk) == 0L ||
      total_case_weight <= 0 || total_control_weight <= 0) {
    stop("IPCW ROC is not estimable because cases or controls are absent.", call. = FALSE)
  }

  grouped <- stats::aggregate(
    cbind(
      case_weight = c(case_weight, rep(0, length(control_weight))),
      control_weight = c(rep(0, length(case_weight)), control_weight)
    ),
    by = list(score = c(case_risk, control_risk)),
    FUN = sum
  )
  grouped <- grouped[order(grouped$score, decreasing = TRUE), , drop = FALSE]
  full_curve <- data.frame(
    false_positive_rate = c(
      0, cumsum(grouped$control_weight) / total_control_weight
    ),
    true_positive_rate = c(
      0, cumsum(grouped$case_weight) / total_case_weight
    ),
    stringsAsFactors = FALSE
  )
  full_curve$false_positive_rate <- pmin(
    pmax(full_curve$false_positive_rate, 0), 1
  )
  full_curve$true_positive_rate <- pmin(
    pmax(full_curve$true_positive_rate, 0), 1
  )

  unique_fpr <- unique(full_curve$false_positive_rate)
  upper_tpr <- vapply(unique_fpr, function(value) {
    max(full_curve$true_positive_rate[
      full_curve$false_positive_rate == value
    ])
  }, numeric(1))
  interpolated_tpr <- stats::approx(
    x = unique_fpr,
    y = upper_tpr,
    xout = fpr_grid,
    method = "linear",
    ties = "ordered",
    rule = 2
  )$y
  interpolated_tpr <- cummax(pmin(pmax(interpolated_tpr, 0), 1))

  # The first duplicate FPR point preserves a possible vertical rise at FPR=0.
  # Only this fixed, data-independent FPR grid is returned; score thresholds
  # and participant-level predictions never leave memory.
  privacy_safe_curve <- data.frame(
    point_order = seq_len(length(fpr_grid) + 1L),
    false_positive_rate = c(0, fpr_grid),
    true_positive_rate = c(0, interpolated_tpr),
    stringsAsFactors = FALSE
  )
  exact_auc <- weighted_dynamic_auc(risk, context)
  plotted_auc <- trapezoid_auc(fpr_grid, interpolated_tpr)
  list(
    curve = privacy_safe_curve,
    exact_auc = exact_auc,
    plotted_grid_auc = plotted_auc,
    absolute_auc_difference = abs(exact_auc - plotted_auc)
  )
}

make_ipcw_roc_curves <- function(
    time, event, risks, fpr_grid = seq(0, 1, by = 0.005)
) {
  if (!identical(names(risks), names(MODEL_ROLES))) {
    stop("ROC risk-list schema does not match the frozen models.", call. = FALSE)
  }
  context <- build_ipcw_context(
    time, event, base_weight = NULL, horizon = HORIZON_MONTHS
  )
  results <- lapply(names(risks), function(model) {
    value <- weighted_dynamic_roc(risks[[model]], context, fpr_grid)
    curve <- value$curve
    curve$model <- model
    curve$model_role <- unname(MODEL_ROLES[[model]])
    curve$method <- "cumulative_dynamic_ipcw_at_60_months"
    qc <- data.frame(
      model = model,
      model_role = unname(MODEL_ROLES[[model]]),
      exact_auc_60_ipcw = value$exact_auc,
      plotted_grid_auc = value$plotted_grid_auc,
      absolute_auc_difference = value$absolute_auc_difference,
      fixed_fpr_grid_step = min(diff(fpr_grid)),
      plotted_point_count = nrow(curve),
      thresholds_written = FALSE,
      participant_predictions_written = FALSE,
      stringsAsFactors = FALSE
    )
    list(curve = curve, qc = qc)
  })
  curve <- do.call(rbind, lapply(results, `[[`, "curve"))
  qc <- do.call(rbind, lapply(results, `[[`, "qc"))
  rownames(curve) <- NULL
  rownames(qc) <- NULL
  curve <- curve[c(
    "model", "model_role", "method", "point_order",
    "false_positive_rate", "true_positive_rate"
  )]
  if (any(qc$absolute_auc_difference > 0.005 + 1e-10)) {
    stop(
      "Privacy-safe ROC grid does not reproduce exact IPCW AUC within 0.005.",
      call. = FALSE
    )
  }
  list(curve = curve, qc = qc)
}

weighted_dynamic_pr <- function(
    risk, context, recall_grid = seq(0, 1, by = 0.005)) {
  if (length(risk) != context$n || any(!is.finite(risk)) ||
      any(risk < 0 | risk > 1)) {
    stop("Invalid frozen-model risks for IPCW precision-recall.", call. = FALSE)
  }
  if (length(recall_grid) < 2L || any(!is.finite(recall_grid)) ||
      any(recall_grid < 0 | recall_grid > 1) ||
      is.unsorted(recall_grid, strictly = TRUE) ||
      recall_grid[1] != 0 || tail(recall_grid, 1L) != 1) {
    stop("The privacy-safe PR recall grid must increase from 0 to 1.",
         call. = FALSE)
  }
  total_case <- sum(context$case_weight)
  total_control <- sum(context$control_weight)
  if (!is.finite(total_case) || !is.finite(total_control) ||
      total_case <= 0 || total_control <= 0) {
    stop("IPCW PR is not estimable because cases or controls are absent.",
         call. = FALSE)
  }

  grouped <- stats::aggregate(
    cbind(
      case_weight = context$case_weight,
      control_weight = context$control_weight
    ),
    by = list(score = risk), FUN = sum
  )
  grouped <- grouped[order(grouped$score, decreasing = TRUE), , drop = FALSE]
  cumulative_case <- cumsum(grouped$case_weight)
  cumulative_control <- cumsum(grouped$control_weight)
  raw_recall <- c(0, cumulative_case / total_case)
  raw_precision <- c(
    1, cumulative_case / pmax(cumulative_case + cumulative_control,
                              .Machine$double.eps)
  )
  raw_recall <- pmin(pmax(raw_recall, 0), 1)
  raw_precision <- pmin(pmax(raw_precision, 0), 1)
  exact_average_precision <- ipcw_average_precision(risk, context)
  no_skill_precision <- total_case / (total_case + total_control)
  grid_precision <- vapply(recall_grid, function(target) {
    if (target <= 0) return(1)
    index <- which(raw_recall >= target)[1L]
    if (is.na(index)) tail(raw_precision, 1L) else raw_precision[index]
  }, numeric(1))
  grid_precision <- pmin(pmax(grid_precision, 0), 1)
  plotted_average_precision <- sum(diff(recall_grid) * grid_precision[-1L])
  curve <- data.frame(
    point_order = seq_len(length(recall_grid) + 1L),
    recall = c(recall_grid, 1),
    precision = c(grid_precision, no_skill_precision),
    no_skill_precision = no_skill_precision,
    stringsAsFactors = FALSE
  )
  list(
    curve = curve,
    exact_average_precision = exact_average_precision,
    plotted_grid_average_precision = plotted_average_precision,
    absolute_average_precision_difference = abs(
      exact_average_precision - plotted_average_precision
    ),
    no_skill_precision = no_skill_precision
  )
}

ipcw_average_precision <- function(risk, context) {
  if (length(risk) != context$n || any(!is.finite(risk)) ||
      any(risk < 0 | risk > 1)) {
    stop("Invalid frozen-model risks for IPCW average precision.",
         call. = FALSE)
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

make_ipcw_pr_curves <- function(
    time, event, risks, recall_grid = seq(0, 1, by = 0.005)) {
  if (!identical(names(risks), names(MODEL_ROLES))) {
    stop("PR risk-list schema does not match the frozen models.", call. = FALSE)
  }
  context <- build_ipcw_context(
    time, event, base_weight = NULL, horizon = HORIZON_MONTHS
  )
  results <- lapply(names(risks), function(model) {
    value <- weighted_dynamic_pr(risks[[model]], context, recall_grid)
    curve <- value$curve
    curve$model <- model
    curve$model_role <- unname(MODEL_ROLES[[model]])
    curve$method <- "cumulative_dynamic_ipcw_average_precision_at_60_months"
    qc <- data.frame(
      model = model,
      model_role = unname(MODEL_ROLES[[model]]),
      exact_average_precision_60_ipcw = value$exact_average_precision,
      plotted_grid_average_precision = value$plotted_grid_average_precision,
      absolute_average_precision_difference =
        value$absolute_average_precision_difference,
      no_skill_precision = value$no_skill_precision,
      fixed_recall_grid_step = min(diff(recall_grid)),
      plotted_point_count = nrow(curve),
      thresholds_written = FALSE,
      participant_predictions_written = FALSE,
      stringsAsFactors = FALSE
    )
    list(curve = curve, qc = qc)
  })
  curve <- do.call(rbind, lapply(results, `[[`, "curve"))
  qc <- do.call(rbind, lapply(results, `[[`, "qc"))
  rownames(curve) <- rownames(qc) <- NULL
  curve <- curve[c(
    "model", "model_role", "method", "point_order", "recall",
    "precision", "no_skill_precision"
  )]
  if (any(qc$absolute_average_precision_difference > 0.01 + 1e-10)) {
    stop(
      "Privacy-safe PR grid does not reproduce exact IPCW average precision within 0.01.",
      call. = FALSE
    )
  }
  list(curve = curve, qc = qc)
}

ipcw_brier_60 <- function(risk, context) {
  survival_probability <- 1 - risk
  contribution <- numeric(context$n)
  contribution[context$case] <- (
    context$case_weight[context$case] *
      survival_probability[context$case]^2
  )
  contribution[context$control] <- (
    context$control_weight[context$control] *
      risk[context$control]^2
  )
  unname(sum(contribution) / context$denominator)
}

km_risk_at_60 <- function(time, event, weight = NULL, horizon = 60) {
  if (is.null(weight)) weight <- rep(1, length(time))
  adapted_time <- time
  adapted_time[event == 0L & time >= horizon] <- horizon + 1e-8
  fit <- survival::survfit(
    survival::Surv(adapted_time, event) ~ 1,
    weights = weight,
    conf.type = "log-log"
  )
  summary_value <- summary(fit, times = horizon, extend = TRUE)
  if (length(summary_value$surv) == 0L) {
    return(c(risk = 0, lower = 0, upper = 0))
  }
  c(
    risk = 1 - unname(summary_value$surv[1]),
    lower = 1 - unname(summary_value$upper[1]),
    upper = 1 - unname(summary_value$lower[1])
  )
}

harrell_concordance <- function(time, event, risk, weight = NULL) {
  if (is.null(weight)) weight <- rep(1, length(time))
  data <- data.frame(time = time, event = event, risk = risk)
  fit <- tryCatch(
    survival::concordance(
      survival::Surv(time, event) ~ risk,
      data = data,
      weights = weight,
      reverse = TRUE,
      timewt = "n"
    ),
    error = function(e) NULL
  )
  if (is.null(fit)) NA_real_ else unname(fit$concordance)
}

calibration_intercept_cloglog <- function(
    risk, observed_risk, weight = NULL, epsilon = 1e-6) {
  if (is.null(weight)) weight <- rep(1, length(risk))
  if (!is.finite(observed_risk) || observed_risk <= 0 ||
      observed_risk >= 1) {
    return(NA_real_)
  }
  bounded <- pmin(pmax(risk, epsilon), 1 - epsilon)
  cumulative_hazard <- -log1p(-bounded)
  objective <- function(intercept) {
    calibrated <- 1 - exp(-exp(intercept) * cumulative_hazard)
    stats::weighted.mean(calibrated, weight) - observed_risk
  }
  lower <- objective(-20)
  upper <- objective(20)
  if (!is.finite(lower) || !is.finite(upper) || lower * upper > 0) {
    return(NA_real_)
  }
  tryCatch(
    unname(stats::uniroot(objective, c(-20, 20), tol = 1e-10)$root),
    error = function(e) NA_real_
  )
}

calibration_slope_cox <- function(
    time, event, risk, weight = NULL, epsilon = 1e-6) {
  if (is.null(weight)) weight <- rep(1, length(time))
  bounded <- pmin(pmax(risk, epsilon), 1 - epsilon)
  cloglog_score <- log(-log1p(-bounded))
  if (!all(is.finite(cloglog_score)) ||
      stats::sd(cloglog_score) <= sqrt(.Machine$double.eps)) {
    return(NA_real_)
  }
  fit <- tryCatch(
    suppressWarnings(survival::coxph(
      survival::Surv(time, event) ~ cloglog_score,
      weights = weight,
      ties = "breslow",
      robust = FALSE,
      model = FALSE,
      x = FALSE,
      y = FALSE
    )),
    error = function(e) NULL
  )
  if (is.null(fit) || length(stats::coef(fit)) != 1L ||
      !is.finite(stats::coef(fit)[1])) {
    NA_real_
  } else {
    unname(stats::coef(fit)[1])
  }
}

evaluate_model_point <- function(time, event, risk, weight = NULL) {
  if (is.null(weight)) weight <- rep(1, length(time))
  context <- build_ipcw_context(time, event, weight, HORIZON_MONTHS)
  observed <- km_risk_at_60(time, event, weight, HORIZON_MONTHS)["risk"]
  predicted <- stats::weighted.mean(risk, weight)
  c(
    harrell_c = harrell_concordance(time, event, risk, weight),
    auc_60_ipcw = weighted_dynamic_auc(risk, context),
    average_precision_60_ipcw = ipcw_average_precision(risk, context),
    brier_60_ipcw = ipcw_brier_60(risk, context),
    observed_risk_60_km = observed,
    mean_predicted_risk_60 = predicted,
    calibration_in_large_difference = observed - predicted,
    observed_expected_ratio = if (predicted > 0) observed / predicted else NA_real_,
    calibration_intercept_cloglog = calibration_intercept_cloglog(
      risk, observed, weight
    ),
    calibration_slope_cox = calibration_slope_cox(
      time, event, risk, weight
    )
  )
}

evaluate_models_point <- function(
    time, event, risks, weight = NULL, analysis_label) {
  rows <- lapply(names(risks), function(model) {
    values <- evaluate_model_point(time, event, risks[[model]], weight)
    data.frame(
      analysis = analysis_label,
      model = model,
      model_role = unname(MODEL_ROLES[model]),
      metric = names(values),
      estimate = as.numeric(values),
      n = length(time),
      events = sum(event == 1L),
      weighted = !is.null(weight),
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

bootstrap_primary_metrics <- function(
    time, event, risks, reps, seed, log_message = NULL) {
  point <- evaluate_models_point(
    time, event, risks, NULL, "PRIMARY_UNWEIGHTED_MIDPOINT"
  )
  point$ci_lower <- NA_real_
  point$ci_upper <- NA_real_
  point$bootstrap_reps_requested <- reps
  point$bootstrap_reps_successful <- 0L
  if (reps == 0L) return(point)

  set.seed(seed)
  n <- length(time)
  metric_names <- unique(point$metric)
  storage <- array(
    NA_real_,
    dim = c(reps, length(risks), length(metric_names)),
    dimnames = list(NULL, names(risks), metric_names)
  )
  for (replicate_id in seq_len(reps)) {
    index <- sample.int(n, n, replace = TRUE)
    for (model in names(risks)) {
      values <- tryCatch(
        evaluate_model_point(
          time[index], event[index], risks[[model]][index], NULL
        ),
        error = function(e) rep(NA_real_, length(metric_names))
      )
      storage[replicate_id, model, names(values)] <- values
    }
    if (!is.null(log_message) &&
        (replicate_id %% 50L == 0L || replicate_id == reps)) {
      log_message("Bootstrap progress: ", replicate_id, "/", reps)
    }
  }

  for (row in seq_len(nrow(point))) {
    values <- storage[, point$model[row], point$metric[row]]
    values <- values[is.finite(values)]
    point$bootstrap_reps_successful[row] <- length(values)
    if (length(values) >= max(50L, floor(0.8 * reps))) {
      point$ci_lower[row] <- unname(stats::quantile(
        values, 0.025, names = FALSE, type = 6
      ))
      point$ci_upper[row] <- unname(stats::quantile(
        values, 0.975, names = FALSE, type = 6
      ))
    }
  }
  point
}

prediction_qc <- function(risks) {
  do.call(rbind, lapply(names(risks), function(model) {
    x <- risks[[model]]
    frequency <- table(x)
    unique_n <- length(unique(x))
    tie_fraction <- max(frequency) / length(x)
    risk_sd <- stats::sd(x)
    risk_range <- max(x) - min(x)
    quantiles <- stats::quantile(
      x, c(0, 0.01, 0.05, 0.25, 0.5, 0.75, 0.95, 0.99, 1),
      names = FALSE, type = 7
    )
    data.frame(
      model = model,
      model_role = unname(MODEL_ROLES[model]),
      n = length(x),
      finite_n = sum(is.finite(x)),
      mean = mean(x),
      sd = risk_sd,
      q0 = quantiles[1],
      q01 = quantiles[2],
      q05 = quantiles[3],
      q25 = quantiles[4],
      q50 = quantiles[5],
      q75 = quantiles[6],
      q95 = quantiles[7],
      q99 = quantiles[8],
      q100 = quantiles[9],
      risk_range = risk_range,
      n_unique = unique_n,
      largest_exact_tie_fraction = tie_fraction,
      n_exact_zero = sum(x == 0),
      n_exact_one = sum(x == 1),
      qc_flag = if (
        model == "xgb_cox_exploratory" && (
          any(!is.finite(x)) ||
          unique_n < XGB_EXTERNAL_MIN_UNIQUE ||
          tie_fraction > XGB_EXTERNAL_MAX_TIE_FRACTION ||
          !is.finite(risk_sd) || risk_sd <= XGB_EXTERNAL_MIN_SD ||
          !is.finite(risk_range) || risk_range <= XGB_EXTERNAL_MIN_RANGE
        )
      ) {
        "FAILED_XGB_NORMALIZED_EXTERNAL_NONDEGENERACY_GATE"
      } else {
        "PASS"
      },
      stringsAsFactors = FALSE
    )
  }))
}

make_calibration_groups <- function(time, event, risks, groups = 10L) {
  rows <- list()
  counter <- 0L
  for (model in names(risks)) {
    risk <- risks[[model]]
    breaks <- unique(stats::quantile(
      risk, probs = seq(0, 1, length.out = groups + 1L),
      names = FALSE, type = 7
    ))
    if (length(breaks) < 2L) {
      group <- rep(1L, length(risk))
    } else {
      breaks[1] <- -Inf
      breaks[length(breaks)] <- Inf
      group <- cut(
        risk, breaks = breaks, include.lowest = TRUE,
        labels = FALSE, right = TRUE
      )
    }
    for (current_group in sort(unique(group))) {
      mask <- group == current_group
      km <- km_risk_at_60(time[mask], event[mask], NULL, HORIZON_MONTHS)
      counter <- counter + 1L
      rows[[counter]] <- data.frame(
        model = model,
        model_role = unname(MODEL_ROLES[model]),
        calibration_group = current_group,
        actual_group_count = length(unique(group)),
        n = sum(mask),
        events = sum(event[mask] == 1L),
        mean_predicted_risk = mean(risk[mask]),
        min_predicted_risk = min(risk[mask]),
        max_predicted_risk = max(risk[mask]),
        observed_risk_km = km["risk"],
        observed_risk_lower = km["lower"],
        observed_risk_upper = km["upper"],
        stringsAsFactors = FALSE
      )
    }
  }
  do.call(rbind, rows)
}

make_dca_curve <- function(
    time, event, risks, thresholds = seq(0.01, 0.30, 0.01)) {
  context <- build_ipcw_context(time, event, NULL, HORIZON_MONTHS)
  rows <- list()
  counter <- 0L
  event_risk <- sum(context$case_weight) / context$denominator
  for (threshold in thresholds) {
    odds <- threshold / (1 - threshold)
    counter <- counter + 1L
    rows[[counter]] <- data.frame(
      model = "treat_none",
      model_role = "Treat none",
      threshold = threshold,
      net_benefit = 0,
      stringsAsFactors = FALSE
    )
    counter <- counter + 1L
    rows[[counter]] <- data.frame(
      model = "treat_all",
      model_role = "Treat all",
      threshold = threshold,
      net_benefit = event_risk - (1 - event_risk) * odds,
      stringsAsFactors = FALSE
    )
    for (model in names(risks)) {
      positive <- risks[[model]] >= threshold
      true_positive <- sum(context$case_weight[positive])
      false_positive <- sum(context$control_weight[positive])
      counter <- counter + 1L
      rows[[counter]] <- data.frame(
        model = model,
        model_role = unname(MODEL_ROLES[model]),
        threshold = threshold,
        net_benefit = (
          true_positive - false_positive * odds
        ) / context$denominator,
        stringsAsFactors = FALSE
      )
    }
  }
  do.call(rbind, rows)
}

make_rsf_km_curve <- function(time, event, rsf_risk) {
  breaks <- unique(stats::quantile(
    rsf_risk, c(0, 1 / 3, 2 / 3, 1), names = FALSE, type = 7
  ))
  if (length(breaks) < 4L) {
    group <- cut(
      rank(rsf_risk, ties.method = "average"),
      breaks = c(-Inf, length(rsf_risk) / 3, 2 * length(rsf_risk) / 3, Inf),
      labels = c("Low", "Intermediate", "High")
    )
  } else {
    breaks[1] <- -Inf
    breaks[length(breaks)] <- Inf
    group <- cut(
      rsf_risk, breaks = breaks,
      labels = c("Low", "Intermediate", "High"),
      include.lowest = TRUE
    )
  }
  adapted_time <- time
  adapted_time[event == 0L & time >= HORIZON_MONTHS] <-
    HORIZON_MONTHS + 1e-8
  fit <- survival::survfit(
    survival::Surv(adapted_time, event) ~ group
  )
  grid <- seq(0, HORIZON_MONTHS, by = 3)
  values <- summary(fit, times = grid, extend = TRUE)
  data.frame(
    risk_group = sub("^group=", "", as.character(values$strata)),
    time_months = values$time,
    survival = values$surv,
    lower = values$lower,
    upper = values$upper,
    n_risk = values$n.risk,
    stringsAsFactors = FALSE
  )
}

# -----------------------------------------------------------------------------
# Aggregate-only figures
# -----------------------------------------------------------------------------

model_display_order <- unname(MODEL_ROLES)

# Match the locked NHANES publication palette exactly.
model_palette <- c(
  "Primary RSF" = "#009E73",
  "Secondary linear Cox" = "#0072B2",
  "Supportive spline Cox" = "#D55E00",
  "Exploratory XGBoost-Cox" = "#CC79A7",
  "Treat all" = "#666666",
  "Treat none" = "#000000"
)

model_linetypes <- c(
  "Primary RSF" = "solid",
  "Secondary linear Cox" = "solid",
  "Supportive spline Cox" = "solid",
  "Exploratory XGBoost-Cox" = "22",
  "Treat all" = "dashed",
  "Treat none" = "dotted"
)

model_shapes <- c(
  "Primary RSF" = 15,
  "Secondary linear Cox" = 16,
  "Supportive spline Cox" = 17,
  "Exploratory XGBoost-Cox" = 18
)

model_legend_names <- c(
  "Primary RSF" = "RSF",
  "Secondary linear Cox" = "Cox Linear",
  "Supportive spline Cox" = "Cox Spline",
  "Exploratory XGBoost-Cox" = "XGB-Cox (exploratory)",
  "Treat all" = "Treat all",
  "Treat none" = "Treat none"
)

roc_legend_names <- c(
  "Primary RSF" = "RSF",
  "Secondary linear Cox" = "Cox Linear",
  "Supportive spline Cox" = "Cox Spline",
  "Exploratory XGBoost-Cox" = "XGB-Cox"
)

PUBLICATION_FONT <- if (.Platform$OS.type == "windows") "Arial" else "sans"

theme_publication <- function(base_size = 11) {
  ggplot2::theme_classic(
    base_size = base_size, base_family = PUBLICATION_FONT
  ) +
    ggplot2::theme(
      text = ggplot2::element_text(
        family = PUBLICATION_FONT, colour = "black"
      ),
      axis.title = ggplot2::element_text(face = "bold"),
      axis.text = ggplot2::element_text(colour = "black"),
      legend.title = ggplot2::element_text(face = "bold"),
      legend.background = ggplot2::element_rect(
        fill = "white", colour = "grey80", linewidth = 0.3
      ),
      plot.title = ggplot2::element_text(
        face = "bold", hjust = 0.5, size = base_size + 1
      ),
      plot.subtitle = ggplot2::element_text(
        hjust = 0.5, colour = "grey25", size = base_size - 1
      ),
      plot.background = ggplot2::element_rect(fill = "white", colour = NA),
      panel.background = ggplot2::element_rect(fill = "white", colour = NA),
      plot.margin = ggplot2::margin(9, 11, 9, 9)
    )
}

save_plot_pair <- function(plot, figure_dir, stem, width, height) {
  dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
  pdf_path <- file.path(figure_dir, paste0(stem, ".pdf"))
  tiff_path <- file.path(figure_dir, paste0(stem, ".tiff"))
  temporary_base <- tempfile(pattern = paste0("ft02xp_", stem, "_"))
  temporary_pdf <- paste0(temporary_base, ".pdf")
  temporary_tiff <- paste0(temporary_base, ".tiff")
  on.exit(unlink(c(temporary_pdf, temporary_tiff), force = TRUE), add = TRUE)
  pdf_device <- if (isTRUE(capabilities("cairo"))) {
    grDevices::cairo_pdf
  } else {
    grDevices::pdf
  }
  ggplot2::ggsave(
    filename = temporary_pdf, plot = plot,
    device = pdf_device,
    width = width, height = height, units = "in"
  )
  tiff_arguments <- list(
    filename = temporary_tiff, plot = plot,
    device = grDevices::tiff,
    width = width, height = height, units = "in",
    dpi = 600, compression = "lzw"
  )
  if (isTRUE(capabilities("cairo"))) {
    tiff_arguments$type <- "cairo"
  }
  do.call(ggplot2::ggsave, tiff_arguments)
  if (!file.copy(temporary_pdf, pdf_path, overwrite = TRUE) ||
      !file.copy(temporary_tiff, tiff_path, overwrite = TRUE)) {
    stop("Failed to copy completed figure exports into the run directory.",
         call. = FALSE)
  }
  c(pdf_path, tiff_path)
}

plot_ipcw_roc <- function(roc_curve, metrics, compact_legend = FALSE) {
  auc_metrics <- metrics[
    metrics$metric == "auc_60_ipcw" &
      metrics$model_role %in% model_display_order,
    , drop = FALSE
  ]
  auc_metrics <- auc_metrics[match(
    model_display_order, auc_metrics$model_role
  ), , drop = FALSE]
  if (nrow(auc_metrics) != length(model_display_order) ||
      anyNA(auc_metrics$estimate)) {
    stop("The ROC legend requires one IPCW AUC per frozen model.", call. = FALSE)
  }
  auc_labels <- vapply(seq_len(nrow(auc_metrics)), function(index) {
    current <- auc_metrics[index, , drop = FALSE]
    if (isTRUE(compact_legend)) {
      sprintf(
        "%s %.3f",
        unname(roc_legend_names[[current$model_role]]), current$estimate
      )
    } else if (is.finite(current$ci_lower) && is.finite(current$ci_upper)) {
      sprintf(
        "%s: %.3f (%.3f-%.3f)",
        unname(roc_legend_names[[current$model_role]]), current$estimate,
        current$ci_lower, current$ci_upper
      )
    } else {
      sprintf(
        "%s: %.3f",
        unname(roc_legend_names[[current$model_role]]), current$estimate
      )
    }
  }, character(1))
  legend_title <- if (isTRUE(compact_legend)) "AUC" else "AUC (95% CI)"
  names(auc_labels) <- auc_metrics$model_role
  roc_curve$model_role <- factor(
    roc_curve$model_role, levels = model_display_order
  )
  roc_curve <- roc_curve[order(
    roc_curve$model_role, roc_curve$point_order
  ), , drop = FALSE]

  ggplot2::ggplot(
    roc_curve,
    ggplot2::aes(
      x = false_positive_rate, y = true_positive_rate,
      colour = model_role, linetype = model_role,
      group = model_role
    )
  ) +
    ggplot2::geom_abline(
      intercept = 0, slope = 1, linetype = "dashed", colour = "grey55"
    ) +
    ggplot2::geom_path(linewidth = 0.9, lineend = "round") +
    ggplot2::scale_colour_manual(
      values = model_palette,
      breaks = model_display_order,
      labels = auc_labels,
      drop = FALSE
    ) +
    ggplot2::scale_linetype_manual(
      values = model_linetypes,
      breaks = model_display_order,
      labels = auc_labels,
      drop = FALSE
    ) +
    ggplot2::scale_x_continuous(
      breaks = seq(0, 1, by = 0.2), limits = c(0, 1), expand = c(0, 0)
    ) +
    ggplot2::scale_y_continuous(
      breaks = seq(0, 1, by = 0.2), limits = c(0, 1), expand = c(0, 0)
    ) +
    ggplot2::coord_equal() +
    ggplot2::labs(
      title = "60-month time-dependent ROC in HRS",
      subtitle = "Cumulative/dynamic IPCW ROC; XGB-Cox exploratory",
      x = "1 - Specificity (false-positive rate)",
      y = "Sensitivity (true-positive rate)",
      colour = legend_title,
      linetype = legend_title
    ) +
    theme_publication(base_size = 11) +
    ggplot2::theme(
      legend.position = "bottom",
      legend.text = ggplot2::element_text(size = 8),
      legend.box = "vertical"
    ) +
    ggplot2::guides(
      colour = ggplot2::guide_legend(
        ncol = 2, byrow = TRUE, title.position = "top", title.hjust = 0
      ),
      linetype = ggplot2::guide_legend(
        ncol = 2, byrow = TRUE, title.position = "top", title.hjust = 0
      )
    )
}

plot_ipcw_pr <- function(pr_curve, metrics, compact_legend = FALSE) {
  ap_metrics <- metrics[
    metrics$metric == "average_precision_60_ipcw", , drop = FALSE
  ]
  ap_metrics <- ap_metrics[
    match(model_display_order, ap_metrics$model_role), , drop = FALSE
  ]
  if (nrow(ap_metrics) != length(model_display_order) ||
      any(!is.finite(ap_metrics$estimate))) {
    stop("Missing external IPCW average-precision metrics.", call. = FALSE)
  }
  ap_labels <- vapply(seq_len(nrow(ap_metrics)), function(index) {
    current <- ap_metrics[index, , drop = FALSE]
    if (isTRUE(compact_legend)) {
      sprintf(
        "%s: %.3f", unname(roc_legend_names[[current$model_role]]),
        current$estimate
      )
    } else if (is.finite(current$ci_lower) && is.finite(current$ci_upper)) {
      sprintf(
        "%s: %.3f (%.3f-%.3f)",
        unname(roc_legend_names[[current$model_role]]), current$estimate,
        current$ci_lower, current$ci_upper
      )
    } else {
      sprintf(
        "%s: %.3f", unname(roc_legend_names[[current$model_role]]),
        current$estimate
      )
    }
  }, character(1))
  names(ap_labels) <- ap_metrics$model_role
  baseline <- unique(pr_curve$no_skill_precision)
  if (length(baseline) != 1L || !is.finite(baseline)) {
    stop("External IPCW PR no-skill baseline is inconsistent.", call. = FALSE)
  }
  pr_curve$model_role <- factor(
    pr_curve$model_role, levels = model_display_order
  )
  pr_curve <- pr_curve[order(
    pr_curve$model_role, pr_curve$point_order
  ), , drop = FALSE]
  legend_title <- if (isTRUE(compact_legend)) "AP" else "Average precision (95% CI)"
  ggplot2::ggplot(
    pr_curve,
    ggplot2::aes(
      x = recall, y = precision, colour = model_role,
      linetype = model_role, group = model_role
    )
  ) +
    ggplot2::geom_hline(
      yintercept = baseline, linetype = 3, colour = "grey55", linewidth = 0.55
    ) +
    ggplot2::geom_path(linewidth = 0.9) +
    ggplot2::scale_colour_manual(
      values = model_palette, labels = ap_labels, drop = FALSE
    ) +
    ggplot2::scale_linetype_manual(
      values = model_linetypes, labels = ap_labels, drop = FALSE
    ) +
    ggplot2::scale_x_continuous(
      breaks = seq(0, 1, by = 0.2), limits = c(0, 1), expand = c(0, 0)
    ) +
    ggplot2::scale_y_continuous(
      breaks = seq(0, 1, by = 0.2), limits = c(0, 1), expand = c(0, 0)
    ) +
    ggplot2::coord_equal() +
    ggplot2::labs(
      title = "60-month precision-recall in HRS",
      subtitle = paste0(
        "Cumulative/dynamic IPCW estimates; dotted line = event-rate baseline"
      ),
      x = "Recall (sensitivity)",
      y = "Precision (positive predictive value)",
      colour = legend_title,
      linetype = legend_title
    ) +
    theme_publication(base_size = 11) +
    ggplot2::theme(
      legend.position = "bottom",
      legend.text = ggplot2::element_text(size = 8),
      legend.box = "vertical"
    ) +
    ggplot2::guides(
      colour = ggplot2::guide_legend(
        ncol = 2, byrow = TRUE, title.position = "top", title.hjust = 0
      ),
      linetype = ggplot2::guide_legend(
        ncol = 2, byrow = TRUE, title.position = "top", title.hjust = 0
      )
    )
}

plot_discrimination <- function(metrics) {
  display <- metrics[
    metrics$metric %in% c("harrell_c", "auc_60_ipcw"),
    , drop = FALSE
  ]
  display$model_role <- factor(
    display$model_role, levels = rev(model_display_order)
  )
  display$metric_label <- factor(
    display$metric,
    levels = c("harrell_c", "auc_60_ipcw"),
    labels = c("Harrell C-index", "60-month IPCW AUC")
  )
  ggplot2::ggplot(
    display,
    ggplot2::aes(
      x = estimate, y = model_role, colour = model_role
    )
  ) +
    ggplot2::geom_vline(
      xintercept = 0.5, linetype = 2, colour = "grey60"
    ) +
    ggplot2::geom_errorbar(
      ggplot2::aes(xmin = ci_lower, xmax = ci_upper),
      width = 0.15, linewidth = 0.55, na.rm = TRUE,
      orientation = "y"
    ) +
    ggplot2::geom_point(size = 2.4) +
    ggplot2::facet_wrap(~ metric_label, ncol = 1) +
    ggplot2::scale_colour_manual(values = model_palette, drop = FALSE) +
    ggplot2::coord_cartesian(xlim = c(0.4, 1)) +
    ggplot2::labs(
      title = "External discrimination in HRS",
      subtitle = "Frozen NHANES models; primary unweighted midpoint analysis",
      x = "Estimate (95% participant-bootstrap CI)", y = NULL
    ) +
    theme_publication(base_size = 11) +
    ggplot2::theme(
      legend.position = "none",
      strip.background = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(
        family = PUBLICATION_FONT, face = "bold"
      ),
      panel.spacing.y = grid::unit(0.8, "lines")
    )
}

plot_calibration <- function(calibration_groups) {
  calibration_groups$model_role <- factor(
    calibration_groups$model_role, levels = model_display_order
  )
  ggplot2::ggplot(
    calibration_groups,
    ggplot2::aes(
      x = mean_predicted_risk, y = observed_risk_km,
      colour = model_role
    )
  ) +
    ggplot2::geom_abline(
      intercept = 0, slope = 1, linetype = 2, colour = "grey45"
    ) +
    ggplot2::geom_errorbar(
      ggplot2::aes(
        ymin = observed_risk_lower, ymax = observed_risk_upper
      ),
      width = 0, linewidth = 0.45
    ) +
    ggplot2::geom_line(linewidth = 0.55) +
    ggplot2::geom_point(
      ggplot2::aes(shape = model_role), size = 2.1
    ) +
    ggplot2::facet_wrap(
      ~ model_role, scales = "fixed", ncol = 2,
      labeller = ggplot2::as_labeller(model_legend_names)
    ) +
    ggplot2::scale_colour_manual(values = model_palette, drop = FALSE) +
    ggplot2::scale_shape_manual(values = model_shapes, drop = FALSE) +
    ggplot2::scale_x_continuous(
      breaks = seq(0, 1, by = 0.2), limits = c(0, 1)
    ) +
    ggplot2::scale_y_continuous(
      breaks = seq(0, 1, by = 0.2), limits = c(0, 1)
    ) +
    ggplot2::coord_equal() +
    ggplot2::labs(
      title = "60-month calibration in HRS",
      subtitle = paste0(
        "Grouped Kaplan-Meier estimates; group count may be below 10 ",
        "when predictions tie"
      ),
      x = "Mean frozen-model predicted risk",
      y = "Observed Kaplan-Meier risk"
    ) +
    theme_publication(base_size = 11) +
    ggplot2::theme(
      legend.position = "none",
      strip.background = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(
        family = PUBLICATION_FONT, face = "bold", size = 9
      )
    )
}

plot_dca <- function(dca) {
  dca$model_role <- factor(
    dca$model_role,
    levels = c(model_display_order, "Treat all", "Treat none")
  )
  ggplot2::ggplot(
    dca,
    ggplot2::aes(
      x = threshold, y = net_benefit,
      colour = model_role, linetype = model_role
    )
  ) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey65") +
    ggplot2::geom_line(linewidth = 0.75, na.rm = TRUE) +
    ggplot2::scale_colour_manual(
      values = model_palette, labels = model_legend_names, drop = FALSE
    ) +
    ggplot2::scale_linetype_manual(
      values = model_linetypes, labels = model_legend_names, drop = FALSE
    ) +
    ggplot2::labs(
      title = "Decision-curve analysis at 60 months",
      subtitle = "IPCW estimates; thresholds prespecified from 0.01 to 0.30",
      x = "Risk threshold", y = "Net benefit",
      colour = NULL, linetype = NULL
    ) +
    theme_publication(base_size = 11) +
    ggplot2::theme(
      legend.position = "bottom",
      legend.text = ggplot2::element_text(size = 8)
    )
}

plot_rsf_km <- function(km_curve) {
  km_curve$risk_group <- factor(
    km_curve$risk_group,
    levels = c("Low", "Intermediate", "High")
  )
  ggplot2::ggplot(
    km_curve,
    ggplot2::aes(
      x = time_months, y = survival,
      colour = risk_group, fill = risk_group
    )
  ) +
    ggplot2::geom_ribbon(
      ggplot2::aes(ymin = lower, ymax = upper),
      alpha = 0.12, colour = NA
    ) +
    ggplot2::geom_step(linewidth = 0.8) +
    ggplot2::scale_colour_manual(
      values = c(
        "Low" = "#009E73", "Intermediate" = "#E69F00",
        "High" = "#D55E00"
      )
    ) +
    ggplot2::scale_fill_manual(
      values = c(
        "Low" = "#009E73", "Intermediate" = "#E69F00",
        "High" = "#D55E00"
      )
    ) +
    ggplot2::scale_x_continuous(breaks = seq(0, 60, 12)) +
    ggplot2::coord_cartesian(xlim = c(0, 60), ylim = c(0, 1)) +
    ggplot2::labs(
      title = "Observed survival by frozen RSF risk tertile",
      subtitle = "HRS primary external-validation cohort",
      x = "Months from VBS collection", y = "Kaplan-Meier survival",
      colour = "RSF risk", fill = "RSF risk"
    ) +
    theme_publication(base_size = 11) +
    ggplot2::theme(legend.position = "bottom")
}

compose_external_validation_figure <- function(
    roc_plot, pr_plot, calibration_plot, dca_plot, km_plot
) {
  roc_panel <- roc_plot +
    ggplot2::guides(
      colour = ggplot2::guide_legend(
        ncol = 1, byrow = TRUE, title.position = "top", title.hjust = 0
      ),
      linetype = ggplot2::guide_legend(
        ncol = 1, byrow = TRUE, title.position = "top", title.hjust = 0
      )
    ) +
    ggplot2::theme(
      legend.text = ggplot2::element_text(size = 7.2),
      legend.key.width = grid::unit(0.9, "cm")
    )
  pr_panel <- pr_plot +
    ggplot2::guides(
      colour = ggplot2::guide_legend(
        ncol = 1, byrow = TRUE, title.position = "top", title.hjust = 0
      ),
      linetype = ggplot2::guide_legend(
        ncol = 1, byrow = TRUE, title.position = "top", title.hjust = 0
      )
    ) +
    ggplot2::theme(
      legend.text = ggplot2::element_text(size = 7.2),
      legend.key.width = grid::unit(0.9, "cm")
    )
  patchwork::wrap_plots(
    roc_panel, pr_panel, calibration_plot, dca_plot, km_plot,
    ncol = 2, widths = c(1, 1), heights = c(1, 1, 1),
    guides = "keep"
  ) +
    patchwork::plot_annotation(tag_levels = "A") &
    ggplot2::theme(
      plot.tag = ggplot2::element_text(
        family = PUBLICATION_FONT, face = "bold", size = 16,
        colour = "black"
      )
    )
}

# -----------------------------------------------------------------------------
# FT-02 orchestration
# -----------------------------------------------------------------------------

subset_risks <- function(risks, index) {
  output <- lapply(risks, function(x) x[index])
  if (!identical(names(output), names(MODEL_ROLES))) {
    stop("Risk-list schema changed during subsetting.", call. = FALSE)
  }
  output
}

make_output_inventory <- function(run_dir) {
  files <- list.files(
    run_dir, recursive = TRUE, full.names = TRUE, all.files = FALSE
  )
  files <- files[file.info(files)$isdir %in% FALSE]
  files <- files[basename(files) != "02_output_manifest.csv"]
  relative <- substring(
    normalizePath(files, winslash = "/", mustWork = TRUE),
    nchar(normalizePath(run_dir, winslash = "/", mustWork = TRUE)) + 2L
  )
  data.frame(
    file = relative,
    bytes = as.numeric(file.info(files)$size),
    md5 = tolower(unname(tools::md5sum(files))),
    aggregate_or_nondata_only = TRUE,
    stringsAsFactors = FALSE
  )
}

run_ft02 <- function(config = CONFIG) {
  check_packages()
  validate_output_boundary(config)
  run_dir <- make_unique_run_dir(config$output_root)
  figure_dir <- file.path(run_dir, "figures")
  if (!dir.create(figure_dir, recursive = FALSE, showWarnings = FALSE)) {
    stop("Could not create the FT-02 figure directory.", call. = FALSE)
  }
  log_message <- new_logger(file.path(run_dir, "02_run_log.txt"))
  write_status(run_dir, "RUNNING", "FT-02X external validation is running.")

  tryCatch({
    log_message("Starting ", FT02_VERSION, ".")
    log_message(
      "Boundary: row-level HRS data stay in memory; outputs are aggregate only."
    )

    artifact <- validate_frozen_artifact(
      config$artifact_path, config$expected_artifact_md5
    )
    log_message(
      "Frozen FT-01X artifact passed MD5, structural, normalization, and patch ",
      "gates; corrected XGBoost remains exploratory with its paired centered ",
      "Breslow baseline."
    )

    raw_dir <- file.path(config$project_root, "00_raw")
    source_paths <- lapply(SOURCE_SPEC, function(specification) {
      file.path(raw_dir, specification$file_name)
    })
    sources <- lapply(names(SOURCE_SPEC), function(dataset) {
      read_selected_source(
        source_paths[[dataset]],
        SOURCE_SPEC[[dataset]]$columns,
        dataset,
        log_message
      )
    })
    names(sources) <- names(SOURCE_SPEC)

    prepared_sources <- lapply(names(sources), function(dataset) {
      prepare_source_for_join(sources[[dataset]], dataset)
    })
    names(prepared_sources) <- names(sources)
    source_integrity <- do.call(
      rbind, lapply(prepared_sources, `[[`, "integrity")
    )
    write_safe_csv(
      source_integrity,
      file.path(run_dir, "02_source_id_integrity.csv")
    )
    failed_integrity <- source_integrity[
      !source_integrity$one_person_per_row, , drop = FALSE
    ]
    if (nrow(failed_integrity) > 0L) {
      aggregate_detail <- vapply(
        seq_len(nrow(failed_integrity)),
        function(index) {
          current <- failed_integrity[index, , drop = FALSE]
          paste0(
            current$dataset,
            "(rows=", current$n_rows,
            ", missing_hhid=", current$n_missing_hhid,
            ", invalid_hhid=", current$n_invalid_hhid,
            ", missing_pn=", current$n_missing_pn,
            ", invalid_pn=", current$n_invalid_pn,
            ", duplicate_rows=", current$n_duplicate_rows_beyond_first,
            ")"
          )
        },
        character(1)
      )
      stop(
        "ID integrity gate failed: ",
        paste(aggregate_detail, collapse = "; "),
        ". Aggregate diagnostics were saved; no identifiers were printed or written.",
        call. = FALSE
      )
    }

    joined_result <- join_hrs_sources(prepared_sources)
    hrs <- joined_result$data
    write_safe_csv(
      joined_result$audit,
      file.path(run_dir, "02_join_audit.csv")
    )
    if (nrow(hrs) != config$expected_vbs_n) {
      stop(
        "Locked VBS release row count mismatch: expected ",
        config$expected_vbs_n, ", observed ", nrow(hrs), ".",
        call. = FALSE
      )
    }
    log_message("VBS-left one-to-one linkage passed for all four sources.")

    feature_bundle <- build_feature_frames(hrs, artifact)
    source_values <- feature_bundle$source
    male <- !is.na(source_values$ragender) &
      source_values$ragender == 1
    vbs_valid <- !is.na(source_values$VBS16VALID) &
      source_values$VBS16VALID == 1
    male_anlr <- male & feature_bundle$anlr_valid
    candidate <- male_anlr & vbs_valid

    if (sum(male) != config$expected_male_n ||
        sum(male_anlr) != config$expected_anlr_eligible_n ||
        sum(candidate) != config$expected_anlr_eligible_n) {
      stop(
        "Locked cohort count gate failed (male / male+ANLR / VBS valid). ",
        "Observed ", sum(male), " / ", sum(male_anlr), " / ",
        sum(candidate), ".",
        call. = FALSE
      )
    }
    candidate_rows <- which(candidate)
    log_message(
      "Locked candidate cohort passed: VBS=", nrow(hrs),
      ", male=", sum(male), ", male+valid ANLR+VBS valid=", sum(candidate),
      "."
    )

    outcomes <- lapply(seq_len(nrow(TIMING_SCENARIOS)), function(index) {
      construct_followup_scenario(
        hrs, TIMING_SCENARIOS[index, , drop = FALSE]
      )
    })
    names(outcomes) <- TIMING_SCENARIOS$scenario
    primary_outcome <- outcomes[["PRIMARY_MIDPOINT"]]
    primary_usable_candidate <-
      primary_outcome$outcome_usable[candidate_rows]
    primary_final <- rep(FALSE, nrow(hrs))
    primary_final[candidate_rows[primary_usable_candidate]] <- TRUE
    if (sum(primary_final) < 100L ||
        sum(primary_outcome$event_5y[primary_final] == 1L) < 20L) {
      stop(
        "Primary HRS outcome is too sparse for the prespecified validation.",
        call. = FALSE
      )
    }

    flow_n <- c(
      nrow(hrs), sum(male), sum(male_anlr), sum(candidate),
      sum(primary_final)
    )
    cohort_flow <- data.frame(
      step = c(
        "VBS_SOURCE_ROWS",
        "MALE",
        "MALE_AND_VALID_ANLR",
        "MALE_VALID_ANLR_AND_VBS16VALID",
        "PRIMARY_OUTCOME_USABLE"
      ),
      n = flow_n,
      excluded_from_previous = c(NA_integer_, -diff(flow_n)),
      model_feature_missingness_handling = c(
        "not_applicable", "not_applicable", "not_applicable",
        "frozen_NHANES_imputation_after_candidate_selection",
        "frozen_NHANES_imputation_after_candidate_selection"
      ),
      stringsAsFactors = FALSE
    )
    write_safe_csv(
      cohort_flow, file.path(run_dir, "02_cohort_flow.csv")
    )

    feature_missingness <- feature_missingness_by_stage(
      feature_bundle$features,
      artifact,
      list(
        ALL_VBS = rep(TRUE, nrow(hrs)),
        MALE = male,
        CANDIDATE = candidate,
        PRIMARY_FINAL = primary_final
      )
    )
    write_safe_csv(
      feature_missingness,
      file.path(run_dir, "02_feature_missingness.csv")
    )
    write_safe_csv(
      feature_bundle$invalid_summary,
      file.path(run_dir, "02_source_value_validity.csv")
    )

    tracker_unexpected <- do.call(rbind, list(
      suppressed_code_rows(
        "KNOWNDECEASEDSOURCE",
        clean_source_numeric(hrs$KNOWNDECEASEDSOURCE, "KNOWNDECEASEDSOURCE"),
        1:4
      ),
      suppressed_code_rows(
        "LASTALIVESOURCE",
        clean_source_numeric(hrs$LASTALIVESOURCE, "LASTALIVESOURCE"),
        1:4
      )
    ))
    write_safe_csv(
      rbind(feature_bundle$unexpected_codes, tracker_unexpected),
      file.path(run_dir, "02_unexpected_codes.csv")
    )

    outcome_summary <- do.call(
      rbind,
      lapply(seq_len(nrow(TIMING_SCENARIOS)), function(index) {
        summarize_outcome(
          outcomes[[TIMING_SCENARIOS$scenario[index]]],
          candidate,
          TIMING_SCENARIOS$scenario[index],
          TIMING_SCENARIOS$role[index]
        )
      })
    )
    outcome_exclusions <- do.call(
      rbind,
      lapply(TIMING_SCENARIOS$scenario, function(scenario) {
        summarize_outcome_exclusions(
          outcomes[[scenario]], candidate, scenario
        )
      })
    )
    write_safe_csv(
      outcome_summary, file.path(run_dir, "02_outcome_summary.csv")
    )
    write_safe_csv(
      outcome_exclusions, file.path(run_dir, "02_outcome_exclusions.csv")
    )

    candidate_features <- feature_bundle$features[
      candidate_rows, , drop = FALSE
    ]
    candidate_risks <- score_frozen_artifact(artifact, candidate_features)
    final_rows <- candidate_rows[primary_usable_candidate]
    final_time <- primary_outcome$time_5y[final_rows]
    final_event <- primary_outcome$event_5y[final_rows]
    final_risks <- subset_risks(
      candidate_risks, primary_usable_candidate
    )
    log_message(
      "Frozen predictions created in memory for all four models; no ",
      "row-level predictions were written."
    )

    qc <- prediction_qc(final_risks)
    qc$analysis <- "PRIMARY_UNWEIGHTED_MIDPOINT"
    write_safe_csv(
      qc, file.path(run_dir, "02_prediction_qc.csv")
    )
    xgb_qc <- qc[
      qc$model == "xgb_cox_exploratory", , drop = FALSE
    ]
    if (nrow(xgb_qc) != 1L) {
      stop("Corrected XGBoost prediction QC row is missing.", call. = FALSE)
    }
    xgb_gate <- data.frame(
      gate = c(
        "all_predictions_finite",
        "minimum_unique_predictions",
        "maximum_largest_exact_tie_fraction",
        "minimum_prediction_sd",
        "minimum_prediction_range"
      ),
      threshold = c(
        1,
        XGB_EXTERNAL_MIN_UNIQUE,
        XGB_EXTERNAL_MAX_TIE_FRACTION,
        XGB_EXTERNAL_MIN_SD,
        XGB_EXTERNAL_MIN_RANGE
      ),
      observed = c(
        xgb_qc$finite_n / xgb_qc$n,
        xgb_qc$n_unique,
        xgb_qc$largest_exact_tie_fraction,
        xgb_qc$sd,
        xgb_qc$risk_range
      ),
      passed = c(
        xgb_qc$finite_n == xgb_qc$n,
        xgb_qc$n_unique >= XGB_EXTERNAL_MIN_UNIQUE,
        xgb_qc$largest_exact_tie_fraction <=
          XGB_EXTERNAL_MAX_TIE_FRACTION,
        xgb_qc$sd > XGB_EXTERNAL_MIN_SD,
        xgb_qc$risk_range > XGB_EXTERNAL_MIN_RANGE
      ),
      stringsAsFactors = FALSE
    )
    write_safe_csv(
      xgb_gate,
      file.path(run_dir, "02_xgb_normalized_external_gate.csv")
    )
    if (any(!xgb_gate$passed) || !identical(xgb_qc$qc_flag, "PASS")) {
      stop(
        paste0(
          "Corrected XGBoost external predictions failed the prespecified ",
          "nondegeneracy gate; no bootstrap or external-performance claim ",
          "was created."
        ),
        call. = FALSE
      )
    }
    log_message(
      "Corrected XGBoost external prediction nondegeneracy gate passed ",
      "before bootstrap."
    )

    primary_metrics <- bootstrap_primary_metrics(
      final_time,
      final_event,
      final_risks,
      config$bootstrap_reps,
      config$seed,
      log_message
    )
    primary_metrics$horizon_months <- HORIZON_MONTHS
    primary_metrics$inference <- if (config$bootstrap_reps > 0L) {
      "participant_bootstrap_percentile_95_CI"
    } else {
      "point_estimate_only_bootstrap_disabled"
    }
    write_safe_csv(
      primary_metrics,
      file.path(run_dir, "02_external_validation_metrics_primary.csv")
    )

    timing_metrics <- do.call(
      rbind,
      lapply(seq_len(nrow(TIMING_SCENARIOS)), function(index) {
        scenario <- TIMING_SCENARIOS$scenario[index]
        outcome <- outcomes[[scenario]]
        usable <- outcome$outcome_usable[candidate_rows]
        scenario_rows <- candidate_rows[usable]
        if (length(scenario_rows) < 100L ||
            sum(outcome$event_5y[scenario_rows] == 1L) < 20L) {
          stop(
            "Timing scenario ", scenario,
            " is too sparse for point-estimate sensitivity analysis.",
            call. = FALSE
          )
        }
        result <- evaluate_models_point(
          outcome$time_5y[scenario_rows],
          outcome$event_5y[scenario_rows],
          subset_risks(candidate_risks, usable),
          weight = NULL,
          analysis_label = paste0("TIMING_", scenario)
        )
        result$scenario <- scenario
        result$timing_role <- TIMING_SCENARIOS$role[index]
        result$interview_month_position <-
          TIMING_SCENARIOS$interview_month_position[index]
        result$endpoint_month_position <-
          TIMING_SCENARIOS$endpoint_month_position[index]
        result$inference <- "point_estimate_only_prespecified_sensitivity"
        result
      })
    )
    write_safe_csv(
      timing_metrics,
      file.path(run_dir, "02_timing_sensitivity_metrics.csv")
    )

    cvd_candidate_risks <- score_frozen_artifact(
      artifact,
      feature_bundle$features_cvd_sensitivity[
        candidate_rows, , drop = FALSE
      ]
    )
    cvd_final_risks <- subset_risks(
      cvd_candidate_risks, primary_usable_candidate
    )
    cvd_metrics <- evaluate_models_point(
      final_time,
      final_event,
      cvd_final_risks,
      weight = NULL,
      analysis_label = "CVD_SENSITIVITY_PC053_CODE2_POSITIVE"
    )
    cvd_change <- lapply(names(final_risks), function(model) {
      difference <- abs(cvd_final_risks[[model]] - final_risks[[model]])
      data.frame(
        model = model,
        n_prediction_changed = sum(difference > 1e-12),
        max_absolute_risk_change = max(difference),
        stringsAsFactors = FALSE
      )
    })
    cvd_change <- do.call(rbind, cvd_change)
    cvd_metrics <- dplyr::left_join(
      cvd_metrics, cvd_change, by = "model", relationship = "many-to-one"
    )
    cvd_metrics$cvd_definition <- paste0(
      "primary_pc036_or_pc053_in_1_3; sensitivity_also_pc053_equal_2"
    )
    cvd_metrics$inference <- "point_estimate_only_prespecified_sensitivity"
    write_safe_csv(
      cvd_metrics,
      file.path(run_dir, "02_cvd_sensitivity_metrics.csv")
    )

    final_weight <- source_values$PVBSWGTR[final_rows]
    final_stratum <- source_values$STRATUM[final_rows]
    final_secu <- source_values$SECU[final_rows]
    valid_weight <- !is.na(final_weight) & is.finite(final_weight) &
      final_weight > 0
    valid_stratum <- whole_number_valid(final_stratum) &
      final_stratum %in% 1:80
    valid_secu <- whole_number_valid(final_secu) & final_secu %in% 1:2
    weighted_usable <- valid_weight & valid_stratum & valid_secu
    weighted_eligibility <- data.frame(
      analysis = "VBS_WEIGHTED_SENSITIVITY",
      primary_final_n = length(final_rows),
      positive_finite_weight_n = sum(valid_weight),
      valid_stratum_n = sum(valid_stratum),
      valid_secu_n = sum(valid_secu),
      jointly_usable_design_n = sum(weighted_usable),
      excluded_design_n = sum(!weighted_usable),
      design_variance_estimated = FALSE,
      interpretation = paste0(
        "VBS-weighted point estimates only; STRATUM/SECU are gated but ",
        "no design-based CI is claimed"
      ),
      stringsAsFactors = FALSE
    )
    write_safe_csv(
      weighted_eligibility,
      file.path(run_dir, "02_weighted_sensitivity_eligibility.csv")
    )
    if (sum(weighted_usable) < 100L ||
        sum(final_event[weighted_usable] == 1L) < 20L) {
      stop(
        "VBS-weighted sensitivity subset is too sparse.",
        call. = FALSE
      )
    }
    weighted_metrics <- evaluate_models_point(
      final_time[weighted_usable],
      final_event[weighted_usable],
      subset_risks(final_risks, weighted_usable),
      weight = final_weight[weighted_usable],
      analysis_label = "VBS_WEIGHTED_SENSITIVITY_MIDPOINT"
    )
    weighted_metrics$weight_variable <- "PVBSWGTR"
    weighted_metrics$design_gate <- "STRATUM_1_80_AND_SECU_1_2"
    weighted_metrics$variance_method <- "none_point_estimates_only"
    weighted_metrics$inference <- paste0(
      "descriptive_weighted_sensitivity_not_design_based_inference"
    )
    write_safe_csv(
      weighted_metrics,
      file.path(run_dir, "02_weighted_sensitivity_metrics.csv")
    )

    calibration_groups <- make_calibration_groups(
      final_time, final_event, final_risks, groups = 10L
    )
    dca <- make_dca_curve(
      final_time, final_event, final_risks, config$dca_thresholds
    )
    rsf_km <- make_rsf_km_curve(
      final_time, final_event, final_risks$rsf_primary
    )
    roc_bundle <- make_ipcw_roc_curves(
      final_time, final_event, final_risks, config$roc_fpr_grid
    )
    pr_bundle <- make_ipcw_pr_curves(
      final_time, final_event, final_risks, config$pr_recall_grid
    )
    write_safe_csv(
      calibration_groups,
      file.path(run_dir, "02_calibration_groups_primary.csv")
    )
    write_safe_csv(
      dca, file.path(run_dir, "02_dca_primary.csv")
    )
    write_safe_csv(
      rsf_km, file.path(run_dir, "02_rsf_km_curve.csv")
    )
    write_safe_csv(
      roc_bundle$curve,
      file.path(run_dir, "02_roc_60_ipcw_curve.csv")
    )
    write_safe_csv(
      roc_bundle$qc,
      file.path(run_dir, "02_roc_60_ipcw_qc.csv")
    )
    write_safe_csv(
      pr_bundle$curve,
      file.path(run_dir, "02_pr_60_ipcw_curve.csv")
    )
    write_safe_csv(
      pr_bundle$qc,
      file.path(run_dir, "02_pr_60_ipcw_qc.csv")
    )

    discrimination_plot <- plot_discrimination(primary_metrics)
    calibration_plot <- plot_calibration(calibration_groups)
    dca_plot <- plot_dca(dca)
    km_plot <- plot_rsf_km(rsf_km)
    roc_plot <- plot_ipcw_roc(roc_bundle$curve, primary_metrics)
    roc_composite_plot <- plot_ipcw_roc(
      roc_bundle$curve, primary_metrics, compact_legend = TRUE
    )
    pr_plot <- plot_ipcw_pr(pr_bundle$curve, primary_metrics)
    pr_composite_plot <- plot_ipcw_pr(
      pr_bundle$curve, primary_metrics, compact_legend = TRUE
    )
    composite_plot <- compose_external_validation_figure(
      roc_composite_plot, pr_composite_plot,
      calibration_plot, dca_plot, km_plot
    )
    save_plot_pair(
      discrimination_plot,
      figure_dir, "Figure_01_external_discrimination", 7.2, 5.8
    )
    save_plot_pair(
      calibration_plot,
      figure_dir, "Figure_02_external_calibration", 8.2, 7.0
    )
    save_plot_pair(
      dca_plot,
      figure_dir, "Figure_03_decision_curve", 8.4, 5.8
    )
    save_plot_pair(
      km_plot,
      figure_dir, "Figure_04_rsf_risk_strata_survival", 7.4, 5.8
    )
    save_plot_pair(
      roc_plot,
      figure_dir, "Figure_05_external_roc_60m", 7.6, 6.6
    )
    save_plot_pair(
      pr_plot,
      figure_dir, "Figure_06_external_pr_60m", 7.6, 6.6
    )
    save_plot_pair(
      composite_plot,
      figure_dir, "Figure_07_external_validation_composite", 15.5, 18.2
    )

    run_manifest <- manifest_rows(list(
      ft02_version = FT02_VERSION,
      completion_status =
        "PASS_XGB_NORMALIZED_EXTERNAL_IPCW_PR_CREATED",
      analysis_horizon_months = HORIZON_MONTHS,
      primary_analysis = "unweighted_midpoint_month_dates",
      frozen_ft01_version = artifact$metadata$version,
      frozen_artifact_md5_expected = config$expected_artifact_md5,
      frozen_artifact_md5_observed = attr(artifact, "validated_md5"),
      frozen_artifact_n_nhanes = artifact$metadata$n_nhanes,
      frozen_artifact_events_5y_nhanes =
        artifact$metadata$events_5y_nhanes,
      fixed_feature_count = length(FIXED_FEATURES),
      fixed_features = FIXED_FEATURES,
      frozen_models = names(MODEL_ROLES),
      rsf_role = "primary",
      cox_linear_role = "secondary",
      cox_spline_role = "supportive",
      xgb_role = "exploratory",
      xgb_absolute_risk_status = paste0(
        "corrected_mean_normalized_weight_FT01X_booster_with_",
        "paired_centered_Breslow_baseline"
      ),
      xgb_training_weight_normalization =
        artifact$metadata$xgb_training_weight_normalization,
      xgb_patched_components = artifact$metadata$patched_components,
      xgb_h0_60 = artifact$xgb_cox_breslow_baseline$h0_60,
      xgb_margin_center = artifact$xgb_cox_breslow_baseline$margin_center,
      xgb_external_nondegeneracy_gate = "PASS",
      xgb_external_unique_n = xgb_qc$n_unique,
      xgb_external_largest_exact_tie_fraction =
        xgb_qc$largest_exact_tie_fraction,
      xgb_external_risk_sd = xgb_qc$sd,
      xgb_external_risk_range = xgb_qc$risk_range,
      hrs_redevelopment = FALSE,
      hrs_imputation_or_scaling_estimated = FALSE,
      source_releases = vapply(
        SOURCE_SPEC, `[[`, character(1), "file_name"
      ),
      vbs_source_n = nrow(hrs),
      locked_candidate_n = sum(candidate),
      primary_final_n = length(final_rows),
      primary_events_by_60 = sum(final_event == 1L),
      primary_early_censor_n = sum(
        primary_outcome$followup_source[final_rows] ==
          "LAST_ALIVE_EARLY_CENSOR"
      ),
      bootstrap_reps = config$bootstrap_reps,
      random_seed = config$seed,
      roc_method = "cumulative_dynamic_ipcw_at_60_months",
      roc_fixed_fpr_grid_step = min(diff(config$roc_fpr_grid)),
      roc_fixed_points_per_model = nrow(roc_bundle$curve) /
        length(MODEL_ROLES),
      roc_thresholds_written = FALSE,
      pr_method = paste0(
        "right_step_cumulative_dynamic_ipcw_average_precision_at_60_months"
      ),
      pr_fixed_recall_grid_step = min(diff(config$pr_recall_grid)),
      pr_fixed_points_per_model = nrow(pr_bundle$curve) /
        length(MODEL_ROLES),
      pr_thresholds_written = FALSE,
      pr_participant_predictions_written = FALSE,
      publication_palette = paste0(
        "NHANES_LOCKED_CoxLinear_0072B2_CoxSpline_D55E00_",
        "RSF_009E73_XGBoost_CC79A7"
      ),
      publication_theme = "Arial_theme_classic_individual_and_2x2_composite",
      id_normalization_version = ID_NORMALIZATION_VERSION,
      row_level_output_created = FALSE,
      identifiers_written = FALSE,
      predictions_written = FALSE,
      outcomes_written = FALSE
    ))
    write_safe_csv(
      run_manifest, file.path(run_dir, "02_run_manifest.csv")
    )
    writeLines(
      capture.output(utils::sessionInfo()),
      file.path(run_dir, "02_session_info.txt"),
      useBytes = TRUE
    )

    log_message(
      "FT-02XP completed: corrected exploratory XGBoost passed its external ",
      "prediction gate; aggregate metrics, privacy-safe IPCW ROC and PR ",
      "coordinates, and seven individual/composite figure pairs created."
    )
    write_status(
      run_dir,
      "PASS_XGB_NORMALIZED_EXTERNAL_IPCW_PR_CREATED",
      paste0(
        "Four frozen models validated; corrected normalized-weight XGBoost ",
        "passed its prespecified prediction gate and remains exploratory; ",
        "privacy-safe IPCW ROC, precision-recall, average precision, and ",
        "publication figures created; aggregate outputs only."
      )
    )
    write_safe_csv(
      make_output_inventory(run_dir),
      file.path(run_dir, "02_output_manifest.csv")
    )
    invisible(list(
      run_dir = run_dir,
      status = "PASS_XGB_NORMALIZED_EXTERNAL_IPCW_PR_CREATED",
      primary_final_n = length(final_rows),
      primary_events = sum(final_event == 1L)
    ))
  }, error = function(error) {
    detail <- conditionMessage(error)
    try(log_message("FAILED_SAFE: ", detail), silent = TRUE)
    try(write_status(run_dir, "FAILED_SAFE", detail), silent = TRUE)
    stop(error)
  })
}

if (!identical(
    toupper(Sys.getenv("FT02X_DEFINE_ONLY", unset = "FALSE")), "TRUE"
)) {
  run_ft02(CONFIG)
}
