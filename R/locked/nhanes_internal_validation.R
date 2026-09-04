# =============================================================================
# IV-01P: Censoring-aware internal validation with IPCW precision-recall
# =============================================================================
#
# Researcher-run script. It reads the cleaned NHANES analysis CSV in RStudio.
# It NEVER reads HRS data and NEVER writes participant identifiers, outcomes,
# fold membership, or row-level predictions. Only aggregate metrics, privacy-
# safe ROC/precision-recall coordinates, grouped calibration summaries, logs,
# and figures leave memory.
#
# Scientific estimand
#   Post-selection internal validation of the already frozen 12-predictor model
#   specification and fixed hyperparameters. This is not a re-run of feature
#   selection and is not an unbiased validation of the entire historical model-
#   development procedure. External HRS validation remains primary evidence.
#
# Default design
#   - 5 folds x 5 repeats, stratified by 60-month event / early censoring /
#     event-free through 60 months.
#   - Fold-specific imputation, winsorization, standardization, and encoding.
#   - Fixed Cox, spline Cox, RSF, and XGBoost-Cox specifications from FT-01.
#   - XGBoost-Cox training weights are normalized to mean one within each fold
#     because its regularization depends on the absolute weight scale; relative
#     NHANES survey weights are preserved. It runs single-threaded with
#     prespecified same-hyperparameter seed retries only if needed.
#   - Unweighted 60-month cumulative/dynamic IPCW AUC, IPCW average precision,
#     and IPCW Brier score as cross-cohort-comparable internal metrics.
#   - NHANES-weighted point estimates as a sensitivity analysis.
#   - 500 participant bootstrap replicates for mean-across-repeats OOF performance.
#
# Environment variables (optional)
#   IV01_INPUT_CSV, IV01_OUTPUT_ROOT, IV01_FOLDS, IV01_REPEATS,
#   IV01_BOOTSTRAP_REPS, IV01_THREADS, IV01_SEED, IV01_MODE.
#   IV01_MODE=SELF_TEST runs only a completely synthetic smoke test.
# =============================================================================

options(stringsAsFactors = FALSE, warn = 1)

IV01_VERSION <- "IV01P_NHANES_FROZEN12_IPCW_PR_REPEATED_CROSSFIT_V1"
HORIZON_MONTHS <- 60

FIXED_FEATURES <- c(
  "ANLR", "AGE", "MARITAL.STATUS", "PIR", "DIABETES", "TOTAL.CANCER",
  "TC_mg", "SBU", "NE_P", "WBC", "MONO", "CVD_problem"
)

CONTINUOUS_FEATURES <- c(
  "ANLR", "AGE", "PIR", "TC_mg", "SBU", "NE_P", "WBC", "MONO"
)

CATEGORICAL_SPEC <- list(
  "MARITAL.STATUS" = list(levels = c(0, 1, 2), reference = 2),
  "DIABETES" = list(levels = c(0, 1), reference = 0),
  "TOTAL.CANCER" = list(levels = c(0, 1), reference = 0),
  "CVD_problem" = list(levels = c(0, 1), reference = 0)
)

MODEL_COLUMNS <- c(
  CONTINUOUS_FEATURES,
  "MARITAL.STATUS__0", "MARITAL.STATUS__1",
  "DIABETES__1", "TOTAL.CANCER__1", "CVD_problem__1"
)

MODEL_ROLES <- c(
  rsf_primary = "Primary RSF",
  cox_linear_secondary = "Secondary linear Cox",
  cox_spline_supportive = "Supportive spline Cox",
  xgb_cox_exploratory = "Exploratory XGBoost-Cox"
)

MODEL_DISPLAY_ORDER <- unname(MODEL_ROLES)
MODEL_PALETTE <- c(
  "Primary RSF" = "#009E73",
  "Secondary linear Cox" = "#0072B2",
  "Supportive spline Cox" = "#D55E00",
  "Exploratory XGBoost-Cox" = "#CC79A7"
)
MODEL_LINETYPES <- c(
  "Primary RSF" = "solid",
  "Secondary linear Cox" = "solid",
  "Supportive spline Cox" = "solid",
  "Exploratory XGBoost-Cox" = "22"
)
MODEL_SHAPES <- c(
  "Primary RSF" = 15,
  "Secondary linear Cox" = 16,
  "Supportive spline Cox" = 17,
  "Exploratory XGBoost-Cox" = 18
)
ROC_SHORT_NAMES <- c(
  "Primary RSF" = "RSF",
  "Secondary linear Cox" = "Cox Linear",
  "Supportive spline Cox" = "Cox Spline",
  "Exploratory XGBoost-Cox" = "XGB-Cox"
)

# Prespecified deterministic retry seeds are used only when an XGBoost-Cox fit
# fails the finite-margin gate. All model hyperparameters and training rows stay
# unchanged, so this is numerical recovery rather than outcome-driven tuning.
XGB_RETRY_SEED_OFFSETS <- c(0L, 104729L, 209759L, 314159L, 433494L)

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

env_flag <- function(name, default = FALSE) {
  value <- toupper(trimws(env_or_default(name, if (default) "TRUE" else "FALSE")))
  if (!value %in% c("TRUE", "FALSE")) {
    stop("Environment variable ", name, " must be TRUE or FALSE.", call. = FALSE)
  }
  identical(value, "TRUE")
}

MODE <- toupper(env_or_default("IV01_MODE", "REAL"))
if (!MODE %in% c("REAL", "SELF_TEST")) {
  stop("IV01_MODE must be REAL or SELF_TEST.", call. = FALSE)
}

CONFIG <- list(
  input_csv = env_or_default(
    "IV01_INPUT_CSV",
    ""
  ),
  output_root = env_or_default(
    "IV01_OUTPUT_ROOT",
    paste0(
      "",
      "NHANES_INTERNAL_VALIDATION_IPCW_PR_V1"
    )
  ),
  expected_n = 12646L,
  expected_events_5y = 734L,
  horizon_months = HORIZON_MONTHS,
  folds = env_integer("IV01_FOLDS", 5L, 2L),
  repeats = env_integer("IV01_REPEATS", 5L, 1L),
  bootstrap_reps = env_integer("IV01_BOOTSTRAP_REPS", 500L, 0L),
  threads = env_integer("IV01_THREADS", 2L, 1L),
  seed = env_integer("IV01_SEED", 20260820L, 1L),
  rsf_num_trees = 300L,
  rsf_mtry = 3L,
  rsf_min_node_size = 15L,
  spline_df = 4L,
  xgb_nrounds = 300L,
  xgb_max_depth = 4L,
  xgb_eta = 0.03,
  xgb_subsample = 0.85,
  xgb_colsample_bytree = 0.85,
  self_test_force_xgb_retry = env_flag("IV01_SELF_TEST_FORCE_XGB_RETRY", FALSE),
  mode = MODE
)

if (identical(MODE, "SELF_TEST")) {
  CONFIG$output_root <- file.path(tempdir(), "iv01_synthetic_test")
  CONFIG$expected_n <- NA_integer_
  CONFIG$expected_events_5y <- NA_integer_
  CONFIG$folds <- 2L
  CONFIG$repeats <- 2L
  CONFIG$bootstrap_reps <- 20L
  CONFIG$threads <- 1L
  CONFIG$rsf_num_trees <- 40L
  CONFIG$xgb_nrounds <- 25L
}

REQUIRED_PACKAGES <- c(
  "readr", "survival", "ranger", "xgboost", "ggplot2", "patchwork"
)

check_packages <- function(packages) {
  missing_packages <- packages[
    !vapply(packages, requireNamespace, logical(1), quietly = TRUE)
  ]
  if (length(missing_packages) > 0L) {
    stop(
      "Required R packages are not installed: ",
      paste(missing_packages, collapse = ", "),
      ". Install them in RStudio and rerun IV-01.", call. = FALSE
    )
  }
  invisible(TRUE)
}

make_unique_run_dir <- function(output_root) {
  if (!dir.exists(output_root)) {
    ok <- dir.create(output_root, recursive = TRUE, showWarnings = FALSE)
    if (!ok && !dir.exists(output_root)) {
      stop("Could not create output root: ", output_root, call. = FALSE)
    }
  }
  stem <- paste0("internal_ipcw_", format(Sys.time(), "%Y%m%d_%H%M%S"))
  candidate <- file.path(output_root, stem)
  suffix <- 0L
  while (dir.exists(candidate)) {
    suffix <- suffix + 1L
    candidate <- file.path(output_root, sprintf("%s_%02d", stem, suffix))
  }
  if (!dir.create(candidate, recursive = TRUE, showWarnings = FALSE)) {
    stop("Could not create run directory: ", candidate, call. = FALSE)
  }
  dir.create(file.path(candidate, "figures"), showWarnings = FALSE)
  candidate
}

write_status <- function(run_dir, status, detail) {
  writeLines(
    c(
      paste0("status=", status),
      paste0("detail=", detail),
      paste0("version=", IV01_VERSION),
      paste0("timestamp=", format(Sys.time(), "%Y-%m-%d %H:%M:%S %z"))
    ),
    file.path(run_dir, "01_run_status.txt"), useBytes = TRUE
  )
}

make_logger <- function(run_dir) {
  log_file <- file.path(run_dir, "01_run_log.txt")
  function(...) {
    line <- paste0(
      format(Sys.time(), "%Y-%m-%d %H:%M:%S %z"), " | ", paste0(..., collapse = "")
    )
    cat(line, "\n")
    cat(line, "\n", file = log_file, append = TRUE)
    invisible(line)
  }
}

write_csv_safe <- function(x, path) {
  utils::write.csv(x, path, row.names = FALSE, na = "", fileEncoding = "UTF-8")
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

resolve_and_rename <- function(data, canonical, aliases, required = TRUE) {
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
  for (feature in FIXED_FEATURES) {
    data <- resolve_and_rename(data, feature, feature, required = TRUE)
  }
  data <- resolve_and_rename(
    data, "mortstat", c("MORTSTAT", "Mortstat"), required = TRUE
  )
  data <- resolve_and_rename(
    data, "permth_int", c("PERMTH_INT", "Permth_int"), required = TRUE
  )
  weight_names <- names(data)[tolower(names(data)) %in% c("weight")]
  if (length(weight_names) > 1L) stop("Multiple Weight columns were found.", call. = FALSE)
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

validate_and_build_outcome <- function(data, config) {
  if (is.finite(config$expected_n) && nrow(data) != config$expected_n) {
    stop("NHANES row-count audit failed: expected ", config$expected_n,
         ", observed ", nrow(data), ".", call. = FALSE)
  }
  data$mortstat <- strict_numeric(data$mortstat, "mortstat")
  data$permth_int <- strict_numeric(data$permth_int, "permth_int")
  data$Weight <- strict_numeric(data$Weight, "Weight")
  if (anyNA(data$mortstat) || any(!data$mortstat %in% c(0, 1))) {
    stop("mortstat must be complete and coded only 0/1.", call. = FALSE)
  }
  if (anyNA(data$permth_int) || any(!is.finite(data$permth_int)) ||
      any(data$permth_int <= 0)) {
    stop("permth_int must be complete, finite, and > 0.", call. = FALSE)
  }
  if (anyNA(data$Weight) || any(!is.finite(data$Weight)) ||
      any(data$Weight <= 0)) {
    stop("Weight must be complete, finite, and > 0.", call. = FALSE)
  }
  data$time_5y <- pmin(data$permth_int, config$horizon_months)
  data$event_5y <- as.integer(
    data$mortstat == 1 & data$permth_int <= config$horizon_months
  )
  if (is.finite(config$expected_events_5y) &&
      sum(data$event_5y) != config$expected_events_5y) {
    stop("Five-year event-count audit failed: expected ",
         config$expected_events_5y, ", observed ", sum(data$event_5y), ".",
         call. = FALSE)
  }
  data
}

make_synthetic_data <- function(n = 600L, seed = 91027L) {
  set.seed(seed)
  age <- pmin(pmax(stats::rnorm(n, 57, 13), 20), 90)
  anlr <- pmax(stats::rgamma(n, shape = 4, rate = 1.8), 0.2)
  lp <- 0.055 * (age - 57) - 0.35 * (anlr - 2.2) + stats::rnorm(n, 0, 0.15)
  death_time <- stats::rexp(n, rate = exp(lp) / 180)
  censor_time <- stats::rexp(n, rate = 1 / 150)
  event <- as.integer(death_time <= censor_time & death_time <= HORIZON_MONTHS)
  followup <- pmax(pmin(death_time, censor_time, HORIZON_MONTHS), 0.05)
  data.frame(
    ANLR = anlr,
    AGE = age,
    MARITAL.STATUS = sample(0:2, n, TRUE, c(0.15, 0.15, 0.70)),
    PIR = pmax(stats::rnorm(n, 2.5, 1.2), 0),
    DIABETES = stats::rbinom(n, 1, 0.18),
    TOTAL.CANCER = stats::rbinom(n, 1, 0.12),
    TC_mg = stats::rnorm(n, 190, 38),
    SBU = pmax(stats::rnorm(n, 15, 5), 2),
    NE_P = pmin(pmax(stats::rnorm(n, 58, 9), 20), 90),
    WBC = pmax(stats::rnorm(n, 7, 1.8), 1),
    MONO = pmax(stats::rnorm(n, 0.55, 0.18), 0.05),
    CVD_problem = stats::rbinom(n, 1, 0.20),
    mortstat = event,
    permth_int = followup,
    Weight = stats::runif(n, 0.2, 4),
    check.names = FALSE
  )
}

deterministic_mode <- function(x) {
  observed <- x[!is.na(x)]
  if (length(observed) == 0L) {
    stop("Cannot estimate a categorical mode from all-missing data.", call. = FALSE)
  }
  counts <- table(observed)
  winners <- as.numeric(names(counts)[counts == max(counts)])
  min(winners)
}

fit_preprocessing <- function(data) {
  continuous <- list()
  categorical <- list()
  for (variable in CONTINUOUS_FEATURES) {
    x <- strict_numeric(data[[variable]], variable)
    if (any(!is.na(x) & !is.finite(x)) || all(is.na(x))) {
      stop("Invalid continuous variable in fold: ", variable, call. = FALSE)
    }
    median_value <- stats::median(x, na.rm = TRUE)
    imputed <- x
    imputed[is.na(imputed)] <- median_value
    bounds <- stats::quantile(
      imputed, c(0.01, 0.99), names = FALSE, type = 7
    )
    winsorized <- pmin(pmax(imputed, bounds[1]), bounds[2])
    center_value <- mean(winsorized)
    scale_value <- stats::sd(winsorized)
    if (!is.finite(scale_value) || scale_value <= sqrt(.Machine$double.eps)) {
      stop("Zero/invalid fold-specific scale for ", variable, call. = FALSE)
    }
    continuous[[variable]] <- list(
      median = unname(median_value), lower_p01 = unname(bounds[1]),
      upper_p99 = unname(bounds[2]), center = unname(center_value),
      scale = unname(scale_value)
    )
  }
  for (variable in names(CATEGORICAL_SPEC)) {
    x <- strict_numeric(data[[variable]], variable)
    if (any(!is.na(x) & abs(x - round(x)) > sqrt(.Machine$double.eps))) {
      stop("Noninteger categorical value in ", variable, call. = FALSE)
    }
    x <- as.integer(round(x))
    allowed <- CATEGORICAL_SPEC[[variable]]$levels
    unexpected <- unique(x[!is.na(x) & !x %in% allowed])
    if (length(unexpected) > 0L) {
      stop("Unexpected category in ", variable, ".", call. = FALSE)
    }
    categorical[[variable]] <- list(
      mode = deterministic_mode(x), levels = allowed,
      reference = CATEGORICAL_SPEC[[variable]]$reference
    )
  }
  list(
    version = "FOLD_MEDIAN_P01_P99_ZSCORE_FIXED_DUMMIES_V1",
    feature_order = FIXED_FEATURES,
    continuous_features = CONTINUOUS_FEATURES,
    categorical_features = names(CATEGORICAL_SPEC),
    model_columns = MODEL_COLUMNS,
    continuous = continuous,
    categorical = categorical
  )
}

apply_preprocessing <- function(data, preprocessing) {
  missing_features <- setdiff(preprocessing$feature_order, names(data))
  if (length(missing_features) > 0L) {
    stop("Scoring data are missing: ", paste(missing_features, collapse = ", "),
         call. = FALSE)
  }
  output <- matrix(
    NA_real_, nrow = nrow(data), ncol = length(preprocessing$model_columns),
    dimnames = list(NULL, preprocessing$model_columns)
  )
  for (variable in preprocessing$continuous_features) {
    p <- preprocessing$continuous[[variable]]
    x <- strict_numeric(data[[variable]], variable)
    if (any(!is.na(x) & !is.finite(x))) stop("Nonfinite scoring value.", call. = FALSE)
    x[is.na(x)] <- p$median
    x <- pmin(pmax(x, p$lower_p01), p$upper_p99)
    output[, variable] <- (x - p$center) / p$scale
  }
  for (variable in preprocessing$categorical_features) {
    p <- preprocessing$categorical[[variable]]
    x <- strict_numeric(data[[variable]], variable)
    if (any(!is.na(x) & abs(x - round(x)) > sqrt(.Machine$double.eps))) {
      stop("Noninteger scoring category.", call. = FALSE)
    }
    x <- as.integer(round(x))
    if (any(!is.na(x) & !x %in% p$levels)) stop("Unexpected scoring category.", call. = FALSE)
    x[is.na(x)] <- p$mode
    for (level in setdiff(p$levels, p$reference)) {
      output[, paste0(variable, "__", level)] <- as.numeric(x == level)
    }
  }
  output <- as.data.frame(output, check.names = FALSE)
  if (!identical(names(output), preprocessing$model_columns) ||
      anyNA(output) || any(!vapply(output, function(x) all(is.finite(x)), logical(1)))) {
    stop("Fold preprocessing failed its finite schema gate.", call. = FALSE)
  }
  output
}

quote_names <- function(x) paste0("`", gsub("`", "", x, fixed = TRUE), "`")

make_formula <- function(response, terms) {
  stats::as.formula(
    paste(response, "~", paste(terms, collapse = " + ")), env = parent.frame()
  )
}

baseline_hazard_at <- function(cox_fit, horizon) {
  hazards <- survival::basehaz(cox_fit, centered = FALSE)
  eligible <- which(hazards$time <= horizon)
  if (length(eligible) == 0L) stop("No Cox event before horizon.", call. = FALSE)
  value <- hazards$hazard[max(eligible)]
  if (!is.finite(value) || value < 0) stop("Invalid Cox baseline.", call. = FALSE)
  unname(value)
}

predict_cox_risk <- function(cox_fit, h0_horizon, model_data) {
  design <- stats::model.matrix(
    stats::delete.response(cox_fit$terms), data = model_data, xlev = cox_fit$xlevels
  )
  coefficients <- stats::coef(cox_fit)
  missing_columns <- setdiff(names(coefficients), colnames(design))
  if (length(missing_columns) > 0L) stop("Cox scoring schema mismatch.", call. = FALSE)
  lp <- as.numeric(design[, names(coefficients), drop = FALSE] %*% coefficients)
  risk <- -expm1(-h0_horizon * exp(pmin(lp, 700)))
  pmin(pmax(risk, 0), 1)
}

predict_rsf_risk <- function(rsf_fit, model_data, horizon, threads) {
  prediction <- predict(rsf_fit, data = model_data, num.threads = threads)
  eligible <- which(prediction$unique.death.times <= horizon)
  if (length(eligible) == 0L) stop("No RSF event before horizon.", call. = FALSE)
  risk <- 1 - prediction$survival[, max(eligible)]
  pmin(pmax(as.numeric(risk), 0), 1)
}

fit_xgb_cox_stable <- function(
    xgb_training, xgb_matrix, config, fit_seed) {
  attempt_notes <- character()
  prediction_matrix <- xgboost::xgb.DMatrix(xgb_matrix)

  for (attempt in seq_along(XGB_RETRY_SEED_OFFSETS)) {
    seed_used <- as.integer(fit_seed + XGB_RETRY_SEED_OFFSETS[attempt])
    set.seed(seed_used)
    booster <- tryCatch(
      xgboost::xgb.train(
        params = list(
          objective = "survival:cox", eval_metric = "cox-nloglik",
          max_depth = config$xgb_max_depth, eta = config$xgb_eta,
          subsample = config$xgb_subsample,
          colsample_bytree = config$xgb_colsample_bytree,
          seed = seed_used,
          # The frozen FT-01 fit was single-threaded. Keeping XGBoost at one
          # thread also removes thread-order variation from numerical recovery.
          nthread = 1L
        ),
        data = xgb_training, nrounds = config$xgb_nrounds, verbose = 0
      ),
      error = function(error) error
    )
    if (inherits(booster, "error")) {
      attempt_notes[attempt] <- paste0("attempt_", attempt, "_training_error")
      next
    }

    margin <- tryCatch(
      as.numeric(predict(booster, prediction_matrix, outputmargin = TRUE)),
      error = function(error) rep(NA_real_, nrow(xgb_matrix))
    )
    if (identical(config$mode, "SELF_TEST") &&
        isTRUE(config$self_test_force_xgb_retry) && attempt == 1L) {
      margin[1L] <- Inf
    }
    if (length(margin) == nrow(xgb_matrix) && all(is.finite(margin))) {
      return(list(
        booster = booster, margin = margin, attempt = attempt,
        seed_used = seed_used, margin_min = min(margin),
        margin_max = max(margin)
      ))
    }
    attempt_notes[attempt] <- paste0("attempt_", attempt, "_nonfinite_margin")
    rm(booster, margin)
    invisible(gc())
  }

  stop(
    "XGBoost-Cox failed its finite-margin gate after ",
    length(XGB_RETRY_SEED_OFFSETS),
    " prespecified same-hyperparameter seed attempts (",
    paste(attempt_notes, collapse = "; "), ").",
    call. = FALSE
  )
}

estimate_xgb_breslow_baseline <- function(
    booster, model_matrix, time, event, weight, horizon,
    training_margin = NULL) {
  margin <- if (is.null(training_margin)) {
    as.numeric(predict(
      booster, xgboost::xgb.DMatrix(model_matrix), outputmargin = TRUE
    ))
  } else {
    as.numeric(training_margin)
  }
  if (any(!is.finite(margin))) stop("Nonfinite XGBoost margin.", call. = FALSE)
  margin_center <- max(margin)
  relative_risk <- exp(margin - margin_center)
  event_times <- sort(unique(time[event == 1L & time <= horizon]))
  if (length(event_times) == 0L) stop("No XGBoost event before horizon.", call. = FALSE)
  running <- 0
  cumulative <- numeric(length(event_times))
  for (index in seq_along(event_times)) {
    current <- event_times[index]
    d <- sum(weight[event == 1L & time == current])
    r <- sum(weight[time >= current] * relative_risk[time >= current])
    if (!is.finite(d) || d <= 0 || !is.finite(r) || r <= 0) {
      stop("Invalid weighted XGBoost Breslow risk set.", call. = FALSE)
    }
    running <- running + d / r
    cumulative[index] <- running
  }
  list(
    margin_center = margin_center,
    h0_60 = unname(cumulative[max(which(event_times <= horizon))])
  )
}

predict_xgb_cox_risk <- function(booster, model_data, baseline) {
  margin <- as.numeric(predict(
    booster,
    xgboost::xgb.DMatrix(as.matrix(model_data[, MODEL_COLUMNS, drop = FALSE])),
    outputmargin = TRUE
  ))
  log_hazard <- log(baseline$h0_60) + margin - baseline$margin_center
  risk <- -expm1(-exp(pmin(log_hazard, log(.Machine$double.xmax))))
  pmin(pmax(as.numeric(risk), 0), 1)
}

fit_models <- function(model_data, config, fit_seed) {
  linear_formula <- make_formula(
    "survival::Surv(time_5y, event_5y)", quote_names(MODEL_COLUMNS)
  )
  spline_formula <- make_formula(
    "survival::Surv(time_5y, event_5y)",
    c(
      paste0("splines::ns(`ANLR`, df = ", config$spline_df, ")"),
      quote_names(setdiff(MODEL_COLUMNS, "ANLR"))
    )
  )
  cox_linear <- survival::coxph(
    linear_formula, data = model_data, weights = Weight, ties = "breslow",
    robust = FALSE, model = FALSE, x = FALSE, y = FALSE,
    control = survival::coxph.control(iter.max = 100)
  )
  cox_spline <- survival::coxph(
    spline_formula, data = model_data, weights = Weight, ties = "breslow",
    robust = FALSE, model = FALSE, x = FALSE, y = FALSE,
    control = survival::coxph.control(iter.max = 100)
  )
  if (any(!is.finite(stats::coef(cox_linear))) ||
      any(!is.finite(stats::coef(cox_spline)))) {
    stop("A fold-specific Cox model did not converge.", call. = FALSE)
  }
  rsf_data <- model_data[, c("time_5y", "event_5y", MODEL_COLUMNS), drop = FALSE]
  set.seed(fit_seed)
  rsf <- ranger::ranger(
    formula = linear_formula, data = rsf_data,
    num.trees = config$rsf_num_trees, mtry = config$rsf_mtry,
    min.node.size = config$rsf_min_node_size, splitrule = "logrank",
    replace = TRUE, sample.fraction = 1, case.weights = model_data$Weight,
    importance = "none", seed = fit_seed, num.threads = config$threads,
    write.forest = TRUE, keep.inbag = FALSE,
    respect.unordered.factors = "order", verbose = FALSE
  )
  xgb_matrix <- as.matrix(model_data[, MODEL_COLUMNS, drop = FALSE])
  xgb_label <- ifelse(
    model_data$event_5y == 1L, model_data$time_5y, -model_data$time_5y
  )
  xgb_weight_scale <- mean(model_data$Weight)
  if (!is.finite(xgb_weight_scale) || xgb_weight_scale <= 0) {
    stop("Invalid XGBoost training-weight scale.", call. = FALSE)
  }
  xgb_weight <- model_data$Weight / xgb_weight_scale
  if (any(!is.finite(xgb_weight) | xgb_weight <= 0) ||
      abs(mean(xgb_weight) - 1) > 1e-10) {
    stop("XGBoost training-weight normalization failed.", call. = FALSE)
  }
  xgb_training <- xgboost::xgb.DMatrix(
    xgb_matrix, label = xgb_label, weight = xgb_weight
  )
  xgb_stable <- fit_xgb_cox_stable(
    xgb_training, xgb_matrix, config, fit_seed
  )
  xgb <- xgb_stable$booster
  xgb_baseline <- estimate_xgb_breslow_baseline(
    xgb, xgb_matrix, model_data$time_5y, model_data$event_5y,
    xgb_weight, config$horizon_months,
    training_margin = xgb_stable$margin
  )
  list(
    cox_linear = cox_linear,
    cox_spline = cox_spline,
    rsf = rsf,
    xgb = xgb,
    h0_linear = baseline_hazard_at(cox_linear, config$horizon_months),
    h0_spline = baseline_hazard_at(cox_spline, config$horizon_months),
    xgb_baseline = xgb_baseline,
    xgb_fit_attempt = xgb_stable$attempt,
    xgb_seed_used = xgb_stable$seed_used,
    xgb_training_margin_min = xgb_stable$margin_min,
    xgb_training_margin_max = xgb_stable$margin_max,
    xgb_weight_scale = xgb_weight_scale,
    xgb_normalized_weight_min = min(xgb_weight),
    xgb_normalized_weight_max = max(xgb_weight)
  )
}

score_models <- function(fit, assessment_data, config) {
  risks <- list(
    rsf_primary = predict_rsf_risk(
      fit$rsf, assessment_data, config$horizon_months, config$threads
    ),
    cox_linear_secondary = predict_cox_risk(
      fit$cox_linear, fit$h0_linear, assessment_data
    ),
    cox_spline_supportive = predict_cox_risk(
      fit$cox_spline, fit$h0_spline, assessment_data
    ),
    xgb_cox_exploratory = predict_xgb_cox_risk(
      fit$xgb, assessment_data, fit$xgb_baseline
    )
  )
  if (!identical(names(risks), names(MODEL_ROLES)) ||
      any(!vapply(risks, function(x) {
        length(x) == nrow(assessment_data) &&
          all(is.finite(x) & x >= 0 & x <= 1)
      }, logical(1)))) {
    stop("Fold prediction failed its finite probability gate.", call. = FALSE)
  }
  risks
}

make_stratified_folds <- function(time, event, k, seed, horizon = 60) {
  stratum <- ifelse(
    event == 1L, "event_by_60",
    ifelse(time < horizon, "early_censor", "event_free_60")
  )
  folds <- integer(length(time))
  set.seed(seed)
  for (level in sort(unique(stratum))) {
    index <- which(stratum == level)
    index <- sample(index, length(index), replace = FALSE)
    folds[index] <- rep(seq_len(k), length.out = length(index))
  }
  if (any(folds == 0L)) stop("Fold assignment failed.", call. = FALSE)
  folds
}

build_ipcw_context <- function(time, event, base_weight = NULL, horizon = 60) {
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
    for (index in seq_along(censor_times)) {
      current <- censor_times[index]
      at_risk <- sum(base_weight[time >= current])
      censored <- sum(base_weight[censor_event & time == current])
      if (censored >= at_risk || at_risk <= 0) {
        stop("Censoring survival became non-estimable.", call. = FALSE)
      }
      survival_value <- survival_value * (1 - censored / at_risk)
      after[index] <- survival_value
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
  sum(case_weight * contribution) / (sum(case_weight) * sum(control_weight))
}

ipcw_brier_60 <- function(risk, context) {
  contribution <- numeric(context$n)
  contribution[context$case] <- context$case_weight[context$case] *
    (1 - risk[context$case])^2
  contribution[context$control] <- context$control_weight[context$control] *
    risk[context$control]^2
  sum(contribution) / context$denominator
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

  # Weighted average precision is the right-step integral. Score thresholds
  # remain in memory and are never written.
  exact_average_precision <- ipcw_average_precision(risk, context)
  no_skill_precision <- total_case / (total_case + total_control)
  grid_precision <- vapply(recall_grid, function(target) {
    if (target <= 0) return(1)
    index <- which(raw_recall >= target)[1L]
    if (is.na(index)) tail(raw_precision, 1L) else raw_precision[index]
  }, numeric(1))
  grid_precision <- pmin(pmax(grid_precision, 0), 1)
  plotted_average_precision <- sum(diff(recall_grid) * grid_precision[-1L])

  # The duplicate recall=1 endpoint displays the vertical descent to the
  # IPCW event-rate baseline without changing the stepwise area.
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

km_risk_at_60 <- function(time, event, weight = NULL, horizon = 60) {
  if (is.null(weight)) weight <- rep(1, length(time))
  adapted_time <- time
  adapted_time[event == 0L & time >= horizon] <- horizon + 1e-8
  fit <- survival::survfit(
    survival::Surv(adapted_time, event) ~ 1, weights = weight,
    conf.type = "log-log"
  )
  value <- summary(fit, times = horizon, extend = TRUE)
  if (!length(value$surv)) return(c(risk = 0, lower = 0, upper = 0))
  c(
    risk = 1 - unname(value$surv[1]),
    lower = 1 - unname(value$upper[1]),
    upper = 1 - unname(value$lower[1])
  )
}

harrell_concordance <- function(time, event, risk, weight = NULL) {
  if (is.null(weight)) weight <- rep(1, length(time))
  fit <- tryCatch(
    survival::concordance(
      survival::Surv(time, event) ~ risk, weights = weight,
      reverse = TRUE, timewt = "n"
    ), error = function(e) NULL
  )
  if (is.null(fit)) NA_real_ else unname(fit$concordance)
}

calibration_intercept_cloglog <- function(
    risk, observed_risk, weight = NULL, epsilon = 1e-6) {
  if (is.null(weight)) weight <- rep(1, length(risk))
  if (!is.finite(observed_risk) || observed_risk <= 0 || observed_risk >= 1) {
    return(NA_real_)
  }
  cumulative_hazard <- -log1p(-pmin(pmax(risk, epsilon), 1 - epsilon))
  objective <- function(intercept) {
    calibrated <- 1 - exp(-exp(intercept) * cumulative_hazard)
    stats::weighted.mean(calibrated, weight) - observed_risk
  }
  lower <- objective(-20)
  upper <- objective(20)
  if (!is.finite(lower) || !is.finite(upper) || lower * upper > 0) return(NA_real_)
  tryCatch(stats::uniroot(objective, c(-20, 20), tol = 1e-10)$root,
           error = function(e) NA_real_)
}

calibration_slope_cox <- function(
    time, event, risk, weight = NULL, epsilon = 1e-6) {
  if (is.null(weight)) weight <- rep(1, length(time))
  score <- log(-log1p(-pmin(pmax(risk, epsilon), 1 - epsilon)))
  if (!all(is.finite(score)) || stats::sd(score) <= sqrt(.Machine$double.eps)) {
    return(NA_real_)
  }
  fit <- tryCatch(
    suppressWarnings(survival::coxph(
      survival::Surv(time, event) ~ score, weights = weight,
      ties = "breslow", robust = FALSE, model = FALSE, x = FALSE, y = FALSE
    )), error = function(e) NULL
  )
  if (is.null(fit) || !length(stats::coef(fit))) NA_real_ else unname(stats::coef(fit)[1])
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

evaluate_models_point <- function(time, event, risks, weight = NULL, analysis) {
  do.call(rbind, lapply(names(risks), function(model) {
    values <- evaluate_model_point(time, event, risks[[model]], weight)
    data.frame(
      analysis = analysis, model = model,
      model_role = unname(MODEL_ROLES[[model]]),
      metric = names(values), estimate = as.numeric(values),
      n = length(time), events = sum(event == 1L),
      weighted = !is.null(weight), stringsAsFactors = FALSE
    )
  }))
}

evaluate_repeated_point <- function(
    time, event, prediction_cube, weight = NULL,
    analysis = "PRIMARY_UNWEIGHTED_REPEATED_OOF_MEAN") {
  model_names <- dimnames(prediction_cube)[[2]]
  repeat_count <- dim(prediction_cube)[3]
  rows <- lapply(model_names, function(model) {
    repeat_values <- vapply(seq_len(repeat_count), function(repeat_id) {
      evaluate_model_point(
        time, event, prediction_cube[, model, repeat_id], weight
      )
    }, numeric(10))
    values <- rowMeans(repeat_values, na.rm = TRUE)
    data.frame(
      analysis = analysis, model = model,
      model_role = unname(MODEL_ROLES[[model]]),
      metric = names(values), estimate = as.numeric(values),
      n = length(time), events = sum(event == 1L),
      weighted = !is.null(weight), repeat_count = repeat_count,
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

bootstrap_repeated_metrics <- function(
    time, event, prediction_cube, reps, seed, log_message = NULL) {
  point <- evaluate_repeated_point(
    time, event, prediction_cube, NULL,
    "PRIMARY_UNWEIGHTED_REPEATED_OOF_MEAN"
  )
  point$ci_lower <- NA_real_
  point$ci_upper <- NA_real_
  point$bootstrap_reps_requested <- reps
  point$bootstrap_reps_successful <- 0L
  if (reps == 0L) return(point)
  metric_names <- unique(point$metric)
  model_names <- dimnames(prediction_cube)[[2]]
  storage <- array(
    NA_real_, dim = c(reps, length(model_names), length(metric_names)),
    dimnames = list(NULL, model_names, metric_names)
  )
  set.seed(seed)
  n <- length(time)
  for (replicate_id in seq_len(reps)) {
    index <- sample.int(n, n, replace = TRUE)
    for (model in model_names) {
      repeat_values <- vapply(seq_len(dim(prediction_cube)[3]), function(repeat_id) {
        tryCatch(
          evaluate_model_point(
            time[index], event[index], prediction_cube[index, model, repeat_id]
          ),
          error = function(e) {
            stats::setNames(rep(NA_real_, length(metric_names)), metric_names)
          }
        )
      }, numeric(length(metric_names)))
      values <- rowMeans(repeat_values, na.rm = TRUE)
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
    if (length(values) >= max(20L, floor(0.8 * reps))) {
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

make_prediction_qc <- function(risks) {
  do.call(rbind, lapply(names(risks), function(model) {
    x <- risks[[model]]
    q <- stats::quantile(x, c(0, .01, .05, .25, .5, .75, .95, .99, 1),
                         names = FALSE, type = 7)
    data.frame(
      model = model, model_role = unname(MODEL_ROLES[[model]]), n = length(x),
      mean = mean(x), sd = stats::sd(x), q0 = q[1], q01 = q[2], q05 = q[3],
      q25 = q[4], q50 = q[5], q75 = q[6], q95 = q[7], q99 = q[8], q100 = q[9],
      n_unique = length(unique(x)), largest_exact_tie_fraction = max(table(x)) / length(x),
      stringsAsFactors = FALSE
    )
  }))
}

make_roc_curve <- function(risk, context, fpr_grid = seq(0, 1, by = 0.005)) {
  order_index <- order(risk, decreasing = TRUE)
  sorted_risk <- risk[order_index]
  cumulative_case <- cumsum(context$case_weight[order_index])
  cumulative_control <- cumsum(context$control_weight[order_index])
  endpoints <- c(which(diff(sorted_risk) != 0), length(sorted_risk))
  raw <- data.frame(
    false_positive_rate = c(0, cumulative_control[endpoints] / sum(context$control_weight)),
    true_positive_rate = c(0, cumulative_case[endpoints] / sum(context$case_weight))
  )
  raw$false_positive_rate <- pmin(pmax(raw$false_positive_rate, 0), 1)
  raw$true_positive_rate <- pmin(pmax(raw$true_positive_rate, 0), 1)
  unique_fpr <- sort(unique(raw$false_positive_rate))
  upper_tpr <- vapply(unique_fpr, function(value) {
    max(raw$true_positive_rate[raw$false_positive_rate == value])
  }, numeric(1))
  interpolated <- stats::approx(
    unique_fpr, upper_tpr, xout = fpr_grid, method = "linear",
    ties = "ordered", rule = 2
  )$y
  interpolated <- cummax(pmin(pmax(interpolated, 0), 1))
  curve <- data.frame(
    point_order = seq_len(length(fpr_grid) + 1L),
    false_positive_rate = c(0, fpr_grid),
    true_positive_rate = c(0, interpolated), stringsAsFactors = FALSE
  )
  plotted_auc <- sum(diff(fpr_grid) *
    (head(interpolated, -1L) + tail(interpolated, -1L)) / 2)
  list(
    curve = curve, exact_auc = weighted_dynamic_auc(risk, context),
    plotted_auc = plotted_auc
  )
}

make_repeated_roc_curves <- function(time, event, prediction_cube) {
  context <- build_ipcw_context(time, event, NULL, HORIZON_MONTHS)
  model_names <- dimnames(prediction_cube)[[2]]
  values <- lapply(model_names, function(model) {
    repeated <- lapply(seq_len(dim(prediction_cube)[3]), function(repeat_id) {
      make_roc_curve(prediction_cube[, model, repeat_id], context)
    })
    curve <- repeated[[1]]$curve
    curve$true_positive_rate <- rowMeans(do.call(
      cbind, lapply(repeated, function(x) x$curve$true_positive_rate)
    ))
    curve$model <- model
    curve$model_role <- unname(MODEL_ROLES[[model]])
    curve$method <- "cumulative_dynamic_ipcw_at_60_months"
    exact_values <- vapply(repeated, `[[`, numeric(1), "exact_auc")
    fpr <- curve$false_positive_rate[-1L]
    tpr <- curve$true_positive_rate[-1L]
    plotted_auc <- sum(diff(fpr) * (head(tpr, -1L) + tail(tpr, -1L)) / 2)
    qc <- data.frame(
      model = model, model_role = unname(MODEL_ROLES[[model]]),
      repeat_count = length(repeated),
      mean_exact_auc_60_ipcw = mean(exact_values),
      sd_exact_auc_60_ipcw = stats::sd(exact_values),
      plotted_mean_grid_auc = plotted_auc,
      absolute_auc_difference = abs(mean(exact_values) - plotted_auc),
      thresholds_written = FALSE, participant_predictions_written = FALSE,
      stringsAsFactors = FALSE
    )
    list(curve = curve, qc = qc)
  })
  curve <- do.call(rbind, lapply(values, `[[`, "curve"))
  qc <- do.call(rbind, lapply(values, `[[`, "qc"))
  rownames(curve) <- rownames(qc) <- NULL
  curve <- curve[c(
    "model", "model_role", "method", "point_order",
    "false_positive_rate", "true_positive_rate"
  )]
  list(curve = curve, qc = qc)
}

make_repeated_pr_curves <- function(
    time, event, prediction_cube, recall_grid = seq(0, 1, by = 0.005)) {
  context <- build_ipcw_context(time, event, NULL, HORIZON_MONTHS)
  model_names <- dimnames(prediction_cube)[[2]]
  values <- lapply(model_names, function(model) {
    repeated <- lapply(seq_len(dim(prediction_cube)[3]), function(repeat_id) {
      weighted_dynamic_pr(
        prediction_cube[, model, repeat_id], context, recall_grid
      )
    })
    curve <- repeated[[1L]]$curve
    curve$precision <- rowMeans(do.call(
      cbind, lapply(repeated, function(x) x$curve$precision)
    ))
    curve$model <- model
    curve$model_role <- unname(MODEL_ROLES[[model]])
    curve$method <- "cumulative_dynamic_ipcw_average_precision_at_60_months"
    exact_values <- vapply(
      repeated, `[[`, numeric(1), "exact_average_precision"
    )
    grid_rows <- seq_along(recall_grid)
    plotted_mean <- sum(
      diff(recall_grid) * curve$precision[grid_rows][-1L]
    )
    qc <- data.frame(
      model = model,
      model_role = unname(MODEL_ROLES[[model]]),
      repeat_count = length(repeated),
      mean_exact_average_precision_60_ipcw = mean(exact_values),
      sd_exact_average_precision_60_ipcw = stats::sd(exact_values),
      plotted_mean_grid_average_precision = plotted_mean,
      absolute_average_precision_difference = abs(
        mean(exact_values) - plotted_mean
      ),
      fixed_recall_grid_step = min(diff(recall_grid)),
      plotted_point_count = nrow(curve),
      thresholds_written = FALSE,
      participant_predictions_written = FALSE,
      stringsAsFactors = FALSE
    )
    list(curve = curve, qc = qc)
  })
  curve <- do.call(rbind, lapply(values, `[[`, "curve"))
  qc <- do.call(rbind, lapply(values, `[[`, "qc"))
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

make_calibration_groups <- function(time, event, risks, groups = 10L) {
  rows <- list()
  counter <- 0L
  for (model in names(risks)) {
    risk <- risks[[model]]
    breaks <- unique(stats::quantile(
      risk, seq(0, 1, length.out = groups + 1L), names = FALSE, type = 7
    ))
    if (length(breaks) < 2L) {
      group <- rep(1L, length(risk))
    } else {
      breaks[1] <- -Inf
      breaks[length(breaks)] <- Inf
      group <- cut(risk, breaks, labels = FALSE, include.lowest = TRUE)
    }
    for (current in sort(unique(group))) {
      mask <- group == current
      km <- km_risk_at_60(time[mask], event[mask], NULL, HORIZON_MONTHS)
      counter <- counter + 1L
      rows[[counter]] <- data.frame(
        model = model, model_role = unname(MODEL_ROLES[[model]]),
        calibration_group = current, actual_group_count = length(unique(group)),
        n = sum(mask), events = sum(event[mask] == 1L),
        mean_predicted_risk = mean(risk[mask]),
        observed_risk_km = km["risk"], observed_risk_lower = km["lower"],
        observed_risk_upper = km["upper"], stringsAsFactors = FALSE
      )
    }
  }
  do.call(rbind, rows)
}

publication_theme <- function(base_size = 11) {
  ggplot2::theme_classic(
    base_size = base_size,
    # Portable sans maps to Arial-like system fonts in Windows graphics devices
    # and avoids PostScript font-registration failures in headless PDF export.
    base_family = "sans"
  ) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold", hjust = 0.5),
      plot.subtitle = ggplot2::element_text(hjust = 0.5, colour = "grey30"),
      legend.position = "bottom", legend.title = ggplot2::element_blank(),
      strip.background = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(face = "bold")
    )
}

plot_roc <- function(roc_curve, metrics) {
  auc <- metrics[metrics$metric == "auc_60_ipcw" &
      metrics$analysis == "PRIMARY_UNWEIGHTED_REPEATED_OOF_MEAN", ]
  auc <- auc[match(MODEL_DISPLAY_ORDER, auc$model_role), ]
  labels <- vapply(seq_len(nrow(auc)), function(index) {
    x <- auc[index, ]
    sprintf("%s: %.3f (%.3f-%.3f)", ROC_SHORT_NAMES[[x$model_role]],
            x$estimate, x$ci_lower, x$ci_upper)
  }, character(1))
  names(labels) <- auc$model_role
  roc_curve$model_role <- factor(roc_curve$model_role, MODEL_DISPLAY_ORDER)
  ggplot2::ggplot(
    roc_curve,
    ggplot2::aes(false_positive_rate, true_positive_rate,
                 colour = model_role, linetype = model_role, group = model_role)
  ) +
    ggplot2::geom_abline(intercept = 0, slope = 1, linetype = 2, colour = "grey60") +
    ggplot2::geom_path(linewidth = 0.9) +
    ggplot2::scale_colour_manual(values = MODEL_PALETTE, labels = labels, drop = FALSE) +
    ggplot2::scale_linetype_manual(values = MODEL_LINETYPES, labels = labels, drop = FALSE) +
    ggplot2::scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, .2), expand = c(0, 0)) +
    ggplot2::scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, .2), expand = c(0, 0)) +
    ggplot2::coord_equal() +
    ggplot2::labs(
      title = "NHANES repeated cross-fitted ROC",
      subtitle = "60-month cumulative/dynamic IPCW estimates",
      x = "1 - Specificity (false-positive rate)",
      y = "Sensitivity (true-positive rate)"
    ) + publication_theme(11) +
    ggplot2::guides(
      colour = ggplot2::guide_legend(nrow = 2, byrow = TRUE),
      linetype = ggplot2::guide_legend(nrow = 2, byrow = TRUE)
    )
}

plot_pr <- function(pr_curve, metrics) {
  ap <- metrics[
    metrics$metric == "average_precision_60_ipcw" &
      metrics$analysis == "PRIMARY_UNWEIGHTED_REPEATED_OOF_MEAN", ]
  ap <- ap[match(MODEL_DISPLAY_ORDER, ap$model_role), ]
  if (nrow(ap) != length(MODEL_DISPLAY_ORDER) ||
      any(!is.finite(ap$estimate))) {
    stop("Missing primary IPCW average-precision metrics.", call. = FALSE)
  }
  labels <- vapply(seq_len(nrow(ap)), function(index) {
    x <- ap[index, ]
    if (is.finite(x$ci_lower) && is.finite(x$ci_upper)) {
      sprintf("%s: %.3f (%.3f-%.3f)", ROC_SHORT_NAMES[[x$model_role]],
              x$estimate, x$ci_lower, x$ci_upper)
    } else {
      sprintf("%s: %.3f", ROC_SHORT_NAMES[[x$model_role]], x$estimate)
    }
  }, character(1))
  names(labels) <- ap$model_role
  baseline <- unique(pr_curve$no_skill_precision)
  if (length(baseline) != 1L || !is.finite(baseline)) {
    stop("IPCW PR no-skill baseline is inconsistent.", call. = FALSE)
  }
  pr_curve$model_role <- factor(pr_curve$model_role, MODEL_DISPLAY_ORDER)
  pr_curve <- pr_curve[order(pr_curve$model_role, pr_curve$point_order), ]
  ggplot2::ggplot(
    pr_curve,
    ggplot2::aes(
      recall, precision, colour = model_role,
      linetype = model_role, group = model_role
    )
  ) +
    ggplot2::geom_hline(
      yintercept = baseline, linetype = 3, colour = "grey55", linewidth = 0.55
    ) +
    ggplot2::geom_path(linewidth = 0.9) +
    ggplot2::scale_colour_manual(
      values = MODEL_PALETTE, labels = labels, drop = FALSE
    ) +
    ggplot2::scale_linetype_manual(
      values = MODEL_LINETYPES, labels = labels, drop = FALSE
    ) +
    ggplot2::scale_x_continuous(
      limits = c(0, 1), breaks = seq(0, 1, .2), expand = c(0, 0)
    ) +
    ggplot2::scale_y_continuous(
      limits = c(0, 1), breaks = seq(0, 1, .2), expand = c(0, 0)
    ) +
    ggplot2::coord_equal() +
    ggplot2::labs(
      title = "NHANES repeated cross-fitted precision-recall",
      subtitle = "60-month cumulative/dynamic IPCW estimates; dotted line = event-rate baseline",
      x = "Recall (sensitivity)", y = "Precision (positive predictive value)"
    ) + publication_theme(11) +
    ggplot2::guides(
      colour = ggplot2::guide_legend(nrow = 2, byrow = TRUE),
      linetype = ggplot2::guide_legend(nrow = 2, byrow = TRUE)
    )
}

plot_calibration <- function(groups) {
  groups$model_role <- factor(groups$model_role, MODEL_DISPLAY_ORDER)
  ggplot2::ggplot(
    groups,
    ggplot2::aes(mean_predicted_risk, observed_risk_km,
                 colour = model_role, shape = model_role)
  ) +
    ggplot2::geom_abline(intercept = 0, slope = 1, linetype = 2, colour = "grey55") +
    ggplot2::geom_errorbar(
      ggplot2::aes(ymin = observed_risk_lower, ymax = observed_risk_upper),
      width = 0, alpha = 0.65
    ) +
    ggplot2::geom_point(size = 2) +
    ggplot2::scale_colour_manual(values = MODEL_PALETTE, drop = FALSE) +
    ggplot2::scale_shape_manual(values = MODEL_SHAPES, drop = FALSE) +
    ggplot2::scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, .2)) +
    ggplot2::scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, .2)) +
    ggplot2::coord_equal() +
    ggplot2::labs(
      title = "NHANES repeated cross-fitted calibration",
      subtitle = "Decile groups; Kaplan-Meier observed 60-month risk",
      x = "Mean predicted 5-year risk", y = "Observed 5-year risk"
    ) + publication_theme(11)
}

plot_discrimination <- function(metrics) {
  display <- metrics[
      metrics$analysis == "PRIMARY_UNWEIGHTED_REPEATED_OOF_MEAN" &
      metrics$metric %in% c(
        "harrell_c", "auc_60_ipcw", "average_precision_60_ipcw"
      ),
  ]
  display$model_role <- factor(display$model_role, rev(MODEL_DISPLAY_ORDER))
  display$metric_label <- factor(
    display$metric,
    levels = c("harrell_c", "auc_60_ipcw", "average_precision_60_ipcw"),
    labels = c(
      "Harrell C-index", "60-month IPCW AUC", "60-month IPCW average precision"
    )
  )
  ggplot2::ggplot(display, ggplot2::aes(estimate, model_role, colour = model_role)) +
    ggplot2::geom_errorbar(
      ggplot2::aes(xmin = ci_lower, xmax = ci_upper),
      orientation = "y", width = 0.15, linewidth = 0.7
    ) +
    ggplot2::geom_point(size = 2.5) +
    ggplot2::facet_wrap(~ metric_label, ncol = 1) +
    ggplot2::scale_colour_manual(values = MODEL_PALETTE, drop = FALSE) +
    ggplot2::coord_cartesian(xlim = c(0, 1)) +
    ggplot2::labs(
      title = "Internal discrimination",
      subtitle = "Participant-bootstrap 95% confidence intervals",
      x = "Estimate (95% CI)", y = NULL
    ) + publication_theme(11) + ggplot2::theme(legend.position = "none")
}

save_plot_pair <- function(plot, figure_dir, stem, width, height) {
  dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
  pdf_path <- file.path(figure_dir, paste0(stem, ".pdf"))
  tiff_path <- file.path(figure_dir, paste0(stem, ".tiff"))
  # Some Windows R graphics devices cannot open non-ASCII paths. Export to
  # an ASCII temporary path, then copy the completed files byte-for-byte.
  temporary_base <- tempfile(pattern = paste0("iv01_", stem, "_"))
  temporary_pdf <- paste0(temporary_base, ".pdf")
  temporary_tiff <- paste0(temporary_base, ".tiff")
  on.exit(unlink(c(temporary_pdf, temporary_tiff), force = TRUE), add = TRUE)
  ggplot2::ggsave(
    temporary_pdf, plot, width = width, height = height, units = "in"
  )
  ggplot2::ggsave(
    temporary_tiff, plot, width = width, height = height, units = "in",
    dpi = 600, device = "tiff", compression = "lzw", limitsize = FALSE
  )
  if (!file.copy(temporary_pdf, pdf_path, overwrite = TRUE) ||
      !file.copy(temporary_tiff, tiff_path, overwrite = TRUE)) {
    stop("Failed to copy completed figure exports into the run directory.",
         call. = FALSE)
  }
  c(pdf_path, tiff_path)
}

make_output_manifest <- function(run_dir) {
  files <- list.files(run_dir, recursive = TRUE, full.names = TRUE)
  files <- files[file.info(files)$isdir %in% FALSE]
  files <- files[basename(files) != "01_output_manifest.csv"]
  data.frame(
    relative_path = substring(files, nchar(run_dir) + 2L),
    bytes = file.info(files)$size,
    md5 = unname(tools::md5sum(files)),
    stringsAsFactors = FALSE
  )
}

run_iv01 <- function(config, run_dir, log_message) {
  check_packages(REQUIRED_PACKAGES)
  log_message("Starting ", IV01_VERSION, ".")
  log_message("Mode: ", config$mode, ".")
  log_message(
    "Boundary: no HRS data; no participant rows, IDs, outcomes, folds, or predictions are written."
  )
  log_message(
    "Design: ", config$folds, " folds x ", config$repeats,
    " repeats; ", config$bootstrap_reps, " bootstrap replicates; ",
    config$threads, " compute threads."
  )

  if (identical(config$mode, "SELF_TEST")) {
    raw <- make_synthetic_data()
    weight_source <- "synthetic_weight"
  } else {
    if (!file.exists(config$input_csv)) {
      stop("Input CSV does not exist: ", config$input_csv, call. = FALSE)
    }
    log_message("Reading cleaned NHANES CSV; source values are never logged.")
    raw <- readr::read_csv(
      config$input_csv, show_col_types = FALSE, progress = FALSE,
      name_repair = "minimal"
    )
    raw <- as.data.frame(raw, check.names = FALSE)
    raw <- prepare_columns(raw)
    weight_source <- attr(raw, "weight_source")
  }
  if (identical(config$mode, "SELF_TEST")) raw <- prepare_columns(raw)
  data <- validate_and_build_outcome(raw, config)
  rm(raw)

  cohort_flow <- data.frame(
    item = c(
      "analysis_n", "events_by_60", "early_censored_before_60",
      "event_free_through_60", "fixed_feature_count"
    ),
    value = c(
      nrow(data), sum(data$event_5y == 1L),
      sum(data$event_5y == 0L & data$time_5y < HORIZON_MONTHS),
      sum(data$event_5y == 0L & data$time_5y >= HORIZON_MONTHS),
      length(FIXED_FEATURES)
    ), stringsAsFactors = FALSE
  )
  write_csv_safe(cohort_flow, file.path(run_dir, "01_cohort_flow.csv"))

  n <- nrow(data)
  model_names <- names(MODEL_ROLES)
  prediction_cube <- array(
    NA_real_, dim = c(n, length(model_names), config$repeats),
    dimnames = list(NULL, model_names, paste0("repeat_", seq_len(config$repeats)))
  )
  repeat_metric_rows <- list()
  partition_rows <- list()
  partition_counter <- 0L

  for (repeat_id in seq_len(config$repeats)) {
    log_message("Cross-fitting repeat ", repeat_id, "/", config$repeats, ".")
    fold_id <- make_stratified_folds(
      data$time_5y, data$event_5y, config$folds,
      config$seed + repeat_id * 10000L
    )
    repeat_predictions <- matrix(
      NA_real_, nrow = n, ncol = length(model_names),
      dimnames = list(NULL, model_names)
    )
    for (fold in seq_len(config$folds)) {
      started <- proc.time()["elapsed"]
      assessment_index <- which(fold_id == fold)
      training_index <- which(fold_id != fold)
      log_message(
        "  Fold ", fold, "/", config$folds, ": train n=", length(training_index),
        ", assess n=", length(assessment_index), "."
      )
      preprocessing <- fit_preprocessing(data[training_index, FIXED_FEATURES, drop = FALSE])
      training_x <- apply_preprocessing(
        data[training_index, FIXED_FEATURES, drop = FALSE], preprocessing
      )
      assessment_x <- apply_preprocessing(
        data[assessment_index, FIXED_FEATURES, drop = FALSE], preprocessing
      )
      training_model_data <- cbind(
        data.frame(
          time_5y = data$time_5y[training_index],
          event_5y = data$event_5y[training_index],
          Weight = data$Weight[training_index], check.names = FALSE
        ), training_x
      )
      fit_seed <- config$seed + repeat_id * 1000L + fold
      fit <- fit_models(training_model_data, config, fit_seed)
      if (fit$xgb_fit_attempt > 1L) {
        log_message(
          "    XGBoost-Cox finite-margin retry succeeded on attempt ",
          fit$xgb_fit_attempt, " with seed ", fit$xgb_seed_used, "."
        )
      }
      risks <- score_models(fit, assessment_x, config)
      for (model in model_names) {
        repeat_predictions[assessment_index, model] <- risks[[model]]
      }
      elapsed <- unname(proc.time()["elapsed"] - started)
      partition_counter <- partition_counter + 1L
      partition_rows[[partition_counter]] <- data.frame(
        repeat_id = repeat_id, fold = fold,
        training_n = length(training_index), assessment_n = length(assessment_index),
        training_events = sum(data$event_5y[training_index]),
        assessment_events = sum(data$event_5y[assessment_index]),
        training_early_censored = sum(
          data$event_5y[training_index] == 0L &
            data$time_5y[training_index] < HORIZON_MONTHS
        ),
        assessment_early_censored = sum(
          data$event_5y[assessment_index] == 0L &
            data$time_5y[assessment_index] < HORIZON_MONTHS
        ),
        xgb_fit_attempt = fit$xgb_fit_attempt,
        xgb_seed_used = fit$xgb_seed_used,
        xgb_training_margin_min = fit$xgb_training_margin_min,
        xgb_training_margin_max = fit$xgb_training_margin_max,
        xgb_weight_scale = fit$xgb_weight_scale,
        xgb_normalized_weight_min = fit$xgb_normalized_weight_min,
        xgb_normalized_weight_max = fit$xgb_normalized_weight_max,
        elapsed_seconds = elapsed, status = "PASS",
        stringsAsFactors = FALSE
      )
      write_csv_safe(
        do.call(rbind, partition_rows),
        file.path(run_dir, "01_cv_partition_audit.csv")
      )
      rm(
        preprocessing, training_x, assessment_x, training_model_data,
        fit, risks
      )
      invisible(gc())
    }
    if (anyNA(repeat_predictions)) {
      stop("A repeated cross-fitting prediction matrix is incomplete.", call. = FALSE)
    }
    prediction_cube[, , repeat_id] <- repeat_predictions
    repeat_risks <- lapply(model_names, function(model) repeat_predictions[, model])
    names(repeat_risks) <- model_names
    current_metrics <- evaluate_models_point(
      data$time_5y, data$event_5y, repeat_risks, NULL,
      paste0("REPEAT_", repeat_id, "_UNWEIGHTED_OOF")
    )
    current_metrics$repeat_id <- repeat_id
    repeat_metric_rows[[repeat_id]] <- current_metrics
    write_csv_safe(
      do.call(rbind, repeat_metric_rows),
      file.path(run_dir, "01_repeat_metrics.csv")
    )
    rm(repeat_predictions, repeat_risks, current_metrics)
    invisible(gc())
  }

  consensus <- apply(prediction_cube, c(1, 2), mean)
  if (is.null(dim(consensus))) {
    consensus <- matrix(consensus, ncol = length(model_names),
                        dimnames = list(NULL, model_names))
  }
  risks <- lapply(model_names, function(model) consensus[, model])
  names(risks) <- model_names
  rm(consensus)

  log_message("Computing primary participant-bootstrap confidence intervals.")
  primary_metrics <- bootstrap_repeated_metrics(
    data$time_5y, data$event_5y, prediction_cube,
    config$bootstrap_reps, config$seed + 700000L, log_message
  )
  weighted_sensitivity <- evaluate_repeated_point(
    data$time_5y, data$event_5y, prediction_cube, data$Weight,
    "NHANES_WEIGHTED_SENSITIVITY_REPEATED_OOF_MEAN"
  )
  weighted_sensitivity$ci_lower <- NA_real_
  weighted_sensitivity$ci_upper <- NA_real_
  weighted_sensitivity$bootstrap_reps_requested <- 0L
  weighted_sensitivity$bootstrap_reps_successful <- 0L
  all_metrics <- rbind(primary_metrics, weighted_sensitivity)
  write_csv_safe(all_metrics, file.path(run_dir, "01_internal_metrics.csv"))

  prediction_qc <- make_prediction_qc(risks)
  write_csv_safe(prediction_qc, file.path(run_dir, "01_prediction_qc.csv"))
  calibration <- make_calibration_groups(data$time_5y, data$event_5y, risks)
  write_csv_safe(calibration, file.path(run_dir, "01_calibration_groups.csv"))
  roc <- make_repeated_roc_curves(
    data$time_5y, data$event_5y, prediction_cube
  )
  pr <- make_repeated_pr_curves(
    data$time_5y, data$event_5y, prediction_cube
  )
  write_csv_safe(roc$curve, file.path(run_dir, "01_roc_60_ipcw_curve.csv"))
  write_csv_safe(roc$qc, file.path(run_dir, "01_roc_60_ipcw_qc.csv"))
  write_csv_safe(pr$curve, file.path(run_dir, "01_pr_60_ipcw_curve.csv"))
  write_csv_safe(pr$qc, file.path(run_dir, "01_pr_60_ipcw_qc.csv"))

  method_manifest <- data.frame(
    field = c(
      "analysis_role", "horizon_months", "feature_set", "feature_selection",
      "hyperparameter_tuning", "resampling", "fold_preprocessing",
      "primary_auc", "primary_average_precision", "primary_brier",
      "primary_calibration",
      "primary_inference", "weighted_sensitivity", "external_validation_role",
      "xgb_numerical_stability", "xgb_training_weight_normalization",
      "participant_rows_written", "participant_predictions_written",
      "figure5_axis_correction"
    ),
    value = c(
      "post_selection_censoring_aware_internal_sensitivity",
      as.character(HORIZON_MONTHS), paste(FIXED_FEATURES, collapse = "|"),
      "none_frozen_12_predictors", "none_fixed_FT01_parameters",
      paste0(config$folds, "_fold_x_", config$repeats, "_repeats"),
      "estimated_within_each_training_fold_only",
      "cumulative_dynamic_ipcw_at_60_months",
      "right_step_cumulative_dynamic_ipcw_average_precision_at_60_months",
      "ipcw_brier_at_60_months", "grouped_kaplan_meier",
      paste0(config$bootstrap_reps, "_participant_bootstrap_mean_across_repeats"),
      "NHANES_examination_weight_point_estimates_only",
      "HRS_remains_primary_external_validation",
      "single_thread_prespecified_same_hyperparameter_seed_retries",
      "divide_by_training_fold_mean_preserve_relative_weights",
      "FALSE", "FALSE",
      "x_axis_is_false_positive_rate_ascending_0_to_1"
    ), stringsAsFactors = FALSE
  )
  write_csv_safe(method_manifest, file.path(run_dir, "01_method_manifest.csv"))

  log_message("Creating standalone and composite publication figures.")
  figure_dir <- file.path(run_dir, "figures")
  p_roc <- plot_roc(roc$curve, all_metrics)
  p_pr <- plot_pr(pr$curve, all_metrics)
  p_cal <- plot_calibration(calibration)
  p_disc <- plot_discrimination(all_metrics)
  composite <- (p_roc | p_pr) / (p_cal | p_disc)
  paths <- c(
    save_plot_pair(p_roc, figure_dir, "Figure_IV01_ROC_IPCW", 8.2, 7.0),
    save_plot_pair(p_pr, figure_dir, "Figure_IV02_PR_IPCW", 8.2, 7.0),
    save_plot_pair(p_cal, figure_dir, "Figure_IV03_Calibration_KM", 8.2, 7.0),
    save_plot_pair(p_disc, figure_dir, "Figure_IV04_Performance", 7.6, 7.0),
    save_plot_pair(
      composite, figure_dir, "Figure_IV05_InternalValidation_Composite",
      16.5, 14.2
    )
  )
  figure_manifest <- data.frame(
    file = substring(paths, nchar(run_dir) + 2L),
    bytes = file.info(paths)$size,
    md5 = unname(tools::md5sum(paths)), stringsAsFactors = FALSE
  )
  write_csv_safe(figure_manifest, file.path(run_dir, "01_figure_manifest.csv"))

  run_summary <- data.frame(
    version = IV01_VERSION, mode = config$mode,
    input_csv = if (identical(config$mode, "REAL")) normalizePath(
      config$input_csv, winslash = "/", mustWork = TRUE
    ) else "SYNTHETIC_IN_MEMORY",
    input_md5 = if (identical(config$mode, "REAL")) {
      unname(tools::md5sum(config$input_csv))
    } else "NOT_APPLICABLE",
    n = nrow(data), events_5y = sum(data$event_5y),
    early_censored = sum(data$event_5y == 0L & data$time_5y < HORIZON_MONTHS),
    weight_source = weight_source, folds = config$folds, repeats = config$repeats,
    bootstrap_reps = config$bootstrap_reps, threads = config$threads,
    xgb_retry_folds = sum(vapply(
      partition_rows, function(x) x$xgb_fit_attempt[1L] > 1L, logical(1)
    )),
    xgb_max_fit_attempt = max(vapply(
      partition_rows, function(x) x$xgb_fit_attempt[1L], integer(1)
    )),
    fixed_models = paste(names(MODEL_ROLES), collapse = "|"),
    row_level_output_created = FALSE, stringsAsFactors = FALSE
  )
  write_csv_safe(run_summary, file.path(run_dir, "01_run_summary.csv"))

  write_status(
    run_dir, "PASS_INTERNAL_IPCW_PR_CREATED",
    paste0(
      "Censoring-aware repeated cross-fitted aggregate metrics, IPCW PR, ",
      "and figures created"
    )
  )
  log_message("PASS_INTERNAL_IPCW_PR_CREATED")
  log_message("Run directory: ", normalizePath(run_dir, winslash = "/", mustWork = TRUE))
  # Build the manifest last so the final status and final log entries are hashed,
  # and do not write anything else into the run directory afterwards.
  write_csv_safe(make_output_manifest(run_dir), file.path(run_dir, "01_output_manifest.csv"))
  invisible(run_dir)
}

if (!identical(toupper(Sys.getenv("IV01_DEFINE_ONLY", unset = "FALSE")),
               "TRUE")) {
  run_dir <- make_unique_run_dir(CONFIG$output_root)
  log_message <- make_logger(run_dir)
  write_status(run_dir, "RUNNING", "IV-01 started")

  tryCatch(
    run_iv01(CONFIG, run_dir, log_message),
    error = function(error) {
      write_status(run_dir, "FAILED_SAFE", conditionMessage(error))
      log_message("FAILED_SAFE: ", conditionMessage(error))
      stop(error)
    }
  )
}
