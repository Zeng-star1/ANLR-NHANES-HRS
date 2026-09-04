# =============================================================================
# FT-01: Freeze the prespecified 12-feature NHANES model for external validation
# =============================================================================
#
# Purpose
#   Refit the already selected legacy 12-feature model on the complete cleaned
#   NHANES development cohort and create a deployment-only model package.
#
# Scientific boundary
#   - No feature selection.
#   - No hyperparameter tuning.
#   - No HRS data are read.
#   - HRS-derived preprocessing is impossible: all preprocessing parameters are
#     estimated here from NHANES and stored in the frozen package.
#   - No participant-level predictions or identifiers are written.
#
# Run this script manually in RStudio. It creates a new timestamped directory;
# it never overwrites the cleaned NHANES input or an earlier freeze.
# =============================================================================

options(stringsAsFactors = FALSE, warn = 1)

FT_VERSION <- "FT01_NHANES_LEGACY12_FREEZE_V1"
HORIZON_MONTHS <- 60
EXPECTED_N <- 12646L
EXPECTED_EVENTS_5Y <- 734L
RANDOM_SEED <- 20260815L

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

env_or_default <- function(name, default) {
  value <- Sys.getenv(name, unset = "")
  if (nzchar(value)) value else default
}

CONFIG <- list(
  input_csv = env_or_default(
    "NHANES_FREEZE_INPUT_CSV",
    paste0(
      "",
      "\u673a\u5668\u5b66\u4e60/",
      "\u524d\u5217\u817a\u764c\u786e\u8bca\u65f6\u95f4.csv"
    )
  ),
  output_root = env_or_default(
    "NHANES_FREEZE_OUTPUT_ROOT",
    paste0(
      "",
      "\u673a\u5668\u5b66\u4e60/",
      "OUTPUT_ANLR_5yr_FINAL/FROZEN_EXTERNAL_VALIDATION_V1"
    )
  ),
  expected_n = EXPECTED_N,
  expected_events_5y = EXPECTED_EVENTS_5Y,
  horizon_months = HORIZON_MONTHS,
  seed = RANDOM_SEED,
  rsf_num_trees = 300L,
  rsf_mtry = 3L,
  rsf_min_node_size = 15L,
  spline_df = 4L,
  xgb_nrounds = 300L,
  xgb_max_depth = 4L,
  xgb_eta = 0.03,
  xgb_subsample = 0.85,
  xgb_colsample_bytree = 0.85
)

required_packages <- c("readr", "survival", "ranger", "xgboost")

check_packages <- function(packages) {
  missing_packages <- packages[
    !vapply(packages, requireNamespace, logical(1), quietly = TRUE)
  ]
  if (length(missing_packages) > 0L) {
    stop(
      "Required R packages are not installed: ",
      paste(missing_packages, collapse = ", "),
      ". Install them in RStudio, then rerun FT-01.",
      call. = FALSE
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

  stem <- paste0("freeze_", format(Sys.time(), "%Y%m%d_%H%M%S"))
  candidate <- file.path(output_root, stem)
  suffix <- 0L
  while (dir.exists(candidate)) {
    suffix <- suffix + 1L
    candidate <- file.path(output_root, sprintf("%s_%02d", stem, suffix))
  }

  ok <- dir.create(candidate, recursive = FALSE, showWarnings = FALSE)
  if (!ok || !dir.exists(candidate)) {
    stop("Could not create new run directory: ", candidate, call. = FALSE)
  }
  normalizePath(candidate, winslash = "/", mustWork = TRUE)
}

new_logger <- function(log_path) {
  force(log_path)
  function(...) {
    message_text <- paste0(...)
    line <- paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S %z"), " | ", message_text)
    cat(line, "\n")
    cat(line, "\n", file = log_path, append = TRUE)
    invisible(line)
  }
}

write_status <- function(run_dir, status, detail = "") {
  status_lines <- c(
    paste0("STATUS=", status),
    paste0("VERSION=", FT_VERSION),
    paste0("TIME=", format(Sys.time(), "%Y-%m-%d %H:%M:%S %z")),
    paste0("DETAIL=", gsub("[\r\n]+", " ", detail))
  )
  writeLines(status_lines, file.path(run_dir, "01_run_status.txt"), useBytes = TRUE)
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
      stop(
        "Variable '", variable_name,
        "' contains nonnumeric nonmissing values; refusing implicit recoding.",
        call. = FALSE
      )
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
      stop(
        "Required column '", canonical, "' was not found. Accepted names: ",
        paste(candidates, collapse = ", "),
        call. = FALSE
      )
    }
    return(data)
  }

  exact <- matched[matched == canonical]
  if (length(exact) == 1L) matched <- exact
  if (length(matched) != 1L) {
    stop(
      "Ambiguous columns for '", canonical, "': ",
      paste(matched, collapse = ", "),
      call. = FALSE
    )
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

  weight_names <- names(data)[
    tolower(names(data)) %in% tolower(c("Weight", "weight"))
  ]
  if (length(weight_names) > 1L) {
    stop("Multiple Weight columns were found.", call. = FALSE)
  }

  weight_source <- NULL
  if (length(weight_names) == 1L) {
    names(data)[names(data) == weight_names] <- "Weight"
    weight_source <- "Weight_existing"
  } else {
    data <- resolve_and_rename(
      data, "WTMEC2YR", c("wtmec2yr"), required = TRUE
    )
    data$WTMEC2YR <- strict_numeric(data$WTMEC2YR, "WTMEC2YR")
    data$Weight <- data$WTMEC2YR / 6
    weight_source <- "WTMEC2YR_divided_by_6"
  }

  attr(data, "weight_source") <- weight_source
  data
}

validate_and_build_outcome <- function(data, config) {
  n_rows <- nrow(data)
  if (n_rows != config$expected_n) {
    stop(
      "NHANES row-count audit failed: expected ", config$expected_n,
      ", observed ", n_rows, ". No freeze was created.",
      call. = FALSE
    )
  }

  data$mortstat <- strict_numeric(data$mortstat, "mortstat")
  data$permth_int <- strict_numeric(data$permth_int, "permth_int")
  data$Weight <- strict_numeric(data$Weight, "Weight")

  if (anyNA(data$mortstat) || any(!data$mortstat %in% c(0, 1))) {
    stop("mortstat must be complete and coded only 0/1.", call. = FALSE)
  }
  if (anyNA(data$permth_int) || any(!is.finite(data$permth_int)) ||
      any(data$permth_int <= 0)) {
    stop("permth_int must be complete, finite, and greater than zero.", call. = FALSE)
  }
  if (anyNA(data$Weight) || any(!is.finite(data$Weight)) ||
      any(data$Weight <= 0)) {
    stop("Weight must be complete, finite, and strictly positive.", call. = FALSE)
  }

  data$time_5y <- pmin(data$permth_int, config$horizon_months)
  data$event_5y <- as.integer(
    data$mortstat == 1 & data$permth_int <= config$horizon_months
  )

  observed_events <- sum(data$event_5y)
  if (observed_events != config$expected_events_5y) {
    stop(
      "Five-year event-count audit failed: expected ",
      config$expected_events_5y, ", observed ", observed_events,
      ". No freeze was created.",
      call. = FALSE
    )
  }

  data
}

deterministic_mode <- function(x) {
  observed <- x[!is.na(x)]
  if (length(observed) == 0L) {
    stop("Cannot estimate a categorical mode from an all-missing variable.", call. = FALSE)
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
    finite_bad <- !is.na(x) & !is.finite(x)
    if (any(finite_bad)) {
      stop("Variable '", variable, "' contains nonfinite values.", call. = FALSE)
    }
    if (all(is.na(x))) {
      stop("Variable '", variable, "' is entirely missing.", call. = FALSE)
    }

    median_value <- stats::median(x, na.rm = TRUE)
    imputed <- x
    imputed[is.na(imputed)] <- median_value
    bounds <- stats::quantile(
      imputed, probs = c(0.01, 0.99), na.rm = TRUE,
      names = FALSE, type = 7
    )
    winsorized <- pmin(pmax(imputed, bounds[1]), bounds[2])
    center_value <- mean(winsorized)
    scale_value <- stats::sd(winsorized)
    if (!is.finite(scale_value) || scale_value <= sqrt(.Machine$double.eps)) {
      stop(
        "Variable '", variable,
        "' has zero or invalid variance after frozen preprocessing.",
        call. = FALSE
      )
    }

    continuous[[variable]] <- list(
      median = unname(median_value),
      lower_p01 = unname(bounds[1]),
      upper_p99 = unname(bounds[2]),
      center = unname(center_value),
      scale = unname(scale_value),
      n_missing = sum(is.na(x)),
      quantile_type = 7L
    )
  }

  for (variable in names(CATEGORICAL_SPEC)) {
    x <- strict_numeric(data[[variable]], variable)
    noninteger <- !is.na(x) & abs(x - round(x)) > sqrt(.Machine$double.eps)
    if (any(noninteger)) {
      stop("Categorical variable '", variable, "' contains noninteger values.", call. = FALSE)
    }
    x <- as.integer(round(x))

    allowed <- CATEGORICAL_SPEC[[variable]]$levels
    unexpected <- sort(unique(x[!is.na(x) & !x %in% allowed]))
    if (length(unexpected) > 0L) {
      stop(
        "Categorical variable '", variable, "' contains unexpected codes: ",
        paste(unexpected, collapse = ", "),
        call. = FALSE
      )
    }

    categorical[[variable]] <- list(
      mode = deterministic_mode(x),
      levels = allowed,
      reference = CATEGORICAL_SPEC[[variable]]$reference,
      n_missing = sum(is.na(x))
    )
  }

  list(
    version = "NHANES_MEDIAN_P01_P99_ZSCORE_FIXED_DUMMIES_V1",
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
    stop(
      "Scoring data are missing frozen features: ",
      paste(missing_features, collapse = ", "),
      call. = FALSE
    )
  }

  output <- matrix(
    NA_real_, nrow = nrow(data), ncol = length(preprocessing$model_columns),
    dimnames = list(NULL, preprocessing$model_columns)
  )

  for (variable in preprocessing$continuous_features) {
    parameters <- preprocessing$continuous[[variable]]
    x <- strict_numeric(data[[variable]], variable)
    if (any(!is.na(x) & !is.finite(x))) {
      stop("Scoring variable '", variable, "' contains nonfinite values.", call. = FALSE)
    }
    x[is.na(x)] <- parameters$median
    x <- pmin(pmax(x, parameters$lower_p01), parameters$upper_p99)
    output[, variable] <- (x - parameters$center) / parameters$scale
  }

  for (variable in preprocessing$categorical_features) {
    parameters <- preprocessing$categorical[[variable]]
    x <- strict_numeric(data[[variable]], variable)
    if (any(!is.na(x) & abs(x - round(x)) > sqrt(.Machine$double.eps))) {
      stop("Scoring variable '", variable, "' contains noninteger codes.", call. = FALSE)
    }
    x <- as.integer(round(x))
    unexpected <- sort(unique(x[!is.na(x) & !x %in% parameters$levels]))
    if (length(unexpected) > 0L) {
      stop(
        "Scoring variable '", variable, "' contains unexpected codes: ",
        paste(unexpected, collapse = ", "),
        call. = FALSE
      )
    }
    x[is.na(x)] <- parameters$mode

    nonreference <- setdiff(parameters$levels, parameters$reference)
    for (level in nonreference) {
      column <- paste0(variable, "__", level)
      output[, column] <- as.numeric(x == level)
    }
  }

  output <- as.data.frame(output, check.names = FALSE)
  if (!identical(names(output), preprocessing$model_columns)) {
    stop("Frozen model-matrix schema was not reproduced exactly.", call. = FALSE)
  }
  if (anyNA(output) || any(!vapply(output, function(x) all(is.finite(x)), logical(1)))) {
    stop("Frozen preprocessing produced missing or nonfinite model values.", call. = FALSE)
  }
  output
}

quote_names <- function(x) paste0("`", gsub("`", "", x, fixed = TRUE), "`")

make_formula <- function(response, terms) {
  formula <- stats::as.formula(
    paste(response, "~", paste(terms, collapse = " + ")),
    env = parent.frame()
  )
  formula
}

baseline_hazard_at <- function(cox_fit, horizon) {
  hazards <- survival::basehaz(cox_fit, centered = FALSE)
  eligible <- which(hazards$time <= horizon)
  if (length(eligible) == 0L) {
    stop("Cox model has no event time at or before the prediction horizon.", call. = FALSE)
  }
  value <- hazards$hazard[max(eligible)]
  if (!is.finite(value) || value < 0) {
    stop("Invalid Cox baseline cumulative hazard at the horizon.", call. = FALSE)
  }
  unname(value)
}

predict_cox_risk <- function(cox_fit, h0_horizon, model_data) {
  prediction_terms <- stats::delete.response(cox_fit$terms)
  design <- stats::model.matrix(
    prediction_terms,
    data = model_data,
    xlev = cox_fit$xlevels
  )
  coefficients <- stats::coef(cox_fit)
  missing_columns <- setdiff(names(coefficients), colnames(design))
  if (length(missing_columns) > 0L) {
    stop(
      "Frozen Cox design matrix is missing coefficient columns: ",
      paste(missing_columns, collapse = ", "),
      call. = FALSE
    )
  }
  design <- design[, names(coefficients), drop = FALSE]
  lp <- as.numeric(design %*% coefficients)
  risk <- -expm1(-h0_horizon * exp(pmin(lp, 700)))
  risk <- pmin(pmax(risk, 0), 1)
  if (any(!is.finite(risk))) stop("Cox prediction produced nonfinite risk.", call. = FALSE)
  risk
}

predict_rsf_risk <- function(rsf_fit, model_data, horizon) {
  prediction <- predict(rsf_fit, data = model_data, num.threads = 1L)
  times <- prediction$unique.death.times
  eligible <- which(times <= horizon)
  if (length(eligible) == 0L) {
    stop("RSF has no event time at or before the prediction horizon.", call. = FALSE)
  }
  index <- max(eligible)
  risk <- 1 - prediction$survival[, index]
  risk <- pmin(pmax(as.numeric(risk), 0), 1)
  if (any(!is.finite(risk))) stop("RSF prediction produced nonfinite risk.", call. = FALSE)
  risk
}

estimate_xgb_breslow_baseline <- function(
    booster, model_matrix, time, event, weight, horizon) {
  dmatrix <- xgboost::xgb.DMatrix(data = model_matrix)
  raw_margin <- as.numeric(predict(booster, dmatrix, outputmargin = TRUE))
  if (any(!is.finite(raw_margin))) {
    stop("XGBoost-Cox produced a nonfinite training margin.", call. = FALSE)
  }

  # The Cox partial likelihood is invariant to an additive margin shift. Using
  # the maximum training margin as the stored center keeps exp(margin-center)
  # at or below one and prevents the overflow that invalidated the legacy
  # XGBoost absolute-risk output.
  margin_center <- max(raw_margin)
  relative_risk <- exp(raw_margin - margin_center)
  event_times <- sort(unique(time[event == 1 & time <= horizon]))
  if (length(event_times) == 0L) {
    stop("XGBoost-Cox has no event at or before the prediction horizon.", call. = FALSE)
  }

  cumulative_hazard <- numeric(length(event_times))
  running_hazard <- 0
  for (index in seq_along(event_times)) {
    event_time <- event_times[index]
    weighted_event_count <- sum(weight[event == 1 & time == event_time])
    weighted_risk_sum <- sum(weight[time >= event_time] * relative_risk[time >= event_time])
    if (!is.finite(weighted_event_count) || weighted_event_count <= 0 ||
        !is.finite(weighted_risk_sum) || weighted_risk_sum <= 0) {
      stop(
        "Invalid weighted Breslow risk set for XGBoost-Cox at month ",
        event_time, ".",
        call. = FALSE
      )
    }
    running_hazard <- running_hazard + weighted_event_count / weighted_risk_sum
    cumulative_hazard[index] <- running_hazard
  }

  baseline_table <- data.frame(
    time = event_times,
    cumulative_hazard = cumulative_hazard,
    stringsAsFactors = FALSE
  )
  eligible <- which(baseline_table$time <= horizon)
  h0_horizon <- baseline_table$cumulative_hazard[max(eligible)]
  if (!is.finite(h0_horizon) || h0_horizon <= 0) {
    stop("Invalid XGBoost-Cox baseline cumulative hazard at 60 months.", call. = FALSE)
  }

  list(
    method = "weighted_breslow_on_centered_xgboost_cox_margin",
    margin_center = margin_center,
    baseline_table = baseline_table,
    h0_60 = unname(h0_horizon)
  )
}

predict_xgb_cox_risk <- function(booster, model_data, baseline, horizon) {
  if (horizon != 60 || is.null(baseline$h0_60)) {
    eligible <- which(baseline$baseline_table$time <= horizon)
    h0_horizon <- if (length(eligible) == 0L) {
      0
    } else {
      baseline$baseline_table$cumulative_hazard[max(eligible)]
    }
  } else {
    h0_horizon <- baseline$h0_60
  }

  model_matrix <- as.matrix(model_data[, MODEL_COLUMNS, drop = FALSE])
  raw_margin <- as.numeric(predict(
    booster,
    xgboost::xgb.DMatrix(data = model_matrix),
    outputmargin = TRUE
  ))
  if (any(!is.finite(raw_margin))) {
    stop("XGBoost-Cox produced a nonfinite scoring margin.", call. = FALSE)
  }
  if (h0_horizon == 0) return(rep(0, length(raw_margin)))

  log_cumulative_hazard <- log(h0_horizon) + raw_margin - baseline$margin_center
  cumulative_hazard <- exp(pmin(log_cumulative_hazard, log(.Machine$double.xmax)))
  risk <- -expm1(-cumulative_hazard)
  risk <- pmin(pmax(as.numeric(risk), 0), 1)
  if (any(!is.finite(risk))) {
    stop("XGBoost-Cox absolute-risk conversion produced nonfinite values.", call. = FALSE)
  }
  risk
}

sanitize_cox <- function(fit) {
  row_payload_fields <- c(
    "linear.predictors", "residuals", "weights", "y", "x", "model",
    "na.action", "influence"
  )
  for (field in intersect(row_payload_fields, names(fit))) fit[[field]] <- NULL
  if (!is.null(fit$terms)) environment(fit$terms) <- baseenv()
  if (!is.null(fit$formula) && inherits(fit$formula, "formula")) {
    environment(fit$formula) <- baseenv()
  }
  fit$call <- NULL
  fit
}

sanitize_rsf <- function(fit) {
  row_payload_fields <- c(
    "predictions", "survival", "chf", "case.weights", "weights",
    "inbag.counts"
  )
  for (field in intersect(row_payload_fields, names(fit))) fit[[field]] <- NULL
  if (!is.null(fit$formula) && inherits(fit$formula, "formula")) {
    environment(fit$formula) <- baseenv()
  }
  if (!is.null(fit$terms)) environment(fit$terms) <- baseenv()
  fit
}

fit_frozen_models <- function(model_data, config) {
  linear_formula <- make_formula(
    "survival::Surv(time_5y, event_5y)", quote_names(MODEL_COLUMNS)
  )
  spline_terms <- c(
    paste0("splines::ns(`ANLR`, df = ", config$spline_df, ")"),
    quote_names(setdiff(MODEL_COLUMNS, "ANLR"))
  )
  spline_formula <- make_formula(
    "survival::Surv(time_5y, event_5y)", spline_terms
  )
  rsf_formula <- make_formula(
    "survival::Surv(time_5y, event_5y)", quote_names(MODEL_COLUMNS)
  )

  cox_linear <- survival::coxph(
    formula = linear_formula,
    data = model_data,
    weights = Weight,
    ties = "breslow",
    robust = FALSE,
    model = FALSE,
    x = FALSE,
    y = FALSE,
    control = survival::coxph.control(iter.max = 100)
  )
  if (isTRUE(cox_linear$fail) || any(!is.finite(stats::coef(cox_linear)))) {
    stop("Cox linear model failed to converge to finite coefficients.", call. = FALSE)
  }

  cox_spline <- survival::coxph(
    formula = spline_formula,
    data = model_data,
    weights = Weight,
    ties = "breslow",
    robust = FALSE,
    model = FALSE,
    x = FALSE,
    y = FALSE,
    control = survival::coxph.control(iter.max = 100)
  )
  if (isTRUE(cox_spline$fail) || any(!is.finite(stats::coef(cox_spline)))) {
    stop("Cox spline model failed to converge to finite coefficients.", call. = FALSE)
  }

  rsf_data <- model_data[, c("time_5y", "event_5y", MODEL_COLUMNS), drop = FALSE]
  set.seed(config$seed)
  rsf <- ranger::ranger(
    formula = rsf_formula,
    data = rsf_data,
    num.trees = config$rsf_num_trees,
    mtry = config$rsf_mtry,
    min.node.size = config$rsf_min_node_size,
    splitrule = "logrank",
    replace = TRUE,
    sample.fraction = 1,
    case.weights = model_data$Weight,
    importance = "none",
    seed = config$seed,
    num.threads = 1L,
    write.forest = TRUE,
    keep.inbag = FALSE,
    respect.unordered.factors = "order",
    verbose = FALSE
  )
  if (is.null(rsf$forest)) stop("RSF fit did not retain a prediction forest.", call. = FALSE)

  xgb_matrix <- as.matrix(model_data[, MODEL_COLUMNS, drop = FALSE])
  xgb_label <- ifelse(
    model_data$event_5y == 1,
    model_data$time_5y,
    -model_data$time_5y
  )
  xgb_training <- xgboost::xgb.DMatrix(
    data = xgb_matrix,
    label = xgb_label,
    weight = model_data$Weight
  )
  set.seed(config$seed)
  xgb_cox <- xgboost::xgb.train(
    params = list(
      objective = "survival:cox",
      eval_metric = "cox-nloglik",
      max_depth = config$xgb_max_depth,
      eta = config$xgb_eta,
      subsample = config$xgb_subsample,
      colsample_bytree = config$xgb_colsample_bytree,
      seed = config$seed,
      nthread = 1L
    ),
    data = xgb_training,
    nrounds = config$xgb_nrounds,
    verbose = 0
  )
  if (!inherits(xgb_cox, "xgb.Booster")) {
    stop("XGBoost-Cox did not return a deployable xgb.Booster.", call. = FALSE)
  }

  xgb_baseline <- estimate_xgb_breslow_baseline(
    booster = xgb_cox,
    model_matrix = xgb_matrix,
    time = model_data$time_5y,
    event = model_data$event_5y,
    weight = model_data$Weight,
    horizon = config$horizon_months
  )

  h0_linear <- baseline_hazard_at(cox_linear, config$horizon_months)
  h0_spline <- baseline_hazard_at(cox_spline, config$horizon_months)

  list(
    models = list(
      rsf_primary = sanitize_rsf(rsf),
      cox_linear_secondary = sanitize_cox(cox_linear),
      cox_spline_supportive = sanitize_cox(cox_spline),
      xgb_cox_exploratory = xgb_cox
    ),
    h0 = list(
      cox_linear_secondary = h0_linear,
      cox_spline_supportive = h0_spline
    ),
    xgb_baseline = xgb_baseline,
    formulas = list(
      rsf_primary = paste(deparse(rsf_formula), collapse = " "),
      cox_linear_secondary = paste(deparse(linear_formula), collapse = " "),
      cox_spline_supportive = paste(deparse(spline_formula), collapse = " "),
      xgb_cox_exploratory = "XGBoost survival:cox on the fixed model columns"
    )
  )
}

score_frozen_artifact <- function(artifact, new_data) {
  model_data <- apply_preprocessing(new_data, artifact$preprocessing)
  list(
    rsf_primary = predict_rsf_risk(
      artifact$models$rsf_primary, model_data, artifact$metadata$horizon_months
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
    xgb_cox_exploratory = predict_xgb_cox_risk(
      artifact$models$xgb_cox_exploratory,
      model_data,
      artifact$xgb_cox_breslow_baseline,
      artifact$metadata$horizon_months
    )
  )
}

make_preprocessing_summary <- function(preprocessing) {
  continuous_rows <- do.call(rbind, lapply(
    preprocessing$continuous_features,
    function(variable) {
      p <- preprocessing$continuous[[variable]]
      data.frame(
        feature = variable,
        type = "continuous",
        n_missing_nhanes = p$n_missing,
        imputation = "median",
        imputation_value = p$median,
        lower_p01 = p$lower_p01,
        upper_p99 = p$upper_p99,
        center = p$center,
        scale = p$scale,
        allowed_levels = NA_character_,
        reference_level = NA_character_,
        stringsAsFactors = FALSE
      )
    }
  ))

  categorical_rows <- do.call(rbind, lapply(
    preprocessing$categorical_features,
    function(variable) {
      p <- preprocessing$categorical[[variable]]
      data.frame(
        feature = variable,
        type = "categorical",
        n_missing_nhanes = p$n_missing,
        imputation = "deterministic_mode",
        imputation_value = p$mode,
        lower_p01 = NA_real_,
        upper_p99 = NA_real_,
        center = NA_real_,
        scale = NA_real_,
        allowed_levels = paste(p$levels, collapse = "|"),
        reference_level = as.character(p$reference),
        stringsAsFactors = FALSE
      )
    }
  ))

  rbind(continuous_rows, categorical_rows)
}

make_risk_distribution <- function(risks) {
  probabilities <- c(0, 0.01, 0.05, 0.25, 0.50, 0.75, 0.95, 0.99, 1)
  do.call(rbind, lapply(names(risks), function(model_name) {
    values <- risks[[model_name]]
    quantiles <- stats::quantile(
      values, probs = probabilities, names = FALSE, type = 7, na.rm = TRUE
    )
    rbind(
      data.frame(
        model = model_name,
        statistic = paste0("q", sprintf("%03d", round(probabilities * 1000))),
        value = as.numeric(quantiles),
        interpretation = "apparent_NHANES_refit_distribution_not_validation",
        stringsAsFactors = FALSE
      ),
      data.frame(
        model = model_name,
        statistic = c("mean", "sd"),
        value = c(mean(values), stats::sd(values)),
        interpretation = "apparent_NHANES_refit_distribution_not_validation",
        stringsAsFactors = FALSE
      )
    )
  }))
}

make_model_summary <- function(fit_result, config, n_rows, n_events) {
  data.frame(
    model = c(
      "rsf_primary", "cox_linear_secondary", "cox_spline_supportive",
      "xgb_cox_exploratory"
    ),
    role = c("primary", "secondary", "supportive", "exploratory_external_validation"),
    n_nhanes = n_rows,
    events_5y_nhanes = n_events,
    horizon_months = config$horizon_months,
    feature_selection = "none_fixed_legacy12",
    tuning = "none_fixed_parameters",
    formula = unlist(fit_result$formulas, use.names = FALSE),
    h0_60 = c(
      NA_real_,
      fit_result$h0$cox_linear_secondary,
      fit_result$h0$cox_spline_supportive,
      fit_result$xgb_baseline$h0_60
    ),
    rsf_num_trees = c(config$rsf_num_trees, NA_integer_, NA_integer_, NA_integer_),
    rsf_mtry = c(config$rsf_mtry, NA_integer_, NA_integer_, NA_integer_),
    rsf_min_node_size = c(
      config$rsf_min_node_size, NA_integer_, NA_integer_, NA_integer_
    ),
    xgb_nrounds = c(NA_integer_, NA_integer_, NA_integer_, config$xgb_nrounds),
    xgb_max_depth = c(NA_integer_, NA_integer_, NA_integer_, config$xgb_max_depth),
    xgb_eta = c(NA_real_, NA_real_, NA_real_, config$xgb_eta),
    xgb_subsample = c(NA_real_, NA_real_, NA_real_, config$xgb_subsample),
    xgb_colsample_bytree = c(
      NA_real_, NA_real_, NA_real_, config$xgb_colsample_bytree
    ),
    stringsAsFactors = FALSE
  )
}

manifest_rows <- function(values) {
  data.frame(
    key = names(values),
    value = vapply(values, function(x) paste(x, collapse = "|"), character(1)),
    stringsAsFactors = FALSE,
    row.names = NULL
  )
}

run_freeze <- function(config, run_dir, log_message) {
  log_message("Starting ", FT_VERSION)
  log_message("Input CSV: ", config$input_csv)
  log_message("Run directory: ", run_dir)
  log_message("Checking required packages")
  check_packages(required_packages)

  if (!file.exists(config$input_csv)) {
    stop("Input CSV does not exist: ", config$input_csv, call. = FALSE)
  }

  log_message("Reading cleaned NHANES CSV")
  raw_data <- readr::read_csv(
    config$input_csv,
    show_col_types = FALSE,
    progress = FALSE,
    name_repair = "minimal"
  )
  raw_data <- as.data.frame(raw_data, check.names = FALSE)
  data <- prepare_columns(raw_data)
  weight_source <- attr(data, "weight_source")
  rm(raw_data)

  log_message("Validating NHANES row count, outcome, follow-up, and weights")
  data <- validate_and_build_outcome(data, config)

  id_column <- names(data)[tolower(names(data)) == "seqn"]
  id_missing_n <- NA_integer_
  id_duplicate_n <- NA_integer_
  if (length(id_column) == 1L) {
    ids <- trimws(as.character(data[[id_column]]))
    id_missing_n <- sum(is.na(ids) | ids == "")
    nonmissing_ids <- ids[!is.na(ids) & ids != ""]
    id_duplicate_n <- sum(duplicated(nonmissing_ids))
    rm(ids, nonmissing_ids)
    if (id_missing_n > 0L || id_duplicate_n > 0L) {
      stop(
        "SEQN audit failed: missing=", id_missing_n,
        ", duplicate=", id_duplicate_n, ".",
        call. = FALSE
      )
    }
  } else if (length(id_column) > 1L) {
    stop("Multiple case-insensitive SEQN columns were found.", call. = FALSE)
  }

  log_message("Fitting frozen NHANES preprocessing (median, P01/P99, z-score, fixed dummies)")
  preprocessing <- fit_preprocessing(data)
  transformed <- apply_preprocessing(data[, FIXED_FEATURES, drop = FALSE], preprocessing)
  model_data <- cbind(
    data.frame(
      time_5y = data$time_5y,
      event_5y = data$event_5y,
      Weight = data$Weight,
      check.names = FALSE
    ),
    transformed
  )

  log_message("Refitting Cox linear, Cox spline, RSF, and XGBoost-Cox on all NHANES rows")
  fit_result <- fit_frozen_models(model_data, config)

  artifact <- list(
    metadata = list(
      version = FT_VERSION,
      created_at = format(Sys.time(), "%Y-%m-%d %H:%M:%S %z"),
      development_dataset = "NHANES_2007_2018_cleaned_male_cohort",
      analysis_role = "frozen_model_for_external_validation_only",
      horizon_months = config$horizon_months,
      n_nhanes = nrow(data),
      events_5y_nhanes = sum(data$event_5y),
      weighting = weight_source,
      primary_model = "rsf_primary",
      secondary_model = "cox_linear_secondary",
      supportive_model = "cox_spline_supportive",
      exploratory_model = "xgb_cox_exploratory",
      xgb_absolute_risk_method = "stored_weighted_breslow_baseline_on_centered_margin",
      selection_basis = "legacy_prespecified_12_features_no_new_selection",
      hrs_redevelopment_allowed = FALSE,
      row_level_training_data_included = FALSE,
      seed = config$seed
    ),
    fixed_features = FIXED_FEATURES,
    preprocessing = preprocessing,
    models = fit_result$models,
    cox_baseline_cumulative_hazard_60 = fit_result$h0,
    xgb_cox_breslow_baseline = fit_result$xgb_baseline,
    fixed_model_parameters = list(
      rsf_num_trees = config$rsf_num_trees,
      rsf_mtry = config$rsf_mtry,
      rsf_min_node_size = config$rsf_min_node_size,
      rsf_splitrule = "logrank",
      cox_ties = "breslow",
      spline_df = config$spline_df,
      xgb_objective = "survival:cox",
      xgb_nrounds = config$xgb_nrounds,
      xgb_max_depth = config$xgb_max_depth,
      xgb_eta = config$xgb_eta,
      xgb_subsample = config$xgb_subsample,
      xgb_colsample_bytree = config$xgb_colsample_bytree,
      xgb_nthread = 1L
    ),
    package_versions = vapply(
      required_packages, function(pkg) as.character(utils::packageVersion(pkg)),
      character(1)
    )
  )
  class(artifact) <- c("nhanes_legacy12_frozen_v1", "list")

  log_message("Computing aggregate apparent-risk QC; no row-level predictions will be written")
  risks <- score_frozen_artifact(artifact, data[, FIXED_FEATURES, drop = FALSE])
  risk_distribution <- make_risk_distribution(risks)

  preprocessing_summary <- make_preprocessing_summary(preprocessing)
  model_summary <- make_model_summary(
    fit_result, config, nrow(data), sum(data$event_5y)
  )

  artifact_path <- file.path(run_dir, "frozen_nhanes_legacy12_model.rds")
  temporary_artifact_path <- paste0(artifact_path, ".tmp")
  saveRDS(artifact, temporary_artifact_path, version = 3, compress = "xz")

  log_message("Reloading temporary artifact for a 10-row deployment smoke test")
  reloaded <- readRDS(temporary_artifact_path)
  smoke_n <- min(10L, nrow(data))
  smoke_data <- data[seq_len(smoke_n), FIXED_FEATURES, drop = FALSE]
  original_smoke <- lapply(risks, function(x) x[seq_len(smoke_n)])
  reloaded_smoke <- score_frozen_artifact(reloaded, smoke_data)
  smoke_max_abs_difference <- max(vapply(
    names(original_smoke),
    function(model_name) {
      max(abs(original_smoke[[model_name]] - reloaded_smoke[[model_name]]))
    },
    numeric(1)
  ))
  if (!is.finite(smoke_max_abs_difference) || smoke_max_abs_difference > 1e-12) {
    stop(
      "Reloaded-artifact smoke test failed; max absolute difference=",
      format(smoke_max_abs_difference, scientific = TRUE),
      call. = FALSE
    )
  }
  if (!file.rename(temporary_artifact_path, artifact_path)) {
    stop("Atomic rename of the frozen artifact failed.", call. = FALSE)
  }

  readr::write_csv(
    preprocessing_summary,
    file.path(run_dir, "01_preprocessing_summary.csv"),
    na = ""
  )
  readr::write_csv(
    model_summary,
    file.path(run_dir, "01_model_summary.csv"),
    na = ""
  )
  readr::write_csv(
    risk_distribution,
    file.path(run_dir, "01_apparent_risk_distribution.csv"),
    na = ""
  )

  input_md5 <- unname(tools::md5sum(config$input_csv))
  artifact_md5 <- unname(tools::md5sum(artifact_path))
  manifest <- manifest_rows(list(
    status = "PASS_FREEZE_CREATED",
    version = FT_VERSION,
    run_directory = run_dir,
    input_csv = normalizePath(config$input_csv, winslash = "/", mustWork = TRUE),
    input_md5 = input_md5,
    artifact_file = basename(artifact_path),
    artifact_md5 = artifact_md5,
    artifact_size_bytes = file.info(artifact_path)$size,
    n_nhanes = nrow(data),
    events_5y_nhanes = sum(data$event_5y),
    early_censored_before_60 = sum(data$event_5y == 0 & data$permth_int < config$horizon_months),
    event_free_through_60 = sum(data$event_5y == 0 & data$permth_int >= config$horizon_months),
    weight_source = weight_source,
    seqn_checked = length(id_column) == 1L,
    seqn_missing_n = id_missing_n,
    seqn_duplicate_n = id_duplicate_n,
    fixed_features = FIXED_FEATURES,
    model_columns = MODEL_COLUMNS,
    models = c(
      "rsf_primary", "cox_linear_secondary", "cox_spline_supportive",
      "xgb_cox_exploratory"
    ),
    xgboost_included = TRUE,
    xgb_absolute_risk_baseline_saved = TRUE,
    xgb_h0_60 = fit_result$xgb_baseline$h0_60,
    xgb_margin_center = fit_result$xgb_baseline$margin_center,
    feature_selection_run = FALSE,
    hyperparameter_tuning_run = FALSE,
    hrs_data_read = FALSE,
    row_level_output_written = FALSE,
    deployment_smoke_n = smoke_n,
    deployment_smoke_max_abs_difference = format(
      smoke_max_abs_difference, scientific = TRUE, digits = 16
    )
  ))
  readr::write_csv(manifest, file.path(run_dir, "01_freeze_manifest.csv"), na = "")

  session_lines <- capture.output(utils::sessionInfo())
  writeLines(session_lines, file.path(run_dir, "01_session_info.txt"), useBytes = TRUE)
  write_status(run_dir, "PASS_FREEZE_CREATED", "Frozen artifact and aggregate QC created")

  log_message("PASS_FREEZE_CREATED")
  log_message("Frozen artifact: ", artifact_path)
  log_message("Aggregate manifest: ", file.path(run_dir, "01_freeze_manifest.csv"))
  log_message("Next gate: provide 01_freeze_manifest.csv before FT-02 is created")

  invisible(list(run_dir = run_dir, artifact_path = artifact_path))
}

main <- function() {
  run_dir <- make_unique_run_dir(CONFIG$output_root)
  log_path <- file.path(run_dir, "01_run_log.txt")
  log_message <- new_logger(log_path)

  tryCatch(
    run_freeze(CONFIG, run_dir, log_message),
    error = function(error_condition) {
      detail <- conditionMessage(error_condition)
      log_message("FAILED_FREEZE: ", detail)
      write_status(run_dir, "FAILED_FREEZE", detail)
      stop(detail, call. = FALSE)
    }
  )
}

if (!identical(Sys.getenv("NHANES_FREEZE_DEFINE_ONLY", unset = "FALSE"), "TRUE")) {
  main()
}
