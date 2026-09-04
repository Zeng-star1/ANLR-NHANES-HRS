options(stringsAsFactors = FALSE, warn = 1)

build_final_nhanes_training_cohort <- function(input_csv, freeze_source, archived_model_path) {
  if (!requireNamespace("readr", quietly = TRUE) || !requireNamespace("digest", quietly = TRUE)) {
    stop("Packages readr and digest are required.", call. = FALSE)
  }
  old_define <- Sys.getenv("NHANES_FREEZE_DEFINE_ONLY", unset = NA_character_)
  on.exit({
    if (is.na(old_define)) Sys.unsetenv("NHANES_FREEZE_DEFINE_ONLY") else Sys.setenv(NHANES_FREEZE_DEFINE_ONLY = old_define)
  }, add = TRUE)
  Sys.setenv(NHANES_FREEZE_DEFINE_ONLY = "TRUE")
  source(freeze_source, local = environment())

  raw <- readr::read_csv(
    input_csv,
    col_types = readr::cols(.default = readr::col_guess(), SEQN = readr::col_character()),
    show_col_types = FALSE, progress = FALSE
  )
  raw <- as.data.frame(raw, check.names = FALSE)
  if (!"SEQN" %in% names(raw)) stop("SEQN is required for the internal row manifest.", call. = FALSE)
  seqn <- trimws(as.character(raw$SEQN))
  if (anyNA(seqn) || any(seqn == "") || anyDuplicated(seqn)) stop("SEQN integrity gate failed.", call. = FALSE)

  data <- prepare_columns(raw)
  data <- validate_and_build_outcome(data, CONFIG)
  archive <- readRDS(archived_model_path)
  if (!identical(FIXED_FEATURES, archive$fixed_features)) stop("Archived feature schema mismatch.", call. = FALSE)

  preprocessing <- fit_preprocessing(data)
  prep_equal <- isTRUE(all.equal(preprocessing, archive$preprocessing, tolerance = 0, check.attributes = TRUE))
  if (!prep_equal) stop("Reconstructed NHANES preprocessing is not exactly equal to the archive.", call. = FALSE)
  transformed <- apply_preprocessing(data[, FIXED_FEATURES, drop = FALSE], preprocessing)

  raw_training <- data.frame(
    time_5y = data$time_5y,
    event_5y = data$event_5y,
    Weight = data$Weight,
    data[, FIXED_FEATURES, drop = FALSE],
    check.names = FALSE
  )
  transformed_training <- data.frame(
    time_5y = data$time_5y,
    event_5y = data$event_5y,
    Weight = data$Weight,
    transformed,
    check.names = FALSE
  )
  if (any(c("SEQN", "seqn") %in% names(raw_training)) || any(c("SEQN", "seqn") %in% names(transformed_training))) {
    stop("Identifier exclusion gate failed.", call. = FALSE)
  }
  row_hash <- digest::digest(paste(sort(seqn, method = "radix"), collapse = "\n"), algo = "sha256", serialize = FALSE)
  missingness <- data.frame(
    predictor = FIXED_FEATURES,
    n_missing = vapply(data[, FIXED_FEATURES, drop = FALSE], function(x) sum(is.na(x)), integer(1)),
    type = ifelse(FIXED_FEATURES %in% CONTINUOUS_FEATURES, "continuous", "categorical"),
    stringsAsFactors = FALSE
  )
  schema <- data.frame(
    position = seq_along(FIXED_FEATURES),
    predictor = FIXED_FEATURES,
    raw_type = vapply(data[, FIXED_FEATURES, drop = FALSE], function(x) class(x)[1], character(1)),
    transformed_columns = vapply(FIXED_FEATURES, function(v) {
      paste(MODEL_COLUMNS[MODEL_COLUMNS == v | startsWith(MODEL_COLUMNS, paste0(v, "__"))], collapse = "|")
    }, character(1)),
    stringsAsFactors = FALSE
  )
  manifest <- list(
    version = "IS2C_NHANES_FINAL_TRAINING_INTERFACE_V1",
    n = nrow(data), events_5y = sum(data$event_5y),
    horizon_months = CONFIG$horizon_months,
    outcome_definition = "time_5y=pmin(permth_int,60); event_5y=(mortstat==1 and permth_int<=60)",
    sorted_seqn_sha256 = row_hash,
    predictor_order = FIXED_FEATURES,
    model_column_order = MODEL_COLUMNS,
    preprocessing_equal_to_archive = prep_equal,
    seqn_written = FALSE
  )
  list(
    interface = list(
      manifest = manifest,
      preprocessing = preprocessing,
      raw_training_data = raw_training,
      transformed_training_data = transformed_training
    ),
    schema = schema,
    missingness = missingness,
    row_hash = row_hash
  )
}

run_training_interface <- function(input_csv, freeze_source, archived_model_path, output_dir) {
  if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)
  built <- build_final_nhanes_training_cohort(input_csv, freeze_source, archived_model_path)
  stopifnot(built$interface$manifest$n == 12646L)
  stopifnot(built$interface$manifest$events_5y == 734L)
  stopifnot(identical(built$interface$manifest$predictor_order, c(
    "ANLR", "AGE", "MARITAL.STATUS", "PIR", "DIABETES", "TOTAL.CANCER",
    "TC_mg", "SBU", "NE_P", "WBC", "MONO", "CVD_problem"
  )))
  stopifnot(identical(built$interface$manifest$model_column_order, c(
    "ANLR", "AGE", "PIR", "TC_mg", "SBU", "NE_P", "WBC", "MONO",
    "MARITAL.STATUS__0", "MARITAL.STATUS__1", "DIABETES__1", "TOTAL.CANCER__1", "CVD_problem__1"
  )))

  saveRDS(built$interface, file.path(output_dir, "NHANES_FINAL_TRAINING_INTERFACE.rds"), compress = "xz")
  readr::write_csv(built$schema, file.path(output_dir, "NHANES_TRAINING_SCHEMA.csv"))
  readr::write_csv(built$missingness, file.path(output_dir, "NHANES_TRAINING_MISSINGNESS.csv"))
  writeLines(built$row_hash, file.path(output_dir, "NHANES_TRAINING_ROW_HASH.txt"), useBytes = TRUE)

  m <- built$interface$manifest
  report <- c(
    "# NHANES final training interface report", "",
    paste0("- Rows: ", m$n, "."),
    paste0("- Five-year deaths: ", m$events_5y, "."),
    paste0("- Sorted SEQN SHA-256: `", m$sorted_seqn_sha256, "`."),
    paste0("- Predictors: ", paste(m$predictor_order, collapse = ", "), "."),
    paste0("- Model columns: ", paste(m$model_column_order, collapse = ", "), "."),
    paste0("- Outcome: ", m$outcome_definition, "."),
    "- Reconstructed preprocessing equals the archived preprocessing object exactly: YES.",
    "- SEQN values written to the interface or any output: NO.",
    "- The RDS contains public NHANES training rows without identifiers; it contains no HRS data."
  )
  writeLines(report, file.path(output_dir, "NHANES_TRAINING_INTERFACE_REPORT.md"), useBytes = TRUE)
  invisible(built$interface)
}
