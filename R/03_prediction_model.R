#!/usr/bin/env Rscript

# Configuration-aware launcher for the locked NHANES prediction analyses.
# The locked files retain the original seeds, preprocessing, model settings,
# repeated cross-fitting, and paired ablation implementation.
source(file.path("config", "paths.R"))
if (!file.exists(PATHS$nhanes_analysis)) stop("Run R/01_build_nhanes_cohort.R first.", call. = FALSE)
dir.create(file.path(PATHS$results, "prediction"), recursive = TRUE, showWarnings = FALSE)

Sys.setenv(
  NHANES_FREEZE_INPUT_CSV = PATHS$nhanes_analysis,
  NHANES_FREEZE_OUTPUT_ROOT = file.path(PATHS$results, "frozen_model"),
  IV01_INPUT_CSV = PATHS$nhanes_analysis,
  IV01_OUTPUT_ROOT = file.path(PATHS$results, "prediction"),
  E1_NHANES_LEGACY_CSV = PATHS$nhanes_analysis,
  E1_NHANES_MCQ_DIR = PATHS$nhanes_raw,
  E1_NHANES_OUTPUT_ROOT = file.path(PATHS$results, "ablation")
)

message("Fitting the locked full NHANES model.")
source(file.path("R", "locked", "freeze_nhanes_legacy12.R"), local = new.env(parent = globalenv()))
message("Running locked internal-validation implementation.")
source(file.path("R", "locked", "nhanes_internal_validation.R"), local = new.env(parent = globalenv()))
message("Running locked paired-ablation implementation.")
source(file.path("R", "locked", "nhanes_paired_ablation.R"), local = new.env(parent = globalenv()))

freeze_files <- list.files(file.path(PATHS$results, "frozen_model"), pattern = "frozen_nhanes_legacy12_model[.]rds$", recursive = TRUE, full.names = TRUE)
if (length(freeze_files) < 1L) stop("Frozen-model artifact was not created.", call. = FALSE)
artifact <- freeze_files[[which.max(file.info(freeze_files)$mtime)]]
if (!identical(normalizePath(artifact, winslash = "/", mustWork = TRUE), normalizePath(PATHS$frozen_model, winslash = "/", mustWork = FALSE))) {
  if (file.exists(PATHS$frozen_model)) stop("Stable frozen-model path already exists; remove it only after preserving the prior run.", call. = FALSE)
  dir.create(dirname(PATHS$frozen_model), recursive = TRUE, showWarnings = FALSE)
  if (!file.copy(artifact, PATHS$frozen_model, overwrite = FALSE)) stop("Could not create the configured local frozen-model artifact.", call. = FALSE)
}
artifact <- PATHS$frozen_model
dir.create(dirname(PATHS$training_interface), recursive = TRUE, showWarnings = FALSE)
source(file.path("R", "locked", "build_training_interface.R"), local = TRUE)
run_training_interface(PATHS$nhanes_analysis, file.path("R", "locked", "freeze_nhanes_legacy12.R"), artifact, dirname(PATHS$training_interface))
training <- readRDS(PATHS$training_interface)
source(file.path("R", "locked", "build_representation_interface.R"), local = TRUE)
run_representation_interface(PATHS$nhanes_analysis, PATHS$nhanes_raw, PATHS$nhanes_raw, training$manifest$sorted_seqn_sha256, dirname(PATHS$representation_interface))
message("Local model and interfaces created under ignored outputs/.")
