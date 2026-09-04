#!/usr/bin/env Rscript

# HRS EXTERNAL EVALUATION — MANUAL EXECUTION IN AN APPROVED ENVIRONMENT ONLY.
# Never place HRS inputs inside this repository. Participant rows and IDs remain
# in memory; only disclosure-controlled aggregate outputs are written.
source(file.path("config", "paths.R"))
if (!isTRUE(RUN_HRS)) stop("Set RUN_HRS <- TRUE in untracked config/paths.R only after confirming authorization.", call. = FALSE)
required_paths <- unlist(PATHS[c("hrs_vbs", "hrs_rand", "hrs_tracker", "hrs_fat2016", "frozen_model")], use.names = FALSE)
if (any(!nzchar(required_paths)) || any(!file.exists(required_paths))) stop("One or more configured HRS/model paths are unavailable.", call. = FALSE)

Sys.setenv(
  IS2C_HRS_VBS_PATH = PATHS$hrs_vbs,
  IS2C_HRS_RAND_PATH = PATHS$hrs_rand,
  IS2C_HRS_TRACKER_PATH = PATHS$hrs_tracker,
  IS2C_HRS_FAT2016_PATH = PATHS$hrs_fat2016,
  IS2C_HRS_OUTPUT_ROOT = file.path(PATHS$results, "hrs_aggregate"),
  IS2C_FROZEN_ARTIFACT_PATH = PATHS$frozen_model,
  IS2C_TRAINING_INTERFACE_PATH = PATHS$training_interface,
  IS2C_REPRESENTATION_INTERFACE_PATH = PATHS$representation_interface
)

source(file.path("R", "locked", "hrs_evidence_upgrade.R"), local = new.env(parent = globalenv()))
