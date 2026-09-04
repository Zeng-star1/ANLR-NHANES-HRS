# Copy this file to config/paths.R and edit the copy. Do not commit paths.R.
REPO_ROOT <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)

PATHS <- list(
  nhanes_raw = file.path(REPO_ROOT, "data", "nhanes_raw"),
  nhanes_analysis = file.path(REPO_ROOT, "outputs", "nhanes_analysis.csv"),
  results = file.path(REPO_ROOT, "outputs"),
  # HRS paths must point outside the repository and are used only when RUN_HRS is TRUE.
  hrs_vbs = "",
  hrs_rand = "",
  hrs_tracker = "",
  hrs_fat2016 = "",
  frozen_model = file.path(REPO_ROOT, "outputs", "frozen_model", "frozen_nhanes_legacy12_model.rds"),
  training_interface = file.path(REPO_ROOT, "outputs", "interfaces", "NHANES_FINAL_TRAINING_INTERFACE.rds"),
  representation_interface = file.path(REPO_ROOT, "outputs", "interfaces", "NHANES_REPRESENTATION_INTERFACE.rds")
)

RUN_HRS <- FALSE
