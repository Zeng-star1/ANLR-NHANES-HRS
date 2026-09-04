#!/usr/bin/env Rscript

# Assemble machine-readable tables from aggregate outputs. No participant rows
# are read by this script.
source(file.path("config", "paths.R"))
association_dir <- file.path(PATHS$results, "association")
required <- file.path(association_dir, c("rcs_tests.csv", "effects.csv", "leverage.csv"))
if (any(!file.exists(required))) stop("Required aggregate association outputs are missing.", call. = FALSE)
tests <- utils::read.csv(required[[1]], check.names = FALSE)
effects <- utils::read.csv(required[[2]], check.names = FALSE)
leverage <- utils::read.csv(required[[3]], check.names = FALSE)
table_dir <- file.path(PATHS$results, "tables")
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
utils::write.csv(tests, file.path(table_dir, "association_tests.csv"), row.names = FALSE)
utils::write.csv(effects, file.path(table_dir, "association_effects.csv"), row.names = FALSE)
utils::write.csv(leverage, file.path(table_dir, "tail_leverage.csv"), row.names = FALSE)
message("Aggregate tables written to ", table_dir)
