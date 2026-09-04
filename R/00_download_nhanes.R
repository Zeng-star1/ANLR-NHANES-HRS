#!/usr/bin/env Rscript

options(stringsAsFactors = FALSE, timeout = max(600, getOption("timeout")))
source(file.path("config", "paths.R"))

cycles <- data.frame(
  cycle = c("2007-2008", "2009-2010", "2011-2012", "2013-2014", "2015-2016", "2017-2018"),
  year = c("2007", "2009", "2011", "2013", "2015", "2017"),
  suffix = LETTERS[5:10],
  mortality = c("2007_2008", "2009_2010", "2011_2012", "2013_2014", "2015_2016", "2017_2018"),
  stringsAsFactors = FALSE
)
components <- c("DEMO", "MCQ", "CBC", "BIOPRO", "DIQ", "TCHOL", "GLU", "OGTT", "GHB", "ALQ", "SMQ", "BPQ", "BMX")

dir.create(PATHS$nhanes_raw, recursive = TRUE, showWarnings = FALSE)

download_one <- function(url, destination) {
  if (file.exists(destination) && file.info(destination)$size > 0) {
    message("Present: ", basename(destination))
    return(invisible(destination))
  }
  tmp <- paste0(destination, ".partial")
  on.exit(if (file.exists(tmp)) unlink(tmp), add = TRUE)
  message("Downloading: ", url)
  utils::download.file(url, tmp, mode = "wb", quiet = FALSE)
  if (!file.exists(tmp) || file.info(tmp)$size <= 0) stop("Empty download: ", url, call. = FALSE)
  if (!file.rename(tmp, destination)) stop("Could not finalize: ", destination, call. = FALSE)
  invisible(destination)
}

for (i in seq_len(nrow(cycles))) {
  cycle_dir <- file.path(PATHS$nhanes_raw, cycles$cycle[[i]])
  dir.create(cycle_dir, recursive = TRUE, showWarnings = FALSE)
  for (component in components) {
    filename <- paste0(component, "_", cycles$suffix[[i]], ".XPT")
    url <- sprintf(
      "https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/%s/DataFiles/%s",
      cycles$year[[i]], filename
    )
    download_one(url, file.path(cycle_dir, filename))
  }
  mortality_file <- paste0("NHANES_", cycles$mortality[[i]], "_MORT_2019_PUBLIC.dat")
  mortality_url <- paste0(
    "https://ftp.cdc.gov/pub/health_statistics/NCHS/datalinkage/linked_mortality/",
    mortality_file
  )
  download_one(mortality_url, file.path(cycle_dir, mortality_file))
}

message("NHANES public-use download complete: ", PATHS$nhanes_raw)
