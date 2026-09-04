#!/usr/bin/env Rscript

# Build the public NHANES analysis interface from CDC/NCHS files. The resulting
# participant-level CSV remains local under outputs/ and is ignored by Git.
options(stringsAsFactors = FALSE, warn = 1)
source(file.path("config", "paths.R"))

required_packages <- c("haven", "dplyr")
missing <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Install required packages: ", paste(missing, collapse = ", "), call. = FALSE)

cycles <- data.frame(
  cycle = c("2007-2008", "2009-2010", "2011-2012", "2013-2014", "2015-2016", "2017-2018"),
  suffix = LETTERS[5:10],
  mortality = c("2007_2008", "2009_2010", "2011_2012", "2013_2014", "2015_2016", "2017_2018"),
  stringsAsFactors = FALSE
)

normalize_seqn <- function(x) {
  value <- suppressWarnings(as.numeric(as.character(x)))
  ok <- is.finite(value) & value >= 0 & abs(value - round(value)) < 1e-7
  out <- rep(NA_character_, length(value))
  out[ok] <- sprintf("%06d", as.integer(round(value[ok])))
  out
}

read_component <- function(cycle, suffix, component, keep) {
  path <- file.path(PATHS$nhanes_raw, cycle, paste0(component, "_", suffix, ".XPT"))
  if (!file.exists(path)) stop("Missing public-use file: ", path, call. = FALSE)
  x <- haven::read_xpt(path)
  names(x) <- toupper(names(x))
  wanted <- intersect(c("SEQN", keep), names(x))
  if (!"SEQN" %in% wanted) stop("SEQN missing from ", basename(path), call. = FALSE)
  x <- as.data.frame(x[, wanted, drop = FALSE])
  x$SEQN <- normalize_seqn(x$SEQN)
  if (anyNA(x$SEQN) || anyDuplicated(x$SEQN)) stop("SEQN integrity failure in ", basename(path), call. = FALSE)
  x
}

parse_mortality <- function(cycle, mortality_tag) {
  path <- file.path(PATHS$nhanes_raw, cycle, paste0("NHANES_", mortality_tag, "_MORT_2019_PUBLIC.dat"))
  if (!file.exists(path)) stop("Missing mortality file: ", path, call. = FALSE)
  lines <- readLines(path, warn = FALSE, encoding = "ASCII")
  widths <- nchar(lines, type = "bytes")
  if (any(widths < 21L)) stop("Truncated mortality record in ", basename(path), call. = FALSE)
  lines <- ifelse(widths < 48L, paste0(lines, strrep(" ", 48L - widths)), lines)
  integer_field <- function(a, b) suppressWarnings(as.integer(trimws(substr(lines, a, b))))
  out <- data.frame(
    SEQN = normalize_seqn(substr(lines, 1L, 6L)),
    eligstat = integer_field(15L, 15L),
    mortstat = integer_field(16L, 16L),
    UCOD_LEADING = trimws(substr(lines, 17L, 19L)),
    permth_int = integer_field(43L, 45L),
    permth_exm = integer_field(46L, 48L),
    stringsAsFactors = FALSE
  )
  out$UCOD_LEADING[out$UCOD_LEADING == ""] <- NA_character_
  if (anyNA(out$SEQN) || anyDuplicated(out$SEQN)) stop("Mortality SEQN integrity failure.", call. = FALSE)
  out
}

explicit_binary <- function(x, yes = 1, no = 2) {
  out <- rep(NA_integer_, length(x))
  out[x == yes] <- 1L
  out[x == no] <- 0L
  out
}

parts <- vector("list", nrow(cycles))
for (i in seq_len(nrow(cycles))) {
  cyc <- cycles$cycle[[i]]
  suf <- cycles$suffix[[i]]
  demo <- read_component(cyc, suf, "DEMO", c("RIAGENDR", "RIDAGEYR", "RIDRETH1", "DMDEDUC2", "DMDMARTL", "INDFMPIR", "WTINT2YR", "WTMEC2YR", "SDMVPSU", "SDMVSTRA"))
  mcq <- read_component(cyc, suf, "MCQ", c("MCQ220", "MCQ230A", "MCQ230B", "MCQ230C", "MCQ230D", "MCQ160B", "MCQ160C", "MCQ160D", "MCQ160E", "MCQ160F"))
  cbc <- read_component(cyc, suf, "CBC", c("LBXWBCSI", "LBDNENO", "LBDLYMNO", "LBDNEMSI", "LBDMONO"))
  biopro <- read_component(cyc, suf, "BIOPRO", c("LBXSAL", "LBXSBU"))
  diq <- read_component(cyc, suf, "DIQ", "DIQ010")
  tchol <- read_component(cyc, suf, "TCHOL", "LBXTC")
  alq <- read_component(cyc, suf, "ALQ", c("ALQ101", "ALQ111"))
  smq <- read_component(cyc, suf, "SMQ", c("SMQ020", "SMQ040"))
  bpq <- read_component(cyc, suf, "BPQ", "BPQ020")
  bmx <- read_component(cyc, suf, "BMX", "BMXBMI")
  mortality <- parse_mortality(cyc, cycles$mortality[[i]])

  merged <- Reduce(function(x, y) dplyr::left_join(x, y, by = "SEQN"), list(demo, mcq, cbc, biopro, diq, tchol, alq, smq, bpq, bmx, mortality))
  merged$SOURCE_CYCLE <- cyc
  parts[[i]] <- merged
}

d <- dplyr::bind_rows(parts)
if (anyDuplicated(d$SEQN)) stop("Duplicate SEQN after cycle assembly.", call. = FALSE)

d$GENDER <- d$RIAGENDR
d$AGE <- d$RIDAGEYR
d$RACE <- d$RIDRETH1
d$EDUCATION <- ifelse(d$DMDEDUC2 %in% c(1, 2), 0L, ifelse(d$DMDEDUC2 == 3, 1L, ifelse(d$DMDEDUC2 %in% c(4, 5), 2L, NA_integer_)))
d$MARITAL.STATUS <- ifelse(d$DMDMARTL == 5, 0L, ifelse(d$DMDMARTL %in% c(2, 3, 4), 1L, ifelse(d$DMDMARTL %in% c(1, 6), 2L, NA_integer_)))
d$PIR <- d$INDFMPIR
d$Weight <- d$WTMEC2YR / nrow(cycles)
d$BMI <- d$BMXBMI
d$HYPERTENSION <- explicit_binary(d$BPQ020)
d$DIABETES <- ifelse(d$DIQ010 == 1, 1L, ifelse(d$DIQ010 == 2, 0L, NA_integer_))
d$SMOKING <- ifelse(d$SMQ020 == 2, 0L, ifelse(d$SMQ020 == 1 & d$SMQ040 == 3, 1L, ifelse(d$SMQ020 == 1 & d$SMQ040 %in% c(1, 2), 2L, NA_integer_)))
alq_value <- ifelse(!is.na(d$ALQ101), d$ALQ101, d$ALQ111)
d$DRINKING <- explicit_binary(alq_value)
d$TOTAL.CANCER <- explicit_binary(d$MCQ220)

site_fields <- intersect(c("MCQ230A", "MCQ230B", "MCQ230C", "MCQ230D"), names(d))
site_matrix <- as.matrix(d[, site_fields, drop = FALSE])
d$prostate_cancer <- as.integer(rowSums(site_matrix == 30, na.rm = TRUE) > 0)
d$strict_nmsc_only <- as.integer(d$TOTAL.CANCER == 1L & rowSums(!is.na(site_matrix)) > 0 & rowSums(site_matrix != 32, na.rm = TRUE) == 0)

cvd_fields <- intersect(c("MCQ160B", "MCQ160C", "MCQ160D", "MCQ160E", "MCQ160F"), names(d))
cvd_matrix <- as.matrix(d[, cvd_fields, drop = FALSE])
d$CVD_problem <- ifelse(rowSums(cvd_matrix == 1, na.rm = TRUE) > 0, 1L, ifelse(rowSums(cvd_matrix == 2, na.rm = TRUE) == length(cvd_fields), 0L, NA_integer_))
d$TC_mg <- d$LBXTC
d$SBU <- d$LBXSBU
d$NE_P <- d$LBDNEMSI
d$WBC <- d$LBXWBCSI
d$MONO <- d$LBDMONO
d$ANLR <- with(d, ifelse(is.finite(LBXSAL) & is.finite(LBDLYMNO) & is.finite(LBDNENO) & LBDNENO > 0, LBXSAL * LBDLYMNO / LBDNENO, NA_real_))
d$CVD_DEATH <- ifelse(d$mortstat == 1 & d$UCOD_LEADING == "001", 1L, ifelse(d$eligstat == 1 & !is.na(d$mortstat), 0L, NA_integer_))
d$CANCER_DEATH <- ifelse(d$mortstat == 1 & d$UCOD_LEADING == "002", 1L, ifelse(d$eligstat == 1 & !is.na(d$mortstat), 0L, NA_integer_))

analysis_columns <- c("SEQN", "SOURCE_CYCLE", "GENDER", "AGE", "RACE", "EDUCATION", "MARITAL.STATUS", "PIR", "WTINT2YR", "WTMEC2YR", "Weight", "SDMVPSU", "SDMVSTRA", "DRINKING", "BMI", "HYPERTENSION", "DIABETES", "SMOKING", "TOTAL.CANCER", "prostate_cancer", "strict_nmsc_only", "TC_mg", "SBU", "NE_P", "WBC", "MONO", "CVD_problem", "ANLR", "eligstat", "mortstat", "CVD_DEATH", "CANCER_DEATH", "permth_int", "permth_exm")
required_analysis <- c(
  "SEQN", "GENDER", "AGE", "RACE", "EDUCATION", "MARITAL.STATUS", "PIR",
  "Weight", "SDMVPSU", "SDMVSTRA", "DRINKING", "BMI", "HYPERTENSION",
  "DIABETES", "SMOKING", "TOTAL.CANCER", "TC_mg", "SBU", "NE_P", "WBC",
  "MONO", "CVD_problem", "ANLR", "eligstat", "mortstat", "permth_int"
)
# Complete-case restriction is applied only to the named analysis fields; the
# full assembled table is never passed to na.omit() or complete.cases().
eligible <- d$AGE >= 20 & d$GENDER == 1 & d$eligstat == 1 &
  stats::complete.cases(d[, required_analysis, drop = FALSE]) &
  is.finite(d$Weight) & d$Weight > 0 & d$permth_int > 0
d <- d[eligible, , drop = FALSE]
if (nrow(d) != 12646L) {
  stop("Final NHANES cohort validation failed (expected 12,646; observed ", nrow(d), "). Do not continue or relax this check.", call. = FALSE)
}
deaths_60m <- sum(d$mortstat == 1 & d$permth_int <= 60)
if (deaths_60m != 734L) stop("Five-year death-count validation failed (expected 734; observed ", deaths_60m, ").", call. = FALSE)
dir.create(dirname(PATHS$nhanes_analysis), recursive = TRUE, showWarnings = FALSE)
utils::write.csv(d[, analysis_columns], PATHS$nhanes_analysis, row.names = FALSE, na = "")
message("Wrote local public-use NHANES interface: ", PATHS$nhanes_analysis)
