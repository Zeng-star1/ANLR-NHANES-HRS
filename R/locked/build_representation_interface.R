options(stringsAsFactors = FALSE, warn = 1)

read_component_cycles <- function(directory, stem, fields) {
  if (!requireNamespace("haven", quietly = TRUE)) stop("Package haven is required.", call. = FALSE)
  cycles <- LETTERS[5:10]
  parts <- lapply(cycles, function(suffix) {
    hit <- list.files(directory, pattern = paste0("^", stem, "_", suffix, "\\.xpt$"),
                      full.names = TRUE, recursive = TRUE, ignore.case = TRUE)
    if (length(hit) != 1L) stop("Expected one ", stem, "_", suffix, ".xpt in ", directory, call. = FALSE)
    x <- as.data.frame(haven::read_xpt(hit[[1L]]), check.names = FALSE)
    names(x) <- toupper(names(x))
    miss <- setdiff(c("SEQN", fields), names(x))
    if (length(miss)) stop("Missing public component fields: ", paste(miss, collapse = ", "), call. = FALSE)
    x <- x[, c("SEQN", fields), drop = FALSE]
    x$SEQN <- sprintf("%06d", as.integer(x$SEQN))
    x
  })
  out <- do.call(rbind, parts)
  rownames(out) <- NULL
  if (anyNA(out$SEQN) || anyDuplicated(out$SEQN)) stop("Public component SEQN integrity failed.", call. = FALSE)
  out
}

fit_one_continuous <- function(x, name) {
  x <- suppressWarnings(as.numeric(x))
  x[!is.finite(x)] <- NA_real_
  if (all(is.na(x))) stop(name, " is entirely missing.", call. = FALSE)
  med <- stats::median(x, na.rm = TRUE)
  z <- x
  z[is.na(z)] <- med
  bounds <- stats::quantile(z, c(.01, .99), type = 7, names = FALSE)
  z <- pmin(pmax(z, bounds[[1L]]), bounds[[2L]])
  list(median = unname(med), lower_p01 = unname(bounds[[1L]]), upper_p99 = unname(bounds[[2L]]),
       center = unname(mean(z)), scale = unname(stats::sd(z)), n_missing = sum(is.na(x)), quantile_type = 7L)
}

run_representation_interface <- function(input_csv, cbc_dir, biopro_dir, expected_row_hash, output_dir) {
  if (!requireNamespace("readr", quietly = TRUE) || !requireNamespace("digest", quietly = TRUE)) {
    stop("Packages readr and digest are required.", call. = FALSE)
  }
  raw <- as.data.frame(readr::read_csv(input_csv,
    col_types = readr::cols(.default = readr::col_guess(), SEQN = readr::col_character()),
    show_col_types = FALSE, progress = FALSE), check.names = FALSE)
  original_seqn <- trimws(as.character(raw$SEQN))
  if (nrow(raw) != 12646L || anyNA(original_seqn) || any(original_seqn == "") || anyDuplicated(original_seqn)) stop("Training-row key gate failed.", call. = FALSE)
  row_hash <- digest::digest(paste(sort(original_seqn, method = "radix"), collapse = "\n"), algo = "sha256", serialize = FALSE)
  if (!identical(row_hash, expected_row_hash)) stop("Training-row hash differs from the locked interface.", call. = FALSE)
  raw$SEQN <- sprintf("%06d", as.integer(original_seqn))

  cbc <- read_component_cycles(cbc_dir, "CBC", c("LBDLYMNO", "LBDNENO"))
  bio <- read_component_cycles(biopro_dir, "BIOPRO", "LBXSAL")
  x <- merge(raw[, c("SEQN", "ANLR"), drop = FALSE], cbc, by = "SEQN", all.x = TRUE, sort = FALSE)
  x <- merge(x, bio, by = "SEQN", all.x = TRUE, sort = FALSE)
  x <- x[match(raw$SEQN, x$SEQN), , drop = FALSE]
  if (!identical(x$SEQN, raw$SEQN)) stop("Public component left-join row-order gate failed.", call. = FALSE)
  albumin <- suppressWarnings(as.numeric(x$LBXSAL))
  lymph <- suppressWarnings(as.numeric(x$LBDLYMNO))
  neut <- suppressWarnings(as.numeric(x$LBDNENO))
  albumin[!is.finite(albumin) | albumin <= 0] <- NA_real_
  lymph[!is.finite(lymph) | lymph < 0] <- NA_real_
  neut[!is.finite(neut) | neut <= 0] <- NA_real_
  nlr <- neut / lymph
  nlr[!is.finite(nlr) | nlr < 0] <- NA_real_
  reconstructed <- albumin / nlr
  archived_anlr <- suppressWarnings(as.numeric(x$ANLR))
  comparable <- is.finite(reconstructed) & is.finite(archived_anlr)
  max_delta <- if (any(comparable)) max(abs(reconstructed[comparable] - archived_anlr[comparable])) else Inf
  if (!all(comparable) || max_delta > 1e-8) stop("ANLR component-lineage gate failed; max delta=", max_delta, call. = FALSE)

  preprocessing <- list(
    version = "NHANES_MEDIAN_P01_P99_ZSCORE_REPRESENTATION_V1",
    albumin = fit_one_continuous(albumin, "albumin"),
    NLR = fit_one_continuous(nlr, "NLR")
  )
  interface <- list(
    manifest = list(version = "IS2C_NHANES_REPRESENTATION_INTERFACE_V1", n = nrow(x),
                    sorted_seqn_sha256 = row_hash, seqn_written = FALSE,
                    component_definition = "albumin=LBXSAL; NLR=LBDNENO/LBDLYMNO; ANLR=albumin/NLR",
                    max_abs_anlr_reconstruction_delta = max_delta),
    preprocessing = preprocessing,
    components = data.frame(albumin = albumin, NLR = nlr, check.names = FALSE)
  )
  if (any(c("SEQN", "seqn") %in% names(interface$components))) stop("Identifier exclusion gate failed.", call. = FALSE)
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  saveRDS(interface, file.path(output_dir, "NHANES_REPRESENTATION_INTERFACE.rds"), compress = "xz")
  readr::write_csv(data.frame(
    variable = c("albumin", "NLR", "reconstructed_ANLR"),
    n_missing = c(sum(is.na(albumin)), sum(is.na(nlr)), sum(!comparable)),
    definition = c("LBXSAL", "LBDNENO/LBDLYMNO", "albumin/NLR"),
    stringsAsFactors = FALSE
  ), file.path(output_dir, "NHANES_REPRESENTATION_MISSINGNESS.csv"))
  writeLines(c(
    "# NHANES representation interface report", "",
    paste0("- Rows: ", nrow(x), "."),
    paste0("- Sorted SEQN SHA-256: `", row_hash, "`."),
    paste0("- Maximum absolute difference between reconstructed and archived ANLR: ", format(max_delta, scientific = TRUE, digits = 12), "."),
    "- Albumin and NLR preprocessing was fitted using NHANES rows only and frozen before HRS execution.",
    "- SEQN values written: NO.",
    "- This interface contains public NHANES components and no HRS data."
  ), file.path(output_dir, "NHANES_REPRESENTATION_INTERFACE_REPORT.md"), useBytes = TRUE)
  invisible(interface)
}
