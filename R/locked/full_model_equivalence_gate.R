assert_full_model_equivalence <- function(point, n, events, tolerance = 1e-10) {
  if (is.null(names(point)) || anyNA(names(point)) || any(names(point) == "")) {
    stop("FULL_MODEL_EQUIVALENCE_GATE received unnamed metrics.", call. = FALSE)
  }
  normalized_names <- sub("\\.risk$", "", names(point))
  if (anyDuplicated(normalized_names)) {
    stop("FULL_MODEL_EQUIVALENCE_GATE found duplicated metric names after .risk normalization.", call. = FALSE)
  }
  names(point) <- normalized_names
  expected <- c(
    harrell_c = 0.7843656801085548,
    auc_60_ipcw = 0.8051973044373143,
    brier_60_ipcw = 0.11191630132067218,
    calibration_slope_cox = 1.007785251575022,
    observed_expected_ratio = 1.0645226072221112
  )
  missing_metrics <- setdiff(names(expected), names(point))
  if (length(missing_metrics)) {
    stop("FULL_MODEL_EQUIVALENCE_GATE missing metric(s): ", paste(missing_metrics, collapse = ", "), call. = FALSE)
  }
  observed <- point[names(expected)]
  if (any(!is.finite(observed))) {
    stop("FULL_MODEL_EQUIVALENCE_GATE received nonfinite expected metric values.", call. = FALSE)
  }
  delta <- abs(observed - expected)
  gate <- data.frame(
    item = c("n", "events", names(expected)),
    observed = c(n, events, as.numeric(observed)),
    expected = c(3869L, 643L, as.numeric(expected)),
    absolute_difference = c(abs(n - 3869L), abs(events - 643L), as.numeric(delta)),
    tolerance = c(0, 0, rep(tolerance, length(expected))),
    pass = c(n == 3869L, events == 643L, delta <= tolerance),
    stringsAsFactors = FALSE
  )
  if (anyNA(gate$pass) || !all(gate$pass)) stop("FULL_MODEL_EQUIVALENCE_GATE failed; reduced and representation models were not evaluated.", call. = FALSE)
  gate
}
