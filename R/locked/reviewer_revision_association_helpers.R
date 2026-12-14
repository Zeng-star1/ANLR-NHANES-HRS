options(stringsAsFactors = FALSE, warn = 1, scipen = 999, width = 180,
        survey.lonely.psu = "adjust")

revision_fit_association <- function(base_data, exposure, cohort, analysis,
                                     covariates, knots, reference = 2.20,
                                     breakpoint = 2.19, min_events = 20L) {
  d <- base_data
  d$ANLR_analysis <- as.numeric(exposure)
  needed <- c("time_5y", "event_5y", "ANLR_analysis", covariates,
              "weight", "stratum", "psu")
  missing <- setdiff(needed, names(d))
  if (length(missing)) stop("Association fields missing: ", paste(missing, collapse = ", "), call. = FALSE)
  keep <- stats::complete.cases(d[, needed, drop = FALSE]) &
    is.finite(d$time_5y) & d$time_5y > 0 &
    is.finite(d$weight) & d$weight > 0 &
    is.finite(d$stratum) & is.finite(d$psu)
  d <- d[keep, needed, drop = FALSE]
  if (nrow(d) < 100L || sum(d$event_5y) < min_events) {
    stop(cohort, "/", analysis, " sample/event requirement failed: n=",
         nrow(d), ", events=", sum(d$event_5y), call. = FALSE)
  }

  basis <- Hmisc::rcspline.eval(d$ANLR_analysis, knots = knots, inclx = TRUE)
  colnames(basis) <- c("ANLR_linear", "ANLR_rcs1", "ANLR_rcs2")
  d <- cbind(d, as.data.frame(basis, check.names = FALSE))
  fit_rcs <- phase2_fit(phase2_make_design(d), colnames(basis), covariates)
  overall_p <- phase2_regterm_p(fit_rcs, colnames(basis))
  nonlinear_p <- phase2_regterm_p(fit_rcs, colnames(basis)[-1L])

  quartiles <- phase2_weighted_quantile(d$ANLR_analysis, d$weight, c(.25, .50, .75))
  if (any(diff(quartiles) <= 0)) stop("Nonunique weighted quartiles for ", analysis, call. = FALSE)
  d$ANLR_Q <- cut(d$ANLR_analysis, breaks = c(-Inf, quartiles, Inf),
                  labels = c("Q1", "Q2", "Q3", "Q4"), include.lowest = TRUE)
  fit_q <- phase2_fit(phase2_make_design(d), "ANLR_Q", covariates)
  q4 <- grep("Q4$", names(stats::coef(fit_q)), value = TRUE)
  if (length(q4) != 1L) stop("Q4 term lookup failed for ", analysis, call. = FALSE)

  d$anlr_low_2_19 <- pmin(d$ANLR_analysis, breakpoint)
  d$anlr_high_2_19 <- pmax(d$ANLR_analysis - breakpoint, 0)
  fit_piece <- phase2_fit(phase2_make_design(d),
                          c("anlr_low_2_19", "anlr_high_2_19"), covariates)
  effects <- rbind(
    phase2_term_row(fit_q, q4, cohort, analysis, "quartile_Q4_vs_Q1", nrow(d), sum(d$event_5y)),
    phase2_term_row(fit_piece, "anlr_low_2_19", cohort, analysis, "per_unit_below_2.19", nrow(d), sum(d$event_5y)),
    phase2_term_row(fit_piece, "anlr_high_2_19", cohort, analysis, "per_unit_at_or_above_2.19", nrow(d), sum(d$event_5y))
  )

  tests <- data.frame(
    cohort = cohort, analysis = analysis, n = nrow(d), deaths = sum(d$event_5y),
    overall_p = overall_p, nonlinear_p = nonlinear_p,
    q1_cut = quartiles[[1L]], q2_cut = quartiles[[2L]], q3_cut = quartiles[[3L]],
    knots = paste(knots, collapse = "|"), reference = reference,
    external_segmentation_value = breakpoint, stringsAsFactors = FALSE
  )
  support <- data.frame(
    cohort = cohort, analysis = analysis,
    range = c("below_2.19", "at_or_above_2.19"),
    n = c(sum(d$ANLR_analysis < breakpoint), sum(d$ANLR_analysis >= breakpoint)),
    deaths = c(sum(d$event_5y[d$ANLR_analysis < breakpoint]),
               sum(d$event_5y[d$ANLR_analysis >= breakpoint])),
    stringsAsFactors = FALSE
  )
  list(tests = tests, effects = effects, support = support)
}

revision_flatten <- function(results, component) {
  do.call(rbind, lapply(results, `[[`, component))
}
