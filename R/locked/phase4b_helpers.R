phase4b_common_curve <- function(analyzed_data, cohort, specification, covariates, knots,
                                 reference = 2.20, display_lower = 0.606382979,
                                 display_upper = 6.75, grid_n = 401L) {
  d <- analyzed_data
  basis <- Hmisc::rcspline.eval(d$ANLR_analysis, knots = knots, inclx = TRUE)
  colnames(basis) <- c("ANLR_linear", "ANLR_rcs1", "ANLR_rcs2")
  d[, colnames(basis)] <- as.data.frame(basis, check.names = FALSE)
  fit <- phase2_fit(phase2_make_design(d), colnames(basis), covariates)
  lower <- max(min(d$ANLR_analysis), display_lower)
  upper <- min(max(d$ANLR_analysis), display_upper)
  if (!is.finite(lower) || !is.finite(upper) || lower >= reference || upper <= reference) {
    stop(cohort, "/", specification, " common-grid support gate failed.", call. = FALSE)
  }
  grid <- seq(lower, upper, length.out = grid_n)
  gb <- Hmisc::rcspline.eval(grid, knots = knots, inclx = TRUE)
  rb <- as.numeric(Hmisc::rcspline.eval(reference, knots = knots, inclx = TRUE))
  delta <- sweep(gb, 2L, rb, "-")
  terms <- colnames(basis)
  beta <- stats::coef(fit)[terms]
  V <- stats::vcov(fit)[terms, terms, drop = FALSE]
  lp <- as.vector(delta %*% beta)
  se <- sqrt(pmax(0, rowSums((delta %*% V) * delta)))
  data.frame(
    cohort = cohort, specification = specification, ANLR = grid,
    reference = reference, HR = exp(lp), lower = exp(lp - 1.959964 * se),
    upper = exp(lp + 1.959964 * se), stringsAsFactors = FALSE
  )
}

phase4b_high_range_diagnostic <- function(curve, evaluation_x = 6.50, reference = 2.20) {
  support <- curve[curve$ANLR >= reference, , drop = FALSE]
  z <- support[support$ANLR <= evaluation_x, , drop = FALSE]
  if (nrow(z) < 5L || max(support$ANLR) < evaluation_x) {
    return(data.frame(
      cohort = unique(curve$cohort), specification = unique(curve$specification),
      evaluation_x = evaluation_x, support_reaches_evaluation_x = FALSE,
      hr_at_evaluation_x = NA_real_, lower_at_evaluation_x = NA_real_, upper_at_evaluation_x = NA_real_,
      post_reference_min_hr = NA_real_, post_reference_min_x = NA_real_,
      absolute_rebound = NA_real_, relative_rebound = NA_real_, positive_step_fraction = NA_real_,
      stringsAsFactors = FALSE
    ))
  }
  hr_x <- stats::approx(support$ANLR, support$HR, xout = evaluation_x, rule = 1)$y
  lo_x <- stats::approx(support$ANLR, support$lower, xout = evaluation_x, rule = 1)$y
  hi_x <- stats::approx(support$ANLR, support$upper, xout = evaluation_x, rule = 1)$y
  min_i <- which.min(z$HR)
  min_hr <- z$HR[[min_i]]
  data.frame(
    cohort = unique(curve$cohort), specification = unique(curve$specification),
    evaluation_x = evaluation_x, support_reaches_evaluation_x = TRUE,
    hr_at_evaluation_x = hr_x, lower_at_evaluation_x = lo_x, upper_at_evaluation_x = hi_x,
    post_reference_min_hr = min_hr, post_reference_min_x = z$ANLR[[min_i]],
    absolute_rebound = hr_x - min_hr, relative_rebound = hr_x / min_hr,
    positive_step_fraction = mean(diff(z$HR) > 0), stringsAsFactors = FALSE
  )
}

phase4b_stability_gate <- function(tests, effects) {
  specifications <- c("winsorized_primary", "raw_sensitivity", "trimmed_sensitivity")
  if (!all(specifications %in% tests$specification)) stop("Three-specification tests are incomplete.", call. = FALSE)
  sign_class <- function(x) ifelse(x > 1, 1L, ifelse(x < 1, -1L, 0L))
  get_effect <- function(parameterization) {
    z <- effects[effects$parameterization == parameterization, , drop = FALSE]
    z[match(specifications, z$specification), , drop = FALSE]
  }
  q <- get_effect("quartile_Q4_vs_Q1")
  low <- get_effect("per_unit_below_2.19")
  t <- tests[match(specifications, tests$specification), , drop = FALSE]
  data.frame(
    specification = specifications,
    nonlinear_p_below_0_05 = t$nonlinear_p < 0.05,
    q4_vs_q1_direction = sign_class(q$HR),
    below_2_19_direction = sign_class(low$HR),
    primary_analysis_changed = FALSE,
    stringsAsFactors = FALSE
  )
}
