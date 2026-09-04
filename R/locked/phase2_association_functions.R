options(stringsAsFactors = FALSE, warn = 1, scipen = 999, width = 180)

phase2_assert_packages <- function() {
  required <- c("survey", "survival", "Hmisc", "readr")
  missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) stop("Install required R packages: ", paste(missing, collapse = ", "), call. = FALSE)
}

phase2_weighted_quantile <- function(x, w, probs) {
  as.numeric(Hmisc::wtd.quantile(x, weights = w, probs = probs, normwt = FALSE, na.rm = TRUE))
}

phase2_make_design <- function(d) {
  survey::svydesign(ids = ~psu, strata = ~stratum, weights = ~weight, nest = TRUE, data = d)
}

phase2_fit <- function(design, terms, covariates) {
  rhs <- paste(c(terms, sprintf("`%s`", covariates)), collapse = "+")
  survey::svycoxph(
    stats::as.formula(paste("survival::Surv(time_5y,event_5y)~", rhs)),
    design = design, method = "breslow", x = TRUE, model = TRUE
  )
}

phase2_term_row <- function(fit, term, cohort, specification, parameterization, n, deaths) {
  beta <- unname(stats::coef(fit)[term])
  variance <- stats::vcov(fit)[term, term]
  if (length(beta) != 1L || !is.finite(beta) || !is.finite(variance) || variance < 0) stop("Term extraction failed: ", term, call. = FALSE)
  se <- sqrt(variance)
  data.frame(
    cohort = cohort, specification = specification, parameterization = parameterization,
    term = term, n = n, deaths = deaths, HR = exp(beta), lower = exp(beta - 1.959964 * se),
    upper = exp(beta + 1.959964 * se), p = 2 * stats::pnorm(abs(beta / se), lower.tail = FALSE),
    stringsAsFactors = FALSE
  )
}

phase2_regterm_p <- function(fit, terms) {
  z <- survey::regTermTest(fit, stats::as.formula(paste("~", paste(terms, collapse = "+"))), method = "Wald")
  p <- if (!is.null(z$p)) z$p else if (!is.null(z$pvalue)) z$pvalue else NA_real_
  p <- as.numeric(p)[1L]
  if (!is.finite(p)) stop("Nonfinite survey Wald p-value.", call. = FALSE)
  p
}

phase2_profile_breakpoint <- function(d, exposure, covariates, cohort, specification, step = 0.01) {
  bounds <- phase2_weighted_quantile(exposure, d$weight, c(.05, .95))
  lo <- ceiling(bounds[[1L]] / step) * step
  hi <- floor(bounds[[2L]] / step) * step
  candidates <- seq(lo, hi, by = step)
  if (length(candidates) < 25L || min(candidates) >= 2.19 || max(candidates) <= 2.19) stop("Breakpoint search-support gate failed.", call. = FALSE)
  ll <- rep(NA_real_, length(candidates))
  warning_flag <- rep(FALSE, length(candidates))
  for (i in seq_along(candidates)) {
    cpoint <- candidates[[i]]
    z <- d
    z$bp_low <- pmin(exposure, cpoint)
    z$bp_high <- pmax(exposure - cpoint, 0)
    fit <- tryCatch(
      withCallingHandlers(
        phase2_fit(phase2_make_design(z), c("bp_low", "bp_high"), covariates),
        warning = function(w) {
          if (grepl("coefficient may be infinite|did not converge", conditionMessage(w), ignore.case = TRUE)) warning_flag[[i]] <<- TRUE
          invokeRestart("muffleWarning")
        }
      ),
      error = function(e) NULL
    )
    if (!is.null(fit) && !warning_flag[[i]] && all(is.finite(stats::coef(fit))) &&
        length(fit$ll) >= 2L && is.finite(fit$ll[[2L]])) ll[[i]] <- fit$ll[[2L]]
  }
  ok <- is.finite(ll)
  if (sum(ok) < .9 * length(candidates)) stop("Too few successful breakpoint-profile fits.", call. = FALSE)
  best_i <- which.max(ll)
  cutoff <- stats::qchisq(.95, df = 1)
  support <- ok & 2 * (ll[[best_i]] - ll) <= cutoff
  if (!any(support)) stop("Empty breakpoint profile support set.", call. = FALSE)
  profile <- data.frame(
    cohort = cohort, specification = specification, candidate = candidates,
    partial_loglik = ll, delta_deviance = 2 * (ll[[best_i]] - ll),
    warning_rejected = warning_flag, in_approx_95_support = support, stringsAsFactors = FALSE
  )
  summary <- data.frame(
    cohort = cohort, specification = specification,
    search_p05 = bounds[[1L]], search_p95 = bounds[[2L]], grid_lower = min(candidates), grid_upper = max(candidates),
    grid_step = step, estimated_breakpoint = candidates[[best_i]],
    profile_95_lower = min(candidates[support]), profile_95_upper = max(candidates[support]),
    contains_2_19 = min(candidates[support]) <= 2.19 && max(candidates[support]) >= 2.19,
    support_touches_lower_boundary = min(candidates[support]) == min(candidates),
    support_touches_upper_boundary = max(candidates[support]) == max(candidates),
    successful_grid_fits = sum(ok), warning_rejected_grid_fits = sum(warning_flag), total_grid_fits = length(candidates),
    criterion = "maximum survey-weighted Breslow partial log likelihood",
    interval = "approximate profile partial-likelihood support: delta deviance <= chi-square(1,0.95)",
    stringsAsFactors = FALSE
  )
  list(summary = summary, profile = profile)
}

phase2_analyze_specification <- function(base_data, exposure, cohort, specification, covariates, knots, reference = 2.20, breakpoint = 2.19) {
  d <- base_data
  d$ANLR_analysis <- as.numeric(exposure)
  needed <- c("time_5y", "event_5y", "ANLR_analysis", covariates, "weight", "stratum", "psu")
  keep <- stats::complete.cases(d[, needed, drop = FALSE]) & d$time_5y > 0 & d$weight > 0 &
    is.finite(d$weight) & is.finite(d$stratum) & is.finite(d$psu)
  d <- d[keep, needed, drop = FALSE]
  if (nrow(d) < 100L || sum(d$event_5y) < 50L) stop(cohort, "/", specification, " sample/event gate failed.", call. = FALSE)
  basis <- Hmisc::rcspline.eval(d$ANLR_analysis, knots = knots, inclx = TRUE)
  colnames(basis) <- c("ANLR_linear", "ANLR_rcs1", "ANLR_rcs2")
  d <- cbind(d, as.data.frame(basis, check.names = FALSE))
  design <- phase2_make_design(d)
  fit_rcs <- phase2_fit(design, colnames(basis), covariates)
  overall_p <- phase2_regterm_p(fit_rcs, colnames(basis))
  nonlinear_p <- phase2_regterm_p(fit_rcs, colnames(basis)[-1L])

  qs <- phase2_weighted_quantile(d$ANLR_analysis, d$weight, c(.25, .50, .75))
  if (any(diff(qs) <= 0)) stop("Nonunique weighted quartile boundaries.", call. = FALSE)
  d$ANLR_Q <- cut(d$ANLR_analysis, breaks = c(-Inf, qs, Inf), labels = c("Q1", "Q2", "Q3", "Q4"), include.lowest = TRUE)
  fit_q <- phase2_fit(phase2_make_design(d), "ANLR_Q", covariates)
  q4_term <- grep("Q4$", names(stats::coef(fit_q)), value = TRUE)
  if (length(q4_term) != 1L) stop("Q4 coefficient lookup failed.", call. = FALSE)

  d$anlr_low_2_19 <- pmin(d$ANLR_analysis, breakpoint)
  d$anlr_high_2_19 <- pmax(d$ANLR_analysis - breakpoint, 0)
  fit_piece <- phase2_fit(phase2_make_design(d), c("anlr_low_2_19", "anlr_high_2_19"), covariates)
  effects <- rbind(
    phase2_term_row(fit_q, q4_term, cohort, specification, "quartile_Q4_vs_Q1", nrow(d), sum(d$event_5y)),
    phase2_term_row(fit_piece, "anlr_low_2_19", cohort, specification, "per_unit_below_2.19", nrow(d), sum(d$event_5y)),
    phase2_term_row(fit_piece, "anlr_high_2_19", cohort, specification, "per_unit_at_or_above_2.19", nrow(d), sum(d$event_5y))
  )
  tests <- data.frame(
    cohort = cohort, specification = specification, n = nrow(d), deaths = sum(d$event_5y),
    overall_p = overall_p, nonlinear_p = nonlinear_p,
    q1_cut = qs[[1L]], q2_cut = qs[[2L]], q3_cut = qs[[3L]],
    knots = paste(knots, collapse = "|"), reference = reference, breakpoint = breakpoint,
    lower_tail_n = sum(d$ANLR_analysis == min(d$ANLR_analysis)),
    upper_tail_n = sum(d$ANLR_analysis == max(d$ANLR_analysis)),
    stringsAsFactors = FALSE
  )

  grid <- seq(min(d$ANLR_analysis), max(d$ANLR_analysis), length.out = 301L)
  gb <- Hmisc::rcspline.eval(grid, knots = knots, inclx = TRUE)
  rb <- as.numeric(Hmisc::rcspline.eval(reference, knots = knots, inclx = TRUE))
  delta <- sweep(gb, 2L, rb, "-")
  terms <- colnames(basis)
  beta <- stats::coef(fit_rcs)[terms]
  V <- stats::vcov(fit_rcs)[terms, terms, drop = FALSE]
  lp <- as.vector(delta %*% beta)
  se <- sqrt(pmax(0, rowSums((delta %*% V) * delta)))
  curve <- data.frame(cohort = cohort, specification = specification, ANLR = grid, reference = reference,
                      HR = exp(lp), lower = exp(lp - 1.959964 * se), upper = exp(lp + 1.959964 * se), stringsAsFactors = FALSE)
  bp <- phase2_profile_breakpoint(d, d$ANLR_analysis, covariates, cohort, specification)
  list(data = d, tests = tests, effects = effects, curve = curve, breakpoint = bp)
}

phase2_weighted_hat <- function(X, weights) {
  X <- as.matrix(X); weights <- as.numeric(weights); weights <- weights / mean(weights)
  if (any(!is.finite(X)) || any(!is.finite(weights)) || any(weights <= 0)) stop("Invalid leverage inputs.", call. = FALSE)
  q <- qr(X * sqrt(weights), LAPACK = FALSE)
  if (q$rank < ncol(X)) stop("Weighted leverage matrix is rank deficient.", call. = FALSE)
  rowSums(qr.Q(q, complete = FALSE)^2)
}

phase2_leverage <- function(base_data, exposure, raw_exposure, cohort, specification, knots) {
  basis <- Hmisc::rcspline.eval(exposure, knots = knots, inclx = TRUE)
  colnames(basis) <- c("ANLR_linear", "ANLR_rcs1", "ANLR_rcs2")
  X <- stats::model.matrix(~ANLR_linear + ANLR_rcs1 + ANLR_rcs2, data = as.data.frame(basis))
  h <- phase2_weighted_hat(X, base_data$weight)
  group <- raw_exposure > 4.4
  data.frame(
    cohort = cohort, specification = specification, n = length(h), raw_anlr_gt_4_4_n = sum(group),
    max_single_leverage = max(h), anlr_at_max_leverage = raw_exposure[[which.max(h)]],
    total_leverage = sum(h), raw_anlr_gt_4_4_leverage_sum = sum(h[group]),
    raw_anlr_gt_4_4_leverage_share = sum(h[group]) / sum(h),
    median_leverage = stats::median(h), p95_leverage = unname(stats::quantile(h, .95, type = 7)),
    stringsAsFactors = FALSE
  )
}

phase2_qualitative_gate <- function(tests, effects, breakpoints) {
  specs <- c("winsorized_primary", "raw_sensitivity")
  if (!all(specs %in% tests$specification)) stop("Qualitative gate lacks both specifications.", call. = FALSE)
  tw <- tests[match(specs, tests$specification), ]
  get_effect <- function(parameterization) {
    z <- effects[effects$parameterization == parameterization, ]
    z <- z[match(specs, z$specification), ]
    z
  }
  sign_class <- function(hr) ifelse(hr > 1, 1L, ifelse(hr < 1, -1L, 0L))
  q <- get_effect("quartile_Q4_vs_Q1")
  low <- get_effect("per_unit_below_2.19")
  rows <- data.frame(
    criterion = c(
      "winsorized_nonlinearity_remains_significant",
      "Q4_vs_Q1_direction_preserved",
      "below_2.19_direction_preserved"
    ),
    winsorized = c(
      tw$nonlinear_p[[1L]] < .05,
      sign_class(q$HR[[1L]]),
      sign_class(low$HR[[1L]])
    ),
    raw = c(
      tw$nonlinear_p[[2L]] < .05,
      sign_class(q$HR[[2L]]),
      sign_class(low$HR[[2L]])
    ),
    stringsAsFactors = FALSE
  )
  rows$pass <- c(
    isTRUE(as.logical(rows$winsorized[[1L]])),
    isTRUE(rows$winsorized[[2L]] == rows$raw[[2L]]),
    isTRUE(rows$winsorized[[3L]] == rows$raw[[3L]])
  )
  rows$author_rule <- c(
    "Stop only if winsorized nonlinearity is no longer significant",
    "Stop only if Q4 versus Q1 direction reverses",
    "Stop only if the below-2.19 direction reverses"
  )
  rows
}
