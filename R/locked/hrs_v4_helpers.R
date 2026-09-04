v4_ci <- function(x, reps) {
  x <- x[is.finite(x)]
  if (length(x) < max(50L, floor(.8 * reps))) return(c(lower = NA_real_, upper = NA_real_, successful = length(x)))
  c(lower = unname(stats::quantile(x, .025, type = 6)),
    upper = unname(stats::quantile(x, .975, type = 6)), successful = length(x))
}

v4_metric_value <- function(tab, model, metric) {
  normalized <- sub("\\.risk$", "", tab$metric)
  z <- tab$estimate[tab$model == model & normalized == metric]
  if (length(z) != 1L || !is.finite(z)) stop("Metric lookup failed: ", model, "/", metric, call. = FALSE)
  z
}

v4_boot_vector <- function(boot, model, metric) {
  normalized <- sub("\\.risk$", "", boot$metric)
  z <- boot[boot$model == model & normalized == metric, c("replicate", "estimate"), drop = FALSE]
  z <- z[order(z$replicate), , drop = FALSE]
  z
}

v4_pair_delta <- function(boot, point, model_a, model_b, metric, direction, reps) {
  a <- v4_boot_vector(boot, model_a, metric)
  b <- v4_boot_vector(boot, model_b, metric)
  if (!identical(a$replicate, b$replicate)) stop("Paired bootstrap replicate alignment failed.", call. = FALSE)
  if (direction == "A_MINUS_B") {
    delta <- a$estimate - b$estimate
    point_delta <- v4_metric_value(point, model_a, metric) - v4_metric_value(point, model_b, metric)
  } else if (direction == "B_MINUS_A") {
    delta <- b$estimate - a$estimate
    point_delta <- v4_metric_value(point, model_b, metric) - v4_metric_value(point, model_a, metric)
  } else stop("Unknown delta direction.", call. = FALSE)
  ci <- v4_ci(delta, reps)
  data.frame(model_a = model_a, model_b = model_b, metric = metric,
             direction = direction, estimate = point_delta,
             ci_lower = ci[["lower"]], ci_upper = ci[["upper"]],
             successful_replicates = as.integer(ci[["successful"]]),
             stringsAsFactors = FALSE)
}

write_v4_paired_outputs <- function(boot, ablation_point, rep_point, dca_boot, reps, safe_write) {
  ablation_metrics <- c("harrell_c", "auc_60_ipcw", "average_precision_60_ipcw", "brier_60_ipcw")
  ablation <- do.call(rbind, lapply(ablation_metrics, function(metric) {
    v4_pair_delta(boot, ablation_point, "full", "reduced", metric,
                  if (metric == "brier_60_ipcw") "B_MINUS_A" else "A_MINUS_B", reps)
  }))
  ablation$favorable_direction <- c("positive_favors_full", "positive_favors_full", "positive_favors_full", "positive_favors_full")
  safe_write(ablation, "10_paired_ablation_deltas.csv")

  alternatives <- c("base_albumin", "base_NLR", "base_albumin_NLR")
  representation <- do.call(rbind, lapply(alternatives, function(model) {
    do.call(rbind, lapply(ablation_metrics, function(metric) {
      z <- v4_pair_delta(boot, rep_point, model, "base_ANLR", metric,
                         if (metric == "brier_60_ipcw") "B_MINUS_A" else "A_MINUS_B", reps)
      z$candidate_model <- model
      z$reference_model <- "base_ANLR"
      z$favorable_direction <- "positive_favors_candidate_model"
      z
    }))
  }))
  safe_write(representation, "11_paired_representation_deltas.csv")

  dca_summary <- do.call(rbind, lapply(split(dca_boot, dca_boot$threshold), function(z) {
    ci <- v4_ci(z$full_minus_reduced, reps)
    data.frame(threshold = z$threshold[[1L]],
               full_minus_reduced_net_benefit = mean(z$full_minus_reduced, na.rm = TRUE),
               ci_lower = ci[["lower"]], ci_upper = ci[["upper"]],
               successful_replicates = as.integer(ci[["successful"]]),
               stringsAsFactors = FALSE)
  }))
  dca_summary <- dca_summary[order(dca_summary$threshold), , drop = FALSE]
  safe_write(dca_summary, "12_paired_ablation_dca_deltas.csv")
  invisible(list(ablation = ablation, representation = representation, dca = dca_summary))
}

v4_term_table <- function(fit, scenario, parameterization, n, deaths) {
  beta <- stats::coef(fit)
  se <- sqrt(diag(stats::vcov(fit)))
  if (!identical(names(beta), names(se))) se <- se[names(beta)]
  data.frame(scenario = scenario, parameterization = parameterization,
             term = names(beta), n = n, deaths = deaths,
             HR = exp(as.numeric(beta)), lower = exp(as.numeric(beta - 1.96 * se)),
             upper = exp(as.numeric(beta + 1.96 * se)),
             p = 2 * stats::pnorm(-abs(as.numeric(beta / se))),
             stringsAsFactors = FALSE)
}

v4_fit_cox <- function(formula, d, weighted) {
  if (weighted) {
    design <- survey::svydesign(ids = ~psu, strata = ~stratum, weights = ~weight, nest = TRUE, data = d)
    survey::svycoxph(formula, design = design)
  } else {
    survival::coxph(formula, data = d, ties = "breslow", x = TRUE, model = TRUE)
  }
}

v4_assoc_one <- function(d, label, weighted, knots, reference, full_suite = FALSE) {
  adj <- c("AGE", "MARITAL.STATUS", "PIR", "DIABETES", "TOTAL.CANCER", "TC_mg", "SBU", "NE_P", "WBC", "MONO", "CVD_problem")
  needed <- c("time_5y", "event_5y", "ANLR", adj, if (weighted) c("weight", "stratum", "psu") else character())
  keep <- stats::complete.cases(d[, needed, drop = FALSE]) & d$time_5y > 0
  if (weighted) keep <- keep & d$weight > 0 & is.finite(d$weight) & is.finite(d$stratum) & is.finite(d$psu)
  x <- d[keep, needed, drop = FALSE]
  if (nrow(x) < 100L || sum(x$event_5y) < 50L) stop(label, " failed association sample/event gate.", call. = FALSE)
  rhs <- paste(sprintf("`%s`", adj), collapse = "+")

  f_linear <- stats::as.formula(paste("survival::Surv(time_5y,event_5y)~ANLR+", rhs))
  fit_linear <- v4_fit_cox(f_linear, x, weighted)
  terms <- v4_term_table(fit_linear, label, "continuous_raw_ANLR", nrow(x), sum(x$event_5y))

  basis <- Hmisc::rcspline.eval(x$ANLR, knots = knots, inclx = TRUE)
  colnames(basis) <- c("ANLR_linear", "ANLR_rcs1", "ANLR_rcs2")
  xr <- cbind(x, basis)
  f_rcs <- stats::as.formula(paste("survival::Surv(time_5y,event_5y)~ANLR_linear+ANLR_rcs1+ANLR_rcs2+", rhs))
  fit_rcs <- v4_fit_cox(f_rcs, xr, weighted)
  if (weighted) {
    overall <- survey::regTermTest(fit_rcs, ~ANLR_linear + ANLR_rcs1 + ANLR_rcs2)$p
    nonlinear <- survey::regTermTest(fit_rcs, ~ANLR_rcs1 + ANLR_rcs2)$p
  } else {
    f_base <- stats::as.formula(paste("survival::Surv(time_5y,event_5y)~", rhs))
    f_lin2 <- stats::as.formula(paste("survival::Surv(time_5y,event_5y)~ANLR+", rhs))
    fit_base <- survival::coxph(f_base, data = x, ties = "breslow")
    fit_lin2 <- survival::coxph(f_lin2, data = x, ties = "breslow")
    a1 <- stats::anova(fit_base, fit_rcs, test = "LRT")
    a2 <- stats::anova(fit_lin2, fit_rcs, test = "LRT")
    extract_lrt_p <- function(tab) {
      pcol <- grep("^(P|Pr)\\(", names(tab), value = TRUE)
      if (length(pcol) != 1L) stop("Could not identify the Cox LRT p-value column.", call. = FALSE)
      value <- as.numeric(tab[[pcol]][nrow(tab)])
      if (length(value) != 1L || !is.finite(value)) stop("Cox LRT p-value is nonfinite.", call. = FALSE)
      value
    }
    overall <- extract_lrt_p(a1)
    nonlinear <- extract_lrt_p(a2)
  }
  tests <- data.frame(scenario = label, weighted = weighted, n = nrow(x), deaths = sum(x$event_5y),
                      overall_p = overall, nonlinearity_p = nonlinear,
                      knots = paste(knots, collapse = "|"), reference = reference,
                      converged = all(is.finite(stats::coef(fit_rcs))), stringsAsFactors = FALSE)

  if (full_suite) {
    probs <- if (weighted) {
      as.numeric(Hmisc::wtd.quantile(x$ANLR, weights = x$weight, probs = c(.25, .5, .75), normwt = FALSE, na.rm = TRUE))
    } else as.numeric(stats::quantile(x$ANLR, c(.25, .5, .75), type = 7))
    x$ANLR_Q <- cut(x$ANLR, breaks = c(-Inf, probs, Inf), labels = c("Q1", "Q2", "Q3", "Q4"), include.lowest = TRUE)
    f_q <- stats::as.formula(paste("survival::Surv(time_5y,event_5y)~ANLR_Q+", rhs))
    fit_q <- v4_fit_cox(f_q, x, weighted)
    terms <- rbind(terms, v4_term_table(fit_q, label, "HRS_exposure_quartiles", nrow(x), sum(x$event_5y)))
    x$anlr_low_2_19 <- pmin(x$ANLR, 2.19)
    x$anlr_high_2_19 <- pmax(x$ANLR - 2.19, 0)
    f_pw <- stats::as.formula(paste("survival::Surv(time_5y,event_5y)~anlr_low_2_19+anlr_high_2_19+", rhs))
    fit_pw <- v4_fit_cox(f_pw, x, weighted)
    terms <- rbind(terms, v4_term_table(fit_pw, label, "published_breakpoint_2.19", nrow(x), sum(x$event_5y)))
  }
  list(terms = terms, tests = tests, fit_rcs = fit_rcs, data = x)
}

run_v4_association_sensitivities <- function(hrs, fb, candidate, primary_outcome, training, knots, reference, safe_write) {
  src <- fb$source
  make_data <- function(out, mask) {
    idx <- which(mask & out$outcome_usable)
    data.frame(time_5y = out$time_5y[idx], event_5y = out$event_5y[idx],
               fb$features[idx, , drop = FALSE], weight = as.numeric(src$PVBSWGTR[idx]),
               stratum = as.numeric(src$STRATUM[idx]), psu = as.numeric(src$SECU[idx]), check.names = FALSE)
  }
  primary_data <- make_data(primary_outcome, candidate)
  nh_age <- training$raw_training_data$AGE
  hrs_age <- primary_data$AGE
  nh_q <- stats::quantile(nh_age, c(.01, .99), na.rm = TRUE, type = 7)
  hrs_q <- stats::quantile(hrs_age, c(.01, .99), na.rm = TRUE, type = 7)
  common <- c(lower = max(nh_q[[1L]], hrs_q[[1L]]), upper = min(nh_q[[2L]], hrs_q[[2L]]))
  if (common[["lower"]] >= common[["upper"]]) stop("Common-age support gate failed.", call. = FALSE)

  short_out <- construct_followup_scenario(hrs, TIMING_SCENARIOS[TIMING_SCENARIOS$scenario == "SHORT_FOLLOWUP_BOUND", , drop = FALSE])
  long_out <- construct_followup_scenario(hrs, TIMING_SCENARIOS[TIMING_SCENARIOS$scenario == "LONG_FOLLOWUP_BOUND", , drop = FALSE])
  landmark_mask <- candidate & primary_outcome$outcome_usable & primary_outcome$time_5y > 24
  landmark_out <- primary_outcome
  landmark_out$time_5y <- primary_outcome$time_5y - 24
  landmark_out$outcome_usable <- primary_outcome$outcome_usable & primary_outcome$time_5y > 24

  scenarios <- list(
    PRIMARY_SURVEY = list(data = primary_data, weighted = TRUE, full = TRUE),
    PRIMARY_UNWEIGHTED = list(data = primary_data, weighted = FALSE, full = TRUE),
    SHORT_TIMING_SURVEY = list(data = make_data(short_out, candidate), weighted = TRUE, full = FALSE),
    LONG_TIMING_SURVEY = list(data = make_data(long_out, candidate), weighted = TRUE, full = FALSE),
    LANDMARK_24_MONTH_SURVEY = list(data = make_data(landmark_out, landmark_mask), weighted = TRUE, full = FALSE),
    COMMON_AGE_SUPPORT_SURVEY = list(data = primary_data[is.finite(primary_data$AGE) & primary_data$AGE >= common[["lower"]] & primary_data$AGE <= common[["upper"]], , drop = FALSE], weighted = TRUE, full = FALSE)
  )
  fits <- lapply(names(scenarios), function(nm) {
    s <- scenarios[[nm]]
    v4_assoc_one(s$data, nm, s$weighted, knots, reference, s$full)
  })
  names(fits) <- names(scenarios)
  safe_write(do.call(rbind, lapply(fits, `[[`, "terms")), "14_association_parameterizations_and_sensitivities.csv")
  safe_write(do.call(rbind, lapply(fits, `[[`, "tests")), "15_association_rcs_sensitivity_tests.csv")

  primary <- fits$PRIMARY_SURVEY$data
  support_breaks <- c(-Inf, knots, Inf)
  interval <- cut(primary$ANLR, support_breaks, include.lowest = TRUE)
  interval_counts <- as.numeric(tapply(primary$event_5y, interval, sum))
  support <- data.frame(
    item = c("ANLR_min", "ANLR_p01", "ANLR_p25", "ANLR_median", "ANLR_p75", "ANLR_p99", "ANLR_max",
             paste0("deaths_interval_", seq_len(length(support_breaks) - 1L)), "common_age_lower", "common_age_upper", "legacy_breakpoint_2.01"),
    value = c(min(primary$ANLR), stats::quantile(primary$ANLR, .01), stats::quantile(primary$ANLR, .25),
              stats::median(primary$ANLR), stats::quantile(primary$ANLR, .75), stats::quantile(primary$ANLR, .99), max(primary$ANLR),
              rep(NA_real_, length(interval_counts)), common[["lower"]], common[["upper"]], NA_real_),
    event_count = c(rep(NA_real_, 7L), interval_counts, NA_real_, NA_real_, NA_real_),
    status = c(rep("OBSERVED_AGGREGATE", 7L), rep("EVENT_SUPPORT_GATE", length(support_breaks) - 1L),
               "OUTCOME_BLIND_OVERLAP", "OUTCOME_BLIND_OVERLAP", "DELETED_UNRECOVERABLE_NOT_RUN"),
    stringsAsFactors = FALSE)
  safe_write(support, "16_association_support_and_decisions.csv")

  ph_unweighted <- survival::cox.zph(fits$PRIMARY_UNWEIGHTED$fit_rcs, transform = "km")
  safe_write(data.frame(analysis = "PRIMARY_UNWEIGHTED_RCS", term = rownames(ph_unweighted$table),
                        chisq = ph_unweighted$table[, "chisq"], df = ph_unweighted$table[, "df"],
                        p = ph_unweighted$table[, "p"], stringsAsFactors = FALSE),
             "17_unweighted_rcs_ph_diagnostics.csv")
  invisible(fits)
}

v4_smd_cont <- function(a, b) {
  a <- a[is.finite(a)]; b <- b[is.finite(b)]
  den <- sqrt((stats::var(a) + stats::var(b)) / 2)
  if (!is.finite(den) || den == 0) NA_real_ else (mean(a) - mean(b)) / den
}

v4_smd_binary <- function(pa, pb) {
  den <- sqrt((pa * (1 - pa) + pb * (1 - pb)) / 2)
  if (!is.finite(den) || den == 0) NA_real_ else (pa - pb) / den
}

write_v4_cross_cohort <- function(training, hrs_raw, hrs_event, safe_write) {
  nh <- training$raw_training_data
  continuous <- c("ANLR", "AGE", "PIR", "TC_mg", "SBU", "NE_P", "WBC", "MONO")
  cont <- do.call(rbind, lapply(continuous, function(v) {
    a <- as.numeric(nh[[v]]); b <- as.numeric(hrs_raw[[v]])
    data.frame(feature = v, level = "continuous", nhanes_n = sum(is.finite(a)), hrs_n = sum(is.finite(b)),
               nhanes_missing_percent = 100 * mean(!is.finite(a)), hrs_missing_percent = 100 * mean(!is.finite(b)),
               nhanes_mean = mean(a, na.rm = TRUE), nhanes_sd = stats::sd(a, na.rm = TRUE),
               hrs_mean = mean(b, na.rm = TRUE), hrs_sd = stats::sd(b, na.rm = TRUE),
               nhanes_p01 = stats::quantile(a, .01, na.rm = TRUE), nhanes_p99 = stats::quantile(a, .99, na.rm = TRUE),
               hrs_p01 = stats::quantile(b, .01, na.rm = TRUE), hrs_p99 = stats::quantile(b, .99, na.rm = TRUE),
               standardized_difference = v4_smd_cont(a, b), stringsAsFactors = FALSE)
  }))
  categorical_specs <- list(MARITAL.STATUS = c(0, 1, 2), DIABETES = c(0, 1), TOTAL.CANCER = c(0, 1), CVD_problem = c(0, 1))
  cat_rows <- do.call(rbind, lapply(names(categorical_specs), function(v) {
    a <- as.numeric(nh[[v]]); b <- as.numeric(hrs_raw[[v]])
    do.call(rbind, lapply(categorical_specs[[v]], function(level) {
      pa <- mean(a == level, na.rm = TRUE); pb <- mean(b == level, na.rm = TRUE)
      data.frame(feature = v, level = as.character(level), nhanes_n = sum(is.finite(a)), hrs_n = sum(is.finite(b)),
                 nhanes_missing_percent = 100 * mean(!is.finite(a)), hrs_missing_percent = 100 * mean(!is.finite(b)),
                 nhanes_mean = 100 * pa, nhanes_sd = NA_real_, hrs_mean = 100 * pb, hrs_sd = NA_real_,
                 nhanes_p01 = NA_real_, nhanes_p99 = NA_real_, hrs_p01 = NA_real_, hrs_p99 = NA_real_,
                 standardized_difference = v4_smd_binary(pa, pb), stringsAsFactors = FALSE)
    }))
  }))
  safe_write(rbind(cont, cat_rows), "18_cross_cohort_predictor_summary.csv")
  safe_write(data.frame(cohort = c("NHANES_model_development", "HRS_external_evaluation"),
                        n = c(nrow(nh), nrow(hrs_raw)), five_year_deaths = c(sum(nh$event_5y), sum(hrs_event)),
                        five_year_death_percent = 100 * c(mean(nh$event_5y), mean(hrs_event)),
                        weighting = "unweighted_analysis_sample", stringsAsFactors = FALSE),
             "19_cross_cohort_outcome_summary.csv")
}

write_v4_manifest <- function(run_dir, safe_write) {
  files <- list.files(run_dir, full.names = TRUE, recursive = FALSE)
  files <- files[file.info(files)$isdir %in% FALSE]
  files <- files[basename(files) != "20_output_manifest.csv"]
  safe_write(data.frame(output_file = basename(files), size_bytes = file.info(files)$size,
                        md5 = unname(tools::md5sum(files)), aggregate_only = TRUE,
                        contains_identifiers = FALSE, contains_participant_rows = FALSE,
                        stringsAsFactors = FALSE), "20_output_manifest.csv")
}
