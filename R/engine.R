# Core Bayes Factor Function compute engine (`BFF` 5.0.0) with per-study
# BLAKE3 CAS step caching, multi-study aggregation (looping outside steps),
# support interval estimation, and pure-R prior/posterior density curves.

.BFF_CITATION_JOHNSON_2023 <- paste0(
  "Johnson, V. E., Pramanik, S., & Shudde, R. (2023). ",
  "Bayes factor functions for reporting outcomes of hypothesis tests. ",
  "Proceedings of the National Academy of Sciences, 120(8), e2217331120."
)

.BFF_CITATION_DATTA_2025 <- paste0(
  "Datta, S., Guha, R., Shudde, R., & Johnson, V. E. (2025). ",
  "Bayes factors functions based on test statistics and non-local moment prior densities. ",
  "Statistics & Probability Letters, 219, 110330."
)

.BFF_TEST_META <- list(
  OSZT  = list(title = "One Sample Z-Test",          effect_size = "Cohen's d", directional = TRUE),
  ISZT  = list(title = "Independent Samples Z-Test", effect_size = "Cohen's d", directional = TRUE),
  OSTT  = list(title = "One Sample T-Test",          effect_size = "Cohen's d", directional = TRUE),
  ISTT  = list(title = "Independent Samples T-Test", effect_size = "Cohen's d", directional = TRUE),
  ANOVA = list(title = "ANOVA",                      effect_size = "Cohen's f", directional = FALSE),
  Chi2  = list(title = "Chi\u00b2 Test",             effect_size = "Cohen's w", directional = FALSE)
)

.bff_alt_to_r <- function(alt_qml) {
  switch(jaspBayesNg::jb_normalize_hypothesis(alt_qml), greater = "greater", less = "less", "two.sided")
}

.bff_validate_study_params <- function(test_kind, stat, n_or_n1, n2_or_df1, df2, r,
                                       omega_value = NULL) {
  if (!is.finite(r) || r < 1.0) {
    stop("Prior dispersion r must be finite and at least 1.", call. = FALSE)
  }
  if (!is.null(omega_value) && (!is.finite(omega_value) || omega_value <= 0.0)) {
    stop("Prior mode value must be finite and strictly positive.", call. = FALSE)
  }
  if (!is.finite(stat)) {
    stop("Test statistic must be finite.", call. = FALSE)
  }

  if (test_kind %in% c("OSZT", "OSTT")) {
    if (!is.finite(n_or_n1) || n_or_n1 <= 2.0) {
      stop("Degrees of freedom must be greater than 1 (sample size must be greater than 2).", call. = FALSE)
    }
  } else if (test_kind %in% c("ISZT", "ISTT")) {
    if (!is.finite(n_or_n1) || !is.finite(n2_or_df1) || n_or_n1 < 1.0 || n2_or_df1 < 1.0) {
      stop("Group sample sizes must be at least 1.", call. = FALSE)
    }
    if ((n_or_n1 + n2_or_df1) <= 3.0) {
      stop("Degrees of freedom must be greater than 1 (total sample size n1 + n2 must be greater than 3).", call. = FALSE)
    }
  } else if (identical(test_kind, "ANOVA")) {
    if (stat < 0.0) stop("F-statistic must be finite and non-negative.", call. = FALSE)
    if (!is.finite(n_or_n1) || n_or_n1 < 1.0) stop("Sample size must be finite and at least 1.", call. = FALSE)
    if (!is.finite(n2_or_df1) || n2_or_df1 < 1.0) stop("Numerator degrees of freedom (df1) must be finite and at least 1.", call. = FALSE)
    if (!is.finite(df2) || df2 < 1.0) stop("Denominator degrees of freedom (df2) must be finite and at least 1.", call. = FALSE)
  } else if (identical(test_kind, "Chi2")) {
    if (stat < 0.0) stop("Chi\u00b2 statistic must be finite and non-negative.", call. = FALSE)
    if (!is.finite(n_or_n1) || n_or_n1 < 1.0) stop("Sample size must be finite and at least 1.", call. = FALSE)
    if (!is.finite(n2_or_df1) || n2_or_df1 < 1.0) stop("Degrees of freedom must be finite and at least 1.", call. = FALSE)
  } else {
    stop(sprintf("Unsupported test kind: '%s'.", test_kind), call. = FALSE)
  }
  invisible(TRUE)
}

# ── Corrected Exact Chi-Squared BFF Engine (Johnson et al. 2023; Datta et al. 2025) ──
# Bypasses two confirmed upstream bugs in CRAN `BFF` 5.0.0:
#   1. `BFF:::BFF_chi2_test()` uses `2 * (1 + tau2^2)` instead of `2 * (1 + tau2)` in
#      the 1F1 argument (up to >3,000x error for moderate/large tau2).
#   2. `BFF:::get_count_tau2()` multiplies the numerator by a spurious extra `* k`
#      factor (`n * w^2 * k / (2 * (k/2 + r - 1))` instead of `n * w^2 / (k + 2*r - 2)`).
# Evaluates log(1F1(b + r; b; w)) strictly in log space to prevent overflow across
# extreme chi2 statistics and arbitrary integer or fractional r >= 1.

.bff_log_hyp1f1_b_plus_r <- function(b, r, w) {
  if (!is.finite(w) || w < 0.0) return(NA_real_)
  if (w == 0.0) return(0.0)
  if (r == 0.0) return(w)
  if (abs(r - 1.0) <= 1e-12) return(w + log1p(w / b))

  # Exact Kummer finite polynomial for integer r >= 1:
  # 1F1(b + r; b; w) = exp(w) * sum_{j=0}^r C(r, j) * w^j / (b)_j
  if (r >= 1.0 && abs(r - round(r)) <= 1e-12) {
    ri <- as.integer(round(r))
    jj <- seq.int(0L, ri)
    log_terms <- lchoose(ri, jj) + jj * log(w) - (lgamma(b + jj) - lgamma(b))
    m <- max(log_terms)
    return(w + m + log(sum(exp(log_terms - m))))
  }

  # Strictly positive power series summed outward from peak index j0 ~ w + r
  a <- b + r
  log_w <- log(w)
  j0 <- max(0.0, floor(w + r + 0.5))
  peak <- (lgamma(a + j0) - lgamma(a)) - (lgamma(b + j0) - lgamma(b)) + j0 * log_w - lgamma(j0 + 1.0)

  while (j0 > 0.0) {
    cand <- peak + log(j0) + log(b + j0 - 1.0) - log_w - log(a + j0 - 1.0)
    if (cand > peak) {
      j0 <- j0 - 1.0
      peak <- cand
    } else {
      break
    }
  }
  repeat {
    cand <- peak + log(a + j0) + log_w - log(b + j0) - log(j0 + 1.0)
    if (cand > peak) {
      j0 <- j0 + 1.0
      peak <- cand
    } else {
      break
    }
  }

  total <- 1.0
  cutoff <- -42.0

  cur <- peak
  j <- j0
  repeat {
    cur <- cur + log(a + j) + log_w - log(b + j) - log(j + 1.0)
    j <- j + 1.0
    d <- cur - peak
    if (d < cutoff) break
    total <- total + exp(d)
  }

  cur <- peak
  j <- j0
  while (j > 0.0) {
    cur <- cur + log(j) + log(b + j - 1.0) - log_w - log(a + j - 1.0)
    j <- j - 1.0
    d <- cur - peak
    if (d < cutoff) break
    total <- total + exp(d)
  }

  peak + log(total)
}

.bff_chi2_tau2 <- function(n, k, omega, r = 1.0) {
  (as.numeric(n) * (as.numeric(omega)^2)) / (as.numeric(k) + 2.0 * as.numeric(r) - 2.0)
}

.bff_log_bf10_chi2_single <- function(chi2_stat, df, tau2, r = 1.0) {
  k <- as.numeric(df)[1L]
  h <- as.numeric(chi2_stat)[1L]
  t2 <- as.numeric(tau2)[1L]
  rv <- as.numeric(r)[1L]
  if (t2 <= 0.0) return(0.0)
  w_arg <- 0.5 * (t2 / (1.0 + t2)) * h
  -(0.5 * k + rv) * log1p(t2) + .bff_log_hyp1f1_b_plus_r(0.5 * k, rv, w_arg)
}

.bff_chi2_test_bff <- function(chi2_stat, n, df, omega = NULL,
                               omega_sequence = if (is.null(omega)) seq(0.01, 3, by = 0.01),
                               r = 1.0) {
  rv <- as.numeric(r)[1L]
  if (!is.finite(rv) || rv < 1.0) {
    stop("r must be greater than or equal to 1", call. = FALSE)
  }
  chi2_v <- as.numeric(chi2_stat)
  n_v <- rep_len(as.numeric(n), length(chi2_v))
  df_v <- rep_len(as.numeric(df), length(chi2_v))
  target_omega <- if (!is.null(omega)) as.numeric(omega) else as.numeric(omega_sequence)

  results <- vapply(target_omega, function(om) {
    tau2_v <- .bff_chi2_tau2(n = n_v, k = df_v, omega = om, r = rv)
    sum(vapply(seq_along(chi2_v), function(i) {
      .bff_log_bf10_chi2_single(chi2_stat = chi2_v[i], df = df_v[i], tau2 = tau2_v[i], r = rv)
    }, numeric(1L)))
  }, numeric(1L))

  if (is.null(omega)) {
    h0_idx <- which(target_omega >= 0.1)
    if (length(h0_idx) > 0L) {
      min_rel <- which.min(results[h0_idx])
      min_i <- h0_idx[min_rel]
      log_bf_h0 <- results[min_i]
      omega_h0 <- target_omega[min_i]
    } else {
      log_bf_h0 <- NA_real_
      omega_h0 <- NA_real_
    }
    log_bf <- c(0.0, results)
    omega_grid <- c(0.0, target_omega)
    idx_max <- which.max(log_bf)
    this_log_bf <- log_bf[idx_max]
    this_omega <- omega_grid[idx_max]
  } else {
    log_bf_h0 <- NULL
    omega_h0 <- NULL
    this_log_bf <- results
    this_omega <- target_omega
  }

  output <- list(
    log_bf_h1    = this_log_bf,
    omega_h1     = this_omega,
    log_bf_h0    = log_bf_h0,
    omega_h0     = omega_h0,
    omega_set    = !is.null(omega),
    test_type    = "chi2_test",
    generic_test = FALSE,
    r            = rv,
    input        = list(chi2_stat = chi2_stat, n = n, df = df, LRT = FALSE)
  )
  if (is.null(omega)) {
    output$BFF <- list(log_bf = log_bf, omega = omega_grid)
  }
  class(output) <- "BFF"
  output
}

.bff_call_cran_single <- function(test_kind, stat, n_or_n1, n2_or_df1, df2,
                                  alternative, r, omega = NULL) {
  .bff_validate_study_params(test_kind, stat, n_or_n1, n2_or_df1, df2, r, omega_value = omega)

  captured_warnings <- character(0)
  fit <- withCallingHandlers(
    jaspNg::jasp_with_sandbox_guards(
      switch(
        test_kind,
        OSZT  = BFF::z_test_BFF(z_stat = stat, n = n_or_n1, one_sample = TRUE, alternative = alternative, omega = omega, r = r),
        ISZT  = BFF::z_test_BFF(z_stat = stat, n1 = n_or_n1, n2 = n2_or_df1, one_sample = FALSE, alternative = alternative, omega = omega, r = r),
        OSTT  = BFF::t_test_BFF(t_stat = stat, n = n_or_n1, one_sample = TRUE, alternative = alternative, omega = omega, r = r),
        ISTT  = BFF::t_test_BFF(t_stat = stat, n1 = n_or_n1, n2 = n2_or_df1, one_sample = FALSE, alternative = alternative, omega = omega, r = r),
        # Fix upstream Classic `jaspBFF` comma typo (`n = , options[["sampleSize"]]`)
        ANOVA = BFF::f_test_BFF(f_stat = stat, n = n_or_n1, df1 = n2_or_df1, df2 = df2, omega = omega, r = r),
        # Bypass upstream CRAN `BFF` 5.0.0 `chi2_test_BFF` bugs (`1 + tau2^2` & spurious `* k`)
        Chi2  = .bff_chi2_test_bff(chi2_stat = stat, n = n_or_n1, df = n2_or_df1, omega = omega, r = r),
        stop(sprintf("Unsupported test kind: '%s'.", test_kind), call. = FALSE)
      ),
      single_core = TRUE,
      null_device = TRUE
    ),
    warning = function(w) {
      captured_warnings <<- unique(c(captured_warnings, trimws(conditionMessage(w))))
      invokeRestart("muffleWarning")
    }
  )

  list(fit = fit, warnings = captured_warnings)
}

# ── Granular Per-Study CAS-Cached Compute Steps ──────────────────────────────
# Always called INSIDE a loop outside the step so each study caches independently
# by BLAKE3(function, scalar study arguments), decoupled from BF scale & plot flags.

bff_single_study_curve_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(test_kind, stat, n_or_n1, n2_or_df1, df2, alternative, r) {
    res <- .bff_call_cran_single(
      test_kind   = test_kind,
      stat        = as.numeric(stat)[1L],
      n_or_n1     = as.numeric(n_or_n1)[1L],
      n2_or_df1   = as.numeric(n2_or_df1)[1L],
      df2         = as.numeric(df2)[1L],
      alternative = as.character(alternative)[1L],
      r           = as.numeric(r)[1L],
      omega       = NULL
    )
    fit <- res$fit
    log_bf_vec <- as.numeric(fit$BFF$log_bf)

    list(
      omega         = as.numeric(fit$BFF$omega),
      log_bf        = log_bf_vec,
      log_bf_h1     = as.numeric(fit$log_bf_h1)[1L],
      omega_h1      = as.numeric(fit$omega_h1)[1L],
      log_bf_h0     = if (!is.null(fit$log_bf_h0) && length(fit$log_bf_h0) >= 1L) as.numeric(fit$log_bf_h0)[1L] else NA_real_,
      omega_h0      = if (!is.null(fit$omega_h0) && length(fit$omega_h0) >= 1L) as.numeric(fit$omega_h0)[1L] else NA_real_,
      r             = as.numeric(fit$r)[1L],
      test_type     = as.character(fit$test_type)[1L],
      has_nonfinite = any(!is.finite(log_bf_vec)),
      warnings      = res$warnings
    )
  }

bff_single_study_omega_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(test_kind, stat, n_or_n1, n2_or_df1, df2, alternative, r, omega_value) {
    res <- .bff_call_cran_single(
      test_kind   = test_kind,
      stat        = as.numeric(stat)[1L],
      n_or_n1     = as.numeric(n_or_n1)[1L],
      n2_or_df1   = as.numeric(n2_or_df1)[1L],
      df2         = as.numeric(df2)[1L],
      alternative = as.character(alternative)[1L],
      r           = as.numeric(r)[1L],
      omega       = as.numeric(omega_value)[1L]
    )
    fit <- res$fit
    lbf <- as.numeric(fit$log_bf_h1)[1L]

    list(
      log_bf_h1     = lbf,
      omega_h1      = as.numeric(omega_value)[1L],
      r             = as.numeric(fit$r)[1L],
      has_nonfinite = !is.finite(lbf),
      warnings      = res$warnings
    )
  }

# Aggregate independent per-study BFF curves by summing log(BF10) pointwise over omega.
# For K = 1, returns the exact single-study BFF 5.0.0 output untouched.
# For K > 1, avoids BFF 5.0.0's vector-df broadcasting bugs in backend_t/backend_f/backend_chi2
# while matching BFF::z_test_BFF() and exact per-study log-BF sums to machine precision.
.bff_aggregate_curves <- function(study_fits) {
  k <- length(study_fits)
  if (k == 1L) {
    f1 <- study_fits[[1L]]
    return(list(
      omega         = f1$omega,
      log_bf        = f1$log_bf,
      log_bf_h1     = f1$log_bf_h1,
      omega_h1      = f1$omega_h1,
      r             = f1$r,
      n_studies     = 1L,
      has_nonfinite = f1$has_nonfinite,
      warnings      = f1$warnings
    ))
  }

  omega <- study_fits[[1L]]$omega
  agg_log_bf <- as.numeric(Reduce(`+`, lapply(study_fits, `[[`, "log_bf")))
  fin_idx <- which(is.finite(agg_log_bf))
  if (length(fin_idx) == 0L) {
    max_lbf <- NA_real_
    max_om <- NA_real_
  } else {
    best_i <- fin_idx[which.max(agg_log_bf[fin_idx])]
    max_lbf <- agg_log_bf[best_i]
    max_om <- omega[best_i]
  }

  list(
    omega         = omega,
    log_bf        = agg_log_bf,
    log_bf_h1     = max_lbf,
    omega_h1      = max_om,
    r             = study_fits[[1L]]$r,
    n_studies     = as.integer(k),
    has_nonfinite = any(!is.finite(agg_log_bf)),
    warnings      = unique(unlist(lapply(study_fits, `[[`, "warnings"), use.names = FALSE))
  )
}

.bff_aggregate_omega <- function(omega_fits, omega_value) {
  lbf_sum <- sum(vapply(omega_fits, function(x) as.numeric(x$log_bf_h1)[1L], numeric(1L)))
  list(
    log_bf_h1     = as.numeric(lbf_sum),
    omega_h1      = as.numeric(omega_value)[1L],
    r             = omega_fits[[1L]]$r,
    n_studies     = as.integer(length(omega_fits)),
    has_nonfinite = !is.finite(lbf_sum),
    warnings      = unique(unlist(lapply(omega_fits, `[[`, "warnings"), use.names = FALSE))
  )
}

# Support interval [lo, hi] where BF10 >= threshold_bf (linear interpolation on log_bf grid).
.bff_support_interval <- function(omega, log_bf, threshold_bf = 3.0) {
  thr <- log(as.numeric(threshold_bf))
  above <- which(is.finite(log_bf) & log_bf >= thr)
  if (length(above) == 0L) return(NULL)

  interp_edge <- function(i0, i1) {
    y0 <- log_bf[i0]
    y1 <- log_bf[i1]
    frac <- if (y1 != y0) (thr - y0) / (y1 - y0) else 0.0
    omega[i0] + frac * (omega[i1] - omega[i0])
  }

  lo_i <- above[1L]
  hi_i <- above[length(above)]
  lo <- if (lo_i > 1L && is.finite(log_bf[lo_i - 1L])) interp_edge(lo_i - 1L, lo_i) else omega[lo_i]
  hi <- if (hi_i < length(omega) && is.finite(log_bf[hi_i + 1L])) interp_edge(hi_i, hi_i + 1L) else omega[hi_i]
  c(lo = as.numeric(lo), hi = as.numeric(hi))
}

# ── Pure-R Prior & Posterior Standardized Effect-Size Density Step ───────────
# Uses `BFF::dnlnm()` (for Z/T) and Gamma non-local prior (for F/Chi2) plus exact
# test-statistic likelihoods — completely native R without legacy plotting deps.

bff_prior_posterior_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(test_kind, stats_vec, n_or_n1_vec, n2_or_df1_vec, df2_vec,
           alternative, r, omega_mode) {
    omega_use <- as.numeric(omega_mode)[1L]
    if (!is.finite(omega_use) || omega_use <= 0.0) omega_use <- 0.5
    r_val <- as.numeric(r)[1L]
    k_studies <- length(stats_vec)

    if (test_kind %in% c("OSZT", "ISZT", "OSTT", "ISTT")) {
      n_eff <- if (test_kind %in% c("OSZT", "OSTT")) {
        as.numeric(n_or_n1_vec)
      } else {
        (as.numeric(n_or_n1_vec) * as.numeric(n2_or_df1_vec)) /
          (as.numeric(n_or_n1_vec) + as.numeric(n2_or_df1_vec))
      }
      n_eff_ref <- mean(n_eff)
      tau2_ref <- (n_eff_ref * omega_use^2) / (2.0 * r_val)
      sd_prior <- sqrt(tau2_ref / n_eff_ref)
      est_d <- mean(as.numeric(stats_vec) / sqrt(n_eff))
      half_span <- min(12.0, max(2.5, abs(est_d) + 3.5 * sd_prior + 1.0, omega_use + 3.0 * sd_prior))

      grid <- switch(
        alternative,
        greater   = seq(0.0, half_span, length.out = 301L),
        less      = seq(-half_span, 0.0, length.out = 301L),
        two.sided = seq(-half_span, half_span, length.out = 301L)
      )

      prior_raw <- sqrt(n_eff_ref) * BFF::dnlnm(sqrt(n_eff_ref) * grid, tau2 = tau2_ref, r = r_val)
      if (identical(alternative, "greater")) {
        prior_raw <- ifelse(grid > 0.0, 2.0 * prior_raw, 0.0)
      } else if (identical(alternative, "less")) {
        prior_raw <- ifelse(grid < 0.0, 2.0 * prior_raw, 0.0)
      }
      prior_raw[!is.finite(prior_raw) | prior_raw < 0.0] <- 0.0

      log_lik <- rep(0.0, length(grid))
      for (i in seq_len(k_studies)) {
        ncp_i <- sqrt(n_eff[i]) * grid
        ll_i <- if (test_kind %in% c("OSZT", "ISZT")) {
          stats::dnorm(as.numeric(stats_vec[i]), mean = ncp_i, sd = 1.0, log = TRUE)
        } else {
          df_i <- if (identical(test_kind, "OSTT")) {
            as.numeric(n_or_n1_vec[i]) - 1.0
          } else {
            as.numeric(n_or_n1_vec[i]) + as.numeric(n2_or_df1_vec[i]) - 2.0
          }
          suppressWarnings(stats::dt(as.numeric(stats_vec[i]), df = df_i, ncp = ncp_i, log = TRUE))
        }
        log_lik <- log_lik + ll_i
      }
    } else {
      # ANOVA (Cohen's f >= 0) or Chi2 (Cohen's w >= 0)
      n_ref <- mean(as.numeric(n_or_n1_vec))
      k_ref <- mean(as.numeric(n2_or_df1_vec))
      tau2_ref <- (n_ref * omega_use^2) / (k_ref + 2.0 * r_val - 2.0)
      grid <- seq(0.0, min(10.0, max(2.5, omega_use * 2.8 + 0.5)), length.out = 301L)

      prior_raw <- ifelse(
        grid > 0.0,
        2.0 * n_ref * grid * stats::dgamma(n_ref * (grid^2), shape = 0.5 * k_ref + r_val, scale = 2.0 * tau2_ref),
        0.0
      )
      prior_raw[!is.finite(prior_raw) | prior_raw < 0.0] <- 0.0

      log_lik <- rep(0.0, length(grid))
      for (i in seq_len(k_studies)) {
        ncp_i <- as.numeric(n_or_n1_vec[i]) * (grid^2)
        ll_i <- if (identical(test_kind, "ANOVA")) {
          suppressWarnings(stats::df(
            as.numeric(stats_vec[i]),
            df1 = as.numeric(n2_or_df1_vec[i]),
            df2 = as.numeric(df2_vec[i]),
            ncp = ncp_i,
            log = TRUE
          ))
        } else {
          suppressWarnings(stats::dchisq(
            as.numeric(stats_vec[i]),
            df  = as.numeric(n2_or_df1_vec[i]),
            ncp = ncp_i,
            log = TRUE
          ))
        }
        log_lik <- log_lik + ll_i
      }
    }

    dx <- diff(grid)
    trap_area <- function(y) sum(0.5 * (y[-1L] + y[-length(y)]) * dx)

    p_area <- trap_area(prior_raw)
    prior_dens <- if (is.finite(p_area) && p_area > 0.0) prior_raw / p_area else prior_raw

    log_unnorm <- ifelse(prior_dens > 0.0 & is.finite(log_lik), log(prior_dens) + log_lik, -Inf)
    fin_lu <- is.finite(log_unnorm)
    if (any(fin_lu)) {
      post_unnorm <- jaspBayesNg::jb_safe_exp(log_unnorm - max(log_unnorm[fin_lu]))
      q_area <- trap_area(post_unnorm)
      post_dens <- if (is.finite(q_area) && q_area > 0.0) post_unnorm / q_area else prior_dens
    } else {
      post_dens <- prior_dens
    }

    cdf <- c(0.0, cumsum(0.5 * (post_dens[-1L] + post_dens[-length(post_dens)]) * dx))
    cdf_max <- cdf[length(cdf)]
    if (is.finite(cdf_max) && cdf_max > 0.0) {
      cdf <- cdf / cdf_max
      q_at <- function(p) {
        idx <- which(cdf >= p)[1L]
        if (is.na(idx)) return(grid[length(grid)])
        if (idx <= 1L) return(grid[1L])
        denom <- cdf[idx] - cdf[idx - 1L]
        frac <- if (denom > 0.0) (p - cdf[idx - 1L]) / denom else 0.0
        grid[idx - 1L] + frac * (grid[idx] - grid[idx - 1L])
      }
      post_med <- q_at(0.5)
      ci_lo <- q_at(0.025)
      ci_hi <- q_at(0.975)
    } else {
      post_med <- NA_real_
      ci_lo <- NA_real_
      ci_hi <- NA_real_
    }

    list(
      x           = as.numeric(grid),
      prior       = as.numeric(prior_dens),
      posterior   = as.numeric(post_dens),
      omega_used  = as.numeric(omega_use),
      post_median = as.numeric(post_med),
      ci_lo       = as.numeric(ci_lo),
      ci_hi       = as.numeric(ci_hi)
    )
  }
