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

.bff_effect_size_name <- function(test_kind) {
  switch(
    test_kind,
    OSZT  = "Cohen's d",
    ISZT  = "Cohen's d",
    OSTT  = "Cohen's d",
    ISTT  = "Cohen's d",
    ANOVA = "Cohen's f",
    Chi2  = "Cohen's w",
    stop(sprintf("Unsupported test kind: '%s'.", test_kind), call. = FALSE)
  )
}

.bff_alt_to_r <- function(alt_qml) {
  switch(
    alt_qml,
    equal   = "two.sided",
    greater = "greater",
    less    = "less",
    "two.sided"
  )
}

.bff_alt_to_hyp <- function(alt_qml) {
  switch(
    alt_qml,
    equal   = "two-sided",
    greater = "greater",
    less    = "less",
    "two-sided"
  )
}

.bff_with_null_device <- function(expr) {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  force(expr)
}

.bff_validate_study_params <- function(test_kind, stat, n_or_n1, n2_or_df1, df2, r,
                                       omega_value = NULL) {
  if (!is.finite(r) || r < 1.0) {
    stop("Prior dispersion r must be finite and at least 1.", call. = FALSE)
  }
  if (!is.null(omega_value)) {
    if (!is.finite(omega_value) || omega_value <= 0.0) {
      stop("Prior mode value must be finite and strictly positive.", call. = FALSE)
    }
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
    if (stat < 0.0) {
      stop("F-statistic must be finite and non-negative.", call. = FALSE)
    }
    if (!is.finite(n_or_n1) || n_or_n1 < 1.0) {
      stop("Sample size must be finite and at least 1.", call. = FALSE)
    }
    if (!is.finite(n2_or_df1) || n2_or_df1 < 1.0) {
      stop("Numerator degrees of freedom (df1) must be finite and at least 1.", call. = FALSE)
    }
    if (!is.finite(df2) || df2 < 1.0) {
      stop("Denominator degrees of freedom (df2) must be finite and at least 1.", call. = FALSE)
    }
  } else if (identical(test_kind, "Chi2")) {
    if (stat < 0.0) {
      stop("Chi\u00b2 statistic must be finite and non-negative.", call. = FALSE)
    }
    if (!is.finite(n_or_n1) || n_or_n1 < 1.0) {
      stop("Sample size must be finite and at least 1.", call. = FALSE)
    }
    if (!is.finite(n2_or_df1) || n2_or_df1 < 1.0) {
      stop("Degrees of freedom must be finite and at least 1.", call. = FALSE)
    }
  } else {
    stop(sprintf("Unsupported test kind: '%s'.", test_kind), call. = FALSE)
  }
  invisible(TRUE)
}

.bff_call_cran_single <- function(test_kind, stat, n_or_n1, n2_or_df1, df2,
                                  alternative, r, omega = NULL) {
  .bff_validate_study_params(test_kind, stat, n_or_n1, n2_or_df1, df2, r, omega_value = omega)

  captured_warnings <- character(0)
  fit <- withCallingHandlers(
    {
      if (identical(test_kind, "OSZT")) {
        BFF::z_test_BFF(
          z_stat      = stat,
          n           = n_or_n1,
          one_sample  = TRUE,
          alternative = alternative,
          omega       = omega,
          r           = r
        )
      } else if (identical(test_kind, "ISZT")) {
        BFF::z_test_BFF(
          z_stat      = stat,
          n1          = n_or_n1,
          n2          = n2_or_df1,
          one_sample  = FALSE,
          alternative = alternative,
          omega       = omega,
          r           = r
        )
      } else if (identical(test_kind, "OSTT")) {
        BFF::t_test_BFF(
          t_stat      = stat,
          n           = n_or_n1,
          one_sample  = TRUE,
          alternative = alternative,
          omega       = omega,
          r           = r
        )
      } else if (identical(test_kind, "ISTT")) {
        BFF::t_test_BFF(
          t_stat      = stat,
          n1          = n_or_n1,
          n2          = n2_or_df1,
          one_sample  = FALSE,
          alternative = alternative,
          omega       = omega,
          r           = r
        )
      } else if (identical(test_kind, "ANOVA")) {
        # Fix upstream Classic `jaspBFF` comma typo (`n = , options[["sampleSize"]]`)
        BFF::f_test_BFF(
          f_stat = stat,
          n      = n_or_n1,
          df1    = n2_or_df1,
          df2    = df2,
          omega  = omega,
          r      = r
        )
      } else if (identical(test_kind, "Chi2")) {
        BFF::chi2_test_BFF(
          chi2_stat = stat,
          n         = n_or_n1,
          df        = n2_or_df1,
          omega     = omega,
          r         = r
        )
      } else {
        stop(sprintf("Unsupported test kind: '%s'.", test_kind), call. = FALSE)
      }
    },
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
    omega_vec <- as.numeric(fit$BFF$omega)
    log_bf_vec <- as.numeric(fit$BFF$log_bf)

    list(
      omega         = omega_vec,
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
# while matching BFF::z_test_BFF() and BFF::chi2_test_BFF(scalar df) to machine precision.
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
  agg_log_bf <- Reduce(`+`, lapply(study_fits, `[[`, "log_bf"))
  fin_idx <- which(is.finite(agg_log_bf))
  if (length(fin_idx) == 0L) {
    max_lbf <- NA_real_
    max_om <- NA_real_
  } else {
    best_i <- fin_idx[which.max(agg_log_bf[fin_idx])]
    max_lbf <- as.numeric(agg_log_bf[best_i])
    max_om <- as.numeric(omega[best_i])
  }

  all_warns <- unique(unlist(lapply(study_fits, `[[`, "warnings"), use.names = FALSE))
  list(
    omega         = omega,
    log_bf        = as.numeric(agg_log_bf),
    log_bf_h1     = max_lbf,
    omega_h1      = max_om,
    r             = study_fits[[1L]]$r,
    n_studies     = as.integer(k),
    has_nonfinite = any(!is.finite(agg_log_bf)),
    warnings      = all_warns
  )
}

.bff_aggregate_omega <- function(omega_fits, omega_value) {
  lbf_sum <- sum(vapply(omega_fits, function(x) as.numeric(x$log_bf_h1)[1L], numeric(1L)))
  all_warns <- unique(unlist(lapply(omega_fits, `[[`, "warnings"), use.names = FALSE))
  list(
    log_bf_h1     = as.numeric(lbf_sum),
    omega_h1      = as.numeric(omega_value)[1L],
    r             = omega_fits[[1L]]$r,
    n_studies     = as.integer(length(omega_fits)),
    has_nonfinite = !is.finite(lbf_sum),
    warnings      = all_warns
  )
}

# Support interval [lo, hi] where BF10 >= threshold_bf (linear interpolation on log_bf grid).
.bff_support_interval <- function(omega, log_bf, threshold_bf = 3.0) {
  thr <- log(as.numeric(threshold_bf))
  above <- which(is.finite(log_bf) & log_bf >= thr)
  if (length(above) == 0L) return(NULL)

  lo_i <- above[1L]
  hi_i <- above[length(above)]

  if (lo_i > 1L && is.finite(log_bf[lo_i - 1L])) {
    y0 <- log_bf[lo_i - 1L]
    y1 <- log_bf[lo_i]
    frac <- if (y1 != y0) (thr - y0) / (y1 - y0) else 0.0
    lo <- omega[lo_i - 1L] + frac * (omega[lo_i] - omega[lo_i - 1L])
  } else {
    lo <- omega[lo_i]
  }

  if (hi_i < length(omega) && is.finite(log_bf[hi_i + 1L])) {
    y0 <- log_bf[hi_i]
    y1 <- log_bf[hi_i + 1L]
    frac <- if (y1 != y0) (thr - y0) / (y1 - y0) else 0.0
    hi <- omega[hi_i] + frac * (omega[hi_i + 1L] - omega[hi_i])
  } else {
    hi <- omega[hi_i]
  }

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
      half_span <- max(2.5, abs(est_d) + 3.5 * sd_prior + 1.0, omega_use + 3.0 * sd_prior)
      half_span <- min(half_span, 12.0)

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
      hi <- max(2.5, omega_use * 2.8 + 0.5)
      hi <- min(hi, 10.0)
      grid <- seq(0.0, hi, length.out = 301L)

      shape_p <- 0.5 * k_ref + r_val
      scale_p <- 2.0 * tau2_ref
      lam_grid <- n_ref * (grid^2)
      prior_raw <- ifelse(
        grid > 0.0,
        2.0 * n_ref * grid * stats::dgamma(lam_grid, shape = shape_p, scale = scale_p),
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
      mx <- max(log_unnorm[fin_lu])
      post_unnorm <- ifelse(fin_lu, exp(log_unnorm - mx), 0.0)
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
