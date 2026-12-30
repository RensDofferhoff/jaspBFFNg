# All 6 active JASP Bayes Factor Function analyses (NEO R NG SDK).

.BFF_SUMMARY_TITLES <- c(
  OSZT  = "One Sample Z-Test Bayes Factor Function Summary Table",
  ISZT  = "Independent Samples Z-Test Bayes Factor Function Summary Table",
  OSTT  = "One Sample T-Test Bayes Factor Function Summary Table",
  ISTT  = "Independent Samples T-Test Bayes Factor Function Summary Table",
  ANOVA = "ANOVA Bayes Factor Function Summary Table",
  Chi2  = "Chi\u00b2 Test Bayes Factor Function Summary Table"
)

.BFF_OMEGA_TITLES <- c(
  OSZT  = "One Sample Z-Test Bayes Factor",
  ISZT  = "Independent Samples Z-Test Bayes Factor",
  OSTT  = "One Sample T-Test Bayes Factor",
  ISTT  = "Independent Samples T-Test Bayes Factor",
  ANOVA = "ANOVA Bayes Factor",
  Chi2  = "Chi\u00b2 Test Bayes Factor"
)

.BFF_PLOT_TITLES <- c(
  OSZT  = "One Sample Z-Test Bayes Factor Function",
  ISZT  = "Independent Samples Z-Test Bayes Factor Function",
  OSTT  = "One Sample T-Test Bayes Factor Function",
  ISTT  = "Independent Samples T-Test Bayes Factor Function",
  ANOVA = "ANOVA Bayes Factor Function",
  Chi2  = "Chi\u00b2 Test Bayes Factor Function"
)

.bff_bf_col_title <- function(bf_type, alt_qml, maximum = TRUE) {
  hyp <- .bff_alt_to_hyp(alt_qml)
  if (identical(bf_type, "BF10")) {
    sym <- jaspGraphsNg::jg_bf_symbol("BF10", hyp)
    return(if (isTRUE(maximum)) sprintf("max(%s)", sym) else sym)
  }
  if (identical(bf_type, "BF01")) {
    sym <- jaspGraphsNg::jg_bf_symbol("BF01", hyp)
    return(if (isTRUE(maximum)) sprintf("min(%s)", sym) else sym)
  }
  sym <- jaspGraphsNg::jg_bf_symbol("BF10", hyp)
  if (isTRUE(maximum)) sprintf("Log(max[%s])", sym) else sprintf("Log(%s)", sym)
}

.bff_recode_log_bf <- function(log_bf10, bf_type) {
  lb <- as.numeric(log_bf10)[1L]
  jaspBayesNg::jb_recode_bf(
    bf10     = jaspBayesNg::jb_safe_exp(lb),
    bf_type  = bf_type,
    log_bf10 = lb
  )
}

.bff_table_columns <- function(bf_type, alt_qml, maximum = TRUE, multi_study = FALSE) {
  cols <- list()
  if (isTRUE(multi_study)) {
    cols[[length(cols) + 1L]] <- jaspNg::jasp_col("n", "# Estimates", "int")
  }
  cols[[length(cols) + 1L]] <- jaspNg::jasp_col(
    "bf",
    .bff_bf_col_title(bf_type, alt_qml, maximum = maximum),
    "number"
  )
  cols[[length(cols) + 1L]] <- jaspNg::jasp_col("priorMode", "Prior Mode", "number")
  cols
}

.bff_common_footnotes <- function(test_kind, r_val, n_studies = 1L) {
  es_lbl <- .bff_effect_size_name(test_kind)
  notes <- c(sprintf("Prior mode corresponds to %s.", es_lbl))
  if (n_studies > 1L) {
    notes <- c(notes, sprintf(
      "Aggregated Bayes factor function across %d independent studies.",
      as.integer(n_studies)
    ))
  }
  if (abs(r_val - 1.0) > 1e-12) {
    notes <- c(notes, sprintf(
      "The Bayes factor function was estimated with prior dispersion r = %.2f.",
      r_val
    ))
  }
  notes <- c(notes, .BFF_CITATION_JOHNSON_2023)
  if (abs(r_val - 1.0) > 1e-12) {
    notes <- c(notes, .BFF_CITATION_DATTA_2025)
  }
  notes
}

.bff_emit_empty_tables <- function(report, test_kind, bf_type, alt_qml, show_omega = FALSE) {
  report$table(
    "summaryTable",
    unname(.BFF_SUMMARY_TITLES[[test_kind]]),
    columns = .bff_table_columns(bf_type, alt_qml, maximum = TRUE, multi_study = FALSE),
    rows    = list()
  )
  if (isTRUE(show_omega)) {
    report$table(
      "omegaTable",
      unname(.BFF_OMEGA_TITLES[[test_kind]]),
      columns = .bff_table_columns(bf_type, alt_qml, maximum = FALSE, multi_study = FALSE),
      rows    = list()
    )
  }
  report
}

.bff_run_analysis <- function(opts, test_kind, directional, resolved_or_err,
                              ready_fn, extract_study_vecs) {
  report <- jaspNg::jasp_report()
  alt_qml <- if (isTRUE(directional)) as.character(opts$alternative_hypothesis)[1L] else "equal"
  alt_r <- .bff_alt_to_r(alt_qml)
  hyp <- .bff_alt_to_hyp(alt_qml)
  bf_type <- as.character(opts$bayes_factor_type)[1L]
  show_omega <- isTRUE(opts$bayes_factor_with_prior_mode)

  if (inherits(resolved_or_err, "error")) {
    .bff_emit_empty_tables(report, test_kind, bf_type, alt_qml, show_omega = show_omega)
    report$callout("bffParseError", conditionMessage(resolved_or_err), level = "warning")
    return(report)
  }

  resolved <- resolved_or_err
  vals <- resolved$values
  n_studies <- resolved$n_studies

  if (!isTRUE(ready_fn(vals, n_studies))) {
    .bff_emit_empty_tables(report, test_kind, bf_type, alt_qml, show_omega = show_omega)
    return(report)
  }

  r_val <- tryCatch(
    .bff_parse_scalar_double(opts$prior_dispersion_r, default = 1.0, name = "priorDispersionR"),
    error = function(e) e
  )
  if (inherits(r_val, "error")) {
    .bff_emit_empty_tables(report, test_kind, bf_type, alt_qml, show_omega = show_omega)
    report$callout("bffInputError", conditionMessage(r_val), level = "warning")
    return(report)
  }

  svecs <- extract_study_vecs(vals)

  # Loop OUTSIDE `jasp_step()` so each independent study caches by its own BLAKE3 key!
  study_fits <- tryCatch(
    lapply(seq_len(n_studies), function(i) {
      jaspNg::jasp_check_cancelled()
      bff_single_study_curve_step(
        test_kind   = test_kind,
        stat        = svecs$stat[i],
        n_or_n1     = svecs$n_or_n1[i],
        n2_or_df1   = svecs$n2_or_df1[i],
        df2         = svecs$df2[i],
        alternative = alt_r,
        r           = r_val
      )
    }),
    error = function(e) e
  )
  if (inherits(study_fits, "error")) {
    .bff_emit_empty_tables(report, test_kind, bf_type, alt_qml, show_omega = show_omega)
    report$callout("bffInputError", conditionMessage(study_fits), level = "warning")
    return(report)
  }

  agg <- .bff_aggregate_curves(study_fits)
  max_log_bf10 <- as.numeric(agg$log_bf_h1)[1L]
  max_omega <- as.numeric(agg$omega_h1)[1L]

  notes <- .bff_common_footnotes(
    test_kind = test_kind,
    r_val     = r_val,
    n_studies = n_studies
  )
  si <- .bff_support_interval(agg$omega, agg$log_bf, threshold_bf = 3.0)
  if (!is.null(si)) {
    si_note <- sprintf(
      "Prior modes in [%.2f, %.2f] yield %s \u2265 3.",
      si[["lo"]], si[["hi"]], jaspGraphsNg::jg_bf_symbol("BF10", hyp)
    )
    notes <- append(notes, si_note, after = 1L)
  }
  if (isTRUE(agg$has_nonfinite)) {
    notes <- c(notes, "Some effect sizes produced non-finite Bayes factors due to numerical overflow and were omitted from the curve.")
  }

  summary_row <- list(
    bf        = .bff_recode_log_bf(max_log_bf10, bf_type),
    priorMode = max_omega
  )
  if (n_studies > 1L) {
    summary_row <- c(list(n = as.integer(n_studies)), summary_row)
  }

  report$table(
    "summaryTable",
    unname(.BFF_SUMMARY_TITLES[[test_kind]]),
    columns   = .bff_table_columns(bf_type, alt_qml, maximum = TRUE, multi_study = n_studies > 1L),
    rows      = list(summary_row),
    footnotes = notes
  )

  # Optional Bayes factor at user-specified prior mode omega
  user_omega <- NULL
  user_log_bf10 <- NULL
  if (show_omega) {
    omega_res <- tryCatch({
      u_val <- .bff_parse_scalar_double(
        opts$bayes_factor_with_prior_mode_value,
        default = 1.0,
        name    = "bayesFactorWithPriorModeValue"
      )
      # Loop OUTSIDE per-study omega step for independent CAS caching
      omega_fits <- lapply(seq_len(n_studies), function(i) {
        jaspNg::jasp_check_cancelled()
        bff_single_study_omega_step(
          test_kind   = test_kind,
          stat        = svecs$stat[i],
          n_or_n1     = svecs$n_or_n1[i],
          n2_or_df1   = svecs$n2_or_df1[i],
          df2         = svecs$df2[i],
          alternative = alt_r,
          r           = r_val,
          omega_value = u_val
        )
      })
      .bff_aggregate_omega(omega_fits, u_val)
    }, error = function(e) e)

    if (inherits(omega_res, "error")) {
      report$table(
        "omegaTable",
        unname(.BFF_OMEGA_TITLES[[test_kind]]),
        columns = .bff_table_columns(bf_type, alt_qml, maximum = FALSE, multi_study = n_studies > 1L),
        rows    = list()
      )
      report$callout("bffOmegaError", conditionMessage(omega_res), level = "warning")
    } else {
      user_omega <- omega_res$omega_h1
      user_log_bf10 <- omega_res$log_bf_h1
      omega_row <- list(
        bf        = .bff_recode_log_bf(user_log_bf10, bf_type),
        priorMode = user_omega
      )
      if (n_studies > 1L) {
        omega_row <- c(list(n = as.integer(n_studies)), omega_row)
      }
      report$table(
        "omegaTable",
        unname(.BFF_OMEGA_TITLES[[test_kind]]),
        columns   = .bff_table_columns(bf_type, alt_qml, maximum = FALSE, multi_study = n_studies > 1L),
        rows      = list(omega_row),
        footnotes = .bff_common_footnotes(
          test_kind = test_kind,
          r_val     = r_val,
          n_studies = n_studies
        )
      )
    }
  }

  pw <- .bff_clamp_plot_dim(opts$plot_width, 420L)
  ph <- .bff_clamp_plot_dim(opts$plot_height, 340L)
  es_lbl <- .bff_effect_size_name(test_kind)

  # Native Vega-Lite v6 Bayes Factor Function curve plot
  if (isTRUE(opts$plot_bayes_factor_function)) {
    study_curves <- if (n_studies > 1L) {
      lapply(seq_len(n_studies), function(i) {
        list(
          label  = sprintf("Study %d", i),
          omega  = study_fits[[i]]$omega,
          log_bf = study_fits[[i]]$log_bf
        )
      })
    } else {
      NULL
    }

    curve_spec <- tryCatch(
      bff_plot_curve(
        omega             = agg$omega,
        log_bf10          = agg$log_bf,
        effect_size_label = es_lbl,
        hypothesis        = hyp,
        bf_type           = bf_type,
        max_omega         = max_omega,
        max_log_bf10      = max_log_bf10,
        user_omega        = user_omega,
        user_log_bf10     = user_log_bf10,
        additional_info   = isTRUE(opts$plot_bayes_factor_function_additional_info),
        study_curves      = study_curves,
        width             = pw,
        height            = ph
      ),
      error = function(e) e
    )
    if (inherits(curve_spec, "error")) {
      report$callout("bffPlotError", conditionMessage(curve_spec), level = "warning")
    } else {
      report$plot(
        "bayesFactorFunctionPlot",
        unname(.BFF_PLOT_TITLES[[test_kind]]),
        curve_spec
      )
    }
  }

  # Optional native Vega-Lite v6 Prior and Posterior plot
  if (isTRUE(opts$plot_prior_and_posterior)) {
    omega_pp <- if (!is.null(user_omega) && is.finite(user_omega) && user_omega > 0.0) {
      user_omega
    } else if (is.finite(max_omega) && max_omega > 0.0) {
      max_omega
    } else {
      0.5
    }
    pp_spec <- tryCatch({
      pp_data <- bff_prior_posterior_step(
        test_kind      = test_kind,
        stats_vec      = svecs$stat,
        n_or_n1_vec    = svecs$n_or_n1,
        n2_or_df1_vec  = svecs$n2_or_df1,
        df2_vec        = svecs$df2,
        alternative    = alt_r,
        r              = r_val,
        omega_mode     = omega_pp
      )
      bff_plot_prior_posterior(
        pp                = pp_data,
        effect_size_label = es_lbl,
        additional_info   = isTRUE(opts$plot_prior_and_posterior_additional_info),
        width             = pw,
        height            = ph
      )
    }, error = function(e) e)
    if (inherits(pp_spec, "error")) {
      report$callout("bffPriorPosteriorError", conditionMessage(pp_spec), level = "warning")
    } else {
      report$plot("priorAndPosteriorPlot", "Prior and Posterior Plot", pp_spec)
    }
  }

  report
}

# ── 6 Exported R NG Analyses (`input_mode = "none"` supports empty & open datasets) ──

#' One-Sample Z-Test Bayes Factor Function (NEO R NG SDK).
#' @export
bffOneSampleZTest <- jaspNg::jasp_analysis(
  "bffOneSampleZTest",
  options    = BFFOneSampleZTestOptions,
  input_mode = "none"
) %jasp% function(opts) {
  resolved <- tryCatch(
    .bff_resolve_study_inputs(
      list(
        stat = list(raw = opts$z_statistic, default = 0.0, label = "zStatistic", integer_only = FALSE),
        n    = list(raw = opts$sample_size, default = 0.0, label = "sampleSize", integer_only = TRUE)
      )
    ),
    error = function(e) e
  )
  .bff_run_analysis(
    opts            = opts,
    test_kind       = "OSZT",
    directional     = TRUE,
    resolved_or_err = resolved,
    ready_fn        = function(v, k) k > 1L || v$n[1L] != 0.0,
    extract_study_vecs = function(v) {
      k <- length(v$stat)
      list(stat = v$stat, n_or_n1 = v$n, n2_or_df1 = rep(0.0, k), df2 = rep(0.0, k))
    }
  )
}

#' Independent-Samples Z-Test Bayes Factor Function (NEO R NG SDK).
#' @export
bffIndependentSamplesZTest <- jaspNg::jasp_analysis(
  "bffIndependentSamplesZTest",
  options    = BFFIndependentSamplesZTestOptions,
  input_mode = "none"
) %jasp% function(opts) {
  resolved <- tryCatch(
    .bff_resolve_study_inputs(
      list(
        stat = list(raw = opts$z_statistic,         default = 0.0, label = "zStatistic",       integer_only = FALSE),
        n1   = list(raw = opts$sample_size_group_1, default = 0.0, label = "sampleSizeGroup1", integer_only = TRUE),
        n2   = list(raw = opts$sample_size_group_2, default = 0.0, label = "sampleSizeGroup2", integer_only = TRUE)
      )
    ),
    error = function(e) e
  )
  .bff_run_analysis(
    opts            = opts,
    test_kind       = "ISZT",
    directional     = TRUE,
    resolved_or_err = resolved,
    ready_fn        = function(v, k) k > 1L || (v$n1[1L] != 0.0 && v$n2[1L] != 0.0),
    extract_study_vecs = function(v) {
      k <- length(v$stat)
      list(stat = v$stat, n_or_n1 = v$n1, n2_or_df1 = v$n2, df2 = rep(0.0, k))
    }
  )
}

#' One-Sample T-Test Bayes Factor Function (NEO R NG SDK).
#' @export
bffOneSampleTTest <- jaspNg::jasp_analysis(
  "bffOneSampleTTest",
  options    = BFFOneSampleTTestOptions,
  input_mode = "none"
) %jasp% function(opts) {
  resolved <- tryCatch(
    .bff_resolve_study_inputs(
      list(
        stat = list(raw = opts$t_statistic, default = 0.0, label = "tStatistic", integer_only = FALSE),
        n    = list(raw = opts$sample_size, default = 0.0, label = "sampleSize", integer_only = TRUE)
      )
    ),
    error = function(e) e
  )
  .bff_run_analysis(
    opts            = opts,
    test_kind       = "OSTT",
    directional     = TRUE,
    resolved_or_err = resolved,
    ready_fn        = function(v, k) k > 1L || v$n[1L] != 0.0,
    extract_study_vecs = function(v) {
      k <- length(v$stat)
      list(stat = v$stat, n_or_n1 = v$n, n2_or_df1 = rep(0.0, k), df2 = rep(0.0, k))
    }
  )
}

#' Independent-Samples T-Test Bayes Factor Function (NEO R NG SDK).
#' @export
bffIndependentSamplesTTest <- jaspNg::jasp_analysis(
  "bffIndependentSamplesTTest",
  options    = BFFIndependentSamplesTTestOptions,
  input_mode = "none"
) %jasp% function(opts) {
  resolved <- tryCatch(
    .bff_resolve_study_inputs(
      list(
        stat = list(raw = opts$t_statistic,         default = 0.0, label = "tStatistic",       integer_only = FALSE),
        n1   = list(raw = opts$sample_size_group_1, default = 0.0, label = "sampleSizeGroup1", integer_only = TRUE),
        n2   = list(raw = opts$sample_size_group_2, default = 0.0, label = "sampleSizeGroup2", integer_only = TRUE)
      )
    ),
    error = function(e) e
  )
  .bff_run_analysis(
    opts            = opts,
    test_kind       = "ISTT",
    directional     = TRUE,
    resolved_or_err = resolved,
    ready_fn        = function(v, k) k > 1L || (v$n1[1L] != 0.0 && v$n2[1L] != 0.0),
    extract_study_vecs = function(v) {
      k <- length(v$stat)
      list(stat = v$stat, n_or_n1 = v$n1, n2_or_df1 = v$n2, df2 = rep(0.0, k))
    }
  )
}

#' ANOVA (F-Test) Bayes Factor Function (NEO R NG SDK).
#' @export
bffANOVA <- jaspNg::jasp_analysis(
  "bffANOVA",
  options    = BFFANOVAOptions,
  input_mode = "none"
) %jasp% function(opts) {
  resolved <- tryCatch(
    .bff_resolve_study_inputs(
      list(
        stat = list(raw = opts$f_statistic,          default = 0.0, label = "fStatistic",        integer_only = FALSE),
        n    = list(raw = opts$sample_size,          default = 0.0, label = "sampleSize",        integer_only = TRUE),
        df1  = list(raw = opts$degrees_of_freedom_1, default = 0.0, label = "degreesOfFreedom1", integer_only = TRUE),
        df2  = list(raw = opts$degrees_of_freedom_2, default = 0.0, label = "degreesOfFreedom2", integer_only = TRUE)
      )
    ),
    error = function(e) e
  )
  .bff_run_analysis(
    opts            = opts,
    test_kind       = "ANOVA",
    directional     = FALSE,
    resolved_or_err = resolved,
    ready_fn        = function(v, k) k > 1L || (v$n[1L] != 0.0 && v$df1[1L] != 0.0 && v$df2[1L] != 0.0),
    extract_study_vecs = function(v) {
      list(stat = v$stat, n_or_n1 = v$n, n2_or_df1 = v$df1, df2 = v$df2)
    }
  )
}

#' Chi-Squared Test Bayes Factor Function (NEO R NG SDK).
#' @export
bffChi2 <- jaspNg::jasp_analysis(
  "bffChi2",
  options    = BFFChi2Options,
  input_mode = "none"
) %jasp% function(opts) {
  resolved <- tryCatch(
    .bff_resolve_study_inputs(
      list(
        stat = list(raw = opts$chi2_statistic,     default = 0.0, label = "chi2Statistic",    integer_only = FALSE),
        n    = list(raw = opts$sample_size,        default = 0.0, label = "sampleSize",       integer_only = TRUE),
        df   = list(raw = opts$degrees_of_freedom, default = 0.0, label = "degreesOfFreedom", integer_only = TRUE)
      )
    ),
    error = function(e) e
  )
  .bff_run_analysis(
    opts            = opts,
    test_kind       = "Chi2",
    directional     = FALSE,
    resolved_or_err = resolved,
    ready_fn        = function(v, k) k > 1L || (v$n[1L] != 0.0 && v$df[1L] != 0.0),
    extract_study_vecs = function(v) {
      k <- length(v$stat)
      list(stat = v$stat, n_or_n1 = v$n, n2_or_df1 = v$df, df2 = rep(0.0, k))
    }
  )
}
