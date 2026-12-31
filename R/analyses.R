# All 6 active JASP Bayes Factor Function analyses (NEO R NG SDK).

.bff_bf_col_title <- function(bf_type, alt_qml, maximum = TRUE) {
  if (!isTRUE(maximum)) {
    return(jaspBayesNg::jb_bf_header(bf_type, hypothesis = alt_qml))
  }
  if (identical(bf_type, "BF01")) {
    return(sprintf("min(%s)", jaspBayesNg::jb_bf_header("BF01", hypothesis = alt_qml)))
  }
  sym10 <- jaspBayesNg::jb_bf_header("BF10", hypothesis = alt_qml)
  if (identical(bf_type, "LogBF10")) sprintf("log(max[%s])", sym10) else sprintf("max(%s)", sym10)
}

.bff_table_columns <- function(bf_type, alt_qml, maximum = TRUE, multi_study = FALSE) {
  cols <- list()
  if (isTRUE(multi_study)) {
    cols[[1L]] <- jaspNg::jasp_col("n", "# Estimates", "int")
  }
  c(
    cols,
    list(
      jaspNg::jasp_col("bf", .bff_bf_col_title(bf_type, alt_qml, maximum = maximum), "number"),
      jaspNg::jasp_col("priorMode", "Prior Mode", "number")
    )
  )
}

.bff_make_row <- function(log_bf10, prior_mode, bf_type, n_studies = 1L) {
  row <- list(
    bf        = jaspNg::jasp_cell_num(jaspBayesNg::jb_recode_bf(bf_type = bf_type, log_bf10 = as.numeric(log_bf10)[1L])),
    priorMode = jaspNg::jasp_cell_num(prior_mode)
  )
  if (n_studies > 1L) {
    row <- c(list(n = jaspNg::jasp_cell_int(n_studies)), row)
  }
  row
}

.bff_common_footnotes <- function(test_kind, r_val, n_studies = 1L) {
  es_lbl <- .BFF_TEST_META[[test_kind]]$effect_size
  notes <- sprintf("Prior mode corresponds to %s.", es_lbl)
  if (n_studies > 1L) {
    notes <- c(notes, sprintf("Aggregated Bayes factor function across %d independent studies.", as.integer(n_studies)))
  }
  if (abs(r_val - 1.0) > 1e-12) {
    notes <- c(notes, sprintf("The Bayes factor function was estimated with prior dispersion r = %.2f.", r_val))
  }
  notes <- c(notes, .BFF_CITATION_JOHNSON_2023)
  if (abs(r_val - 1.0) > 1e-12) {
    notes <- c(notes, .BFF_CITATION_DATTA_2025)
  }
  notes
}

.bff_emit_empty_tables <- function(report, test_kind, bf_type, alt_qml, show_omega = FALSE) {
  base_title <- .BFF_TEST_META[[test_kind]]$title
  report$table(
    "summaryTable",
    paste(base_title, "Bayes Factor Function Summary Table"),
    columns = .bff_table_columns(bf_type, alt_qml, maximum = TRUE, multi_study = FALSE),
    rows    = list()
  )
  if (isTRUE(show_omega)) {
    report$table(
      "omegaTable",
      paste(base_title, "Bayes Factor"),
      columns = .bff_table_columns(bf_type, alt_qml, maximum = FALSE, multi_study = FALSE),
      rows    = list()
    )
  }
  report
}

.bff_run_analysis <- function(opts, test_kind, resolved_or_err, required_nonzero) {
  report <- jaspNg::jasp_report()
  meta <- .BFF_TEST_META[[test_kind]]
  alt_qml <- if (isTRUE(meta$directional)) as.character(opts$alternative_hypothesis)[1L] else "equal"
  alt_r <- .bff_alt_to_r(alt_qml)
  hyp <- jaspBayesNg::jb_normalize_hypothesis(alt_qml)
  bf_type <- as.character(opts$bayes_factor_type)[1L]
  show_omega <- isTRUE(opts$bayes_factor_with_prior_mode)

  if (inherits(resolved_or_err, "error")) {
    .bff_emit_empty_tables(report, test_kind, bf_type, alt_qml, show_omega = show_omega)
    report$callout("bffParseError", conditionMessage(resolved_or_err), level = "warning")
    return(report)
  }

  vals <- resolved_or_err$values
  n_studies <- resolved_or_err$n_studies
  is_ready <- n_studies > 1L || all(vapply(required_nonzero, function(nm) vals[[nm]][1L] != 0.0, logical(1L)))
  if (!is_ready) {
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

  zeros <- rep(0.0, n_studies)
  svecs <- list(
    stat      = vals$stat,
    n_or_n1   = vals$n_or_n1,
    n2_or_df1 = if (!is.null(vals$n2_or_df1)) vals$n2_or_df1 else zeros,
    df2       = if (!is.null(vals$df2)) vals$df2 else zeros
  )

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

  notes <- .bff_common_footnotes(test_kind, r_val, n_studies = n_studies)
  si <- .bff_support_interval(agg$omega, agg$log_bf, threshold_bf = 3.0)
  if (!is.null(si)) {
    si_note <- sprintf(
      "Prior modes in [%.2f, %.2f] yield %s \u2265 3.",
      si[["lo"]], si[["hi"]], jaspBayesNg::jb_bf_header("BF10", hypothesis = hyp)
    )
    notes <- append(notes, si_note, after = 1L)
  }
  if (isTRUE(agg$has_nonfinite)) {
    notes <- c(notes, "Some effect sizes produced non-finite Bayes factors due to numerical overflow and were omitted from the curve.")
  }

  report$table(
    "summaryTable",
    paste(meta$title, "Bayes Factor Function Summary Table"),
    columns   = .bff_table_columns(bf_type, alt_qml, maximum = TRUE, multi_study = n_studies > 1L),
    rows      = list(.bff_make_row(max_log_bf10, max_omega, bf_type, n_studies = n_studies)),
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
        paste(meta$title, "Bayes Factor"),
        columns = .bff_table_columns(bf_type, alt_qml, maximum = FALSE, multi_study = n_studies > 1L),
        rows    = list()
      )
      report$callout("bffOmegaError", conditionMessage(omega_res), level = "warning")
    } else {
      user_omega <- omega_res$omega_h1
      user_log_bf10 <- omega_res$log_bf_h1
      report$table(
        "omegaTable",
        paste(meta$title, "Bayes Factor"),
        columns   = .bff_table_columns(bf_type, alt_qml, maximum = FALSE, multi_study = n_studies > 1L),
        rows      = list(.bff_make_row(user_log_bf10, user_omega, bf_type, n_studies = n_studies)),
        footnotes = .bff_common_footnotes(test_kind, r_val, n_studies = n_studies)
      )
    }
  }

  pw <- .bff_clamp_plot_dim(opts$plot_width, 420L)
  ph <- .bff_clamp_plot_dim(opts$plot_height, 340L)

  # Native Vega-Lite v6 Bayes Factor Function curve plot
  if (isTRUE(opts$plot_bayes_factor_function)) {
    study_curves <- if (n_studies > 1L) {
      lapply(seq_len(n_studies), function(i) {
        list(label = sprintf("Study %d", i), omega = study_fits[[i]]$omega, log_bf = study_fits[[i]]$log_bf)
      })
    } else {
      NULL
    }

    curve_spec <- tryCatch(
      bff_plot_curve(
        omega             = agg$omega,
        log_bf10          = agg$log_bf,
        effect_size_label = meta$effect_size,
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
      report$plot("bayesFactorFunctionPlot", paste(meta$title, "Bayes Factor Function"), curve_spec)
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
        test_kind     = test_kind,
        stats_vec     = svecs$stat,
        n_or_n1_vec   = svecs$n_or_n1,
        n2_or_df1_vec = svecs$n2_or_df1,
        df2_vec       = svecs$df2,
        alternative   = alt_r,
        r             = r_val,
        omega_mode    = omega_pp
      )
      bff_plot_prior_posterior(
        pp                = pp_data,
        effect_size_label = meta$effect_size,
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

.bff_make_analysis <- function(name, test_kind, options_schema, field_map, required_nonzero) {
  force(test_kind)
  force(field_map)
  force(required_nonzero)
  jaspNg::jasp_analysis(
    name,
    options    = options_schema,
    input_mode = "none"
  ) %jasp% function(opts) {
    specs <- lapply(field_map, function(fm) {
      list(raw = opts[[fm$opt]], default = 0.0, label = fm$label, integer_only = isTRUE(fm$integer_only))
    })
    resolved <- tryCatch(.bff_resolve_study_inputs(specs), error = function(e) e)
    .bff_run_analysis(
      opts             = opts,
      test_kind        = test_kind,
      resolved_or_err  = resolved,
      required_nonzero = required_nonzero
    )
  }
}

.bff_field <- function(opt, label, integer_only = FALSE) {
  list(opt = opt, label = label, integer_only = isTRUE(integer_only))
}

#' One-Sample Z-Test Bayes Factor Function (NEO R NG SDK).
#' @export
bffOneSampleZTest <- .bff_make_analysis(
  "bffOneSampleZTest", "OSZT", BFFOneSampleZTestOptions,
  list(
    stat    = .bff_field("z_statistic", "zStatistic"),
    n_or_n1 = .bff_field("sample_size", "sampleSize", TRUE)
  ),
  required_nonzero = "n_or_n1"
)

#' Independent-Samples Z-Test Bayes Factor Function (NEO R NG SDK).
#' @export
bffIndependentSamplesZTest <- .bff_make_analysis(
  "bffIndependentSamplesZTest", "ISZT", BFFIndependentSamplesZTestOptions,
  list(
    stat      = .bff_field("z_statistic", "zStatistic"),
    n_or_n1   = .bff_field("sample_size_group_1", "sampleSizeGroup1", TRUE),
    n2_or_df1 = .bff_field("sample_size_group_2", "sampleSizeGroup2", TRUE)
  ),
  required_nonzero = c("n_or_n1", "n2_or_df1")
)

#' One-Sample T-Test Bayes Factor Function (NEO R NG SDK).
#' @export
bffOneSampleTTest <- .bff_make_analysis(
  "bffOneSampleTTest", "OSTT", BFFOneSampleTTestOptions,
  list(
    stat    = .bff_field("t_statistic", "tStatistic"),
    n_or_n1 = .bff_field("sample_size", "sampleSize", TRUE)
  ),
  required_nonzero = "n_or_n1"
)

#' Independent-Samples T-Test Bayes Factor Function (NEO R NG SDK).
#' @export
bffIndependentSamplesTTest <- .bff_make_analysis(
  "bffIndependentSamplesTTest", "ISTT", BFFIndependentSamplesTTestOptions,
  list(
    stat      = .bff_field("t_statistic", "tStatistic"),
    n_or_n1   = .bff_field("sample_size_group_1", "sampleSizeGroup1", TRUE),
    n2_or_df1 = .bff_field("sample_size_group_2", "sampleSizeGroup2", TRUE)
  ),
  required_nonzero = c("n_or_n1", "n2_or_df1")
)

#' ANOVA (F-Test) Bayes Factor Function (NEO R NG SDK).
#' @export
bffANOVA <- .bff_make_analysis(
  "bffANOVA", "ANOVA", BFFANOVAOptions,
  list(
    stat      = .bff_field("f_statistic", "fStatistic"),
    n_or_n1   = .bff_field("sample_size", "sampleSize", TRUE),
    n2_or_df1 = .bff_field("degrees_of_freedom_1", "degreesOfFreedom1", TRUE),
    df2       = .bff_field("degrees_of_freedom_2", "degreesOfFreedom2", TRUE)
  ),
  required_nonzero = c("n_or_n1", "n2_or_df1", "df2")
)

#' Chi-Squared Test Bayes Factor Function (NEO R NG SDK).
#' @export
bffChi2 <- .bff_make_analysis(
  "bffChi2", "Chi2", BFFChi2Options,
  list(
    stat      = .bff_field("chi2_statistic", "chi2Statistic"),
    n_or_n1   = .bff_field("sample_size", "sampleSize", TRUE),
    n2_or_df1 = .bff_field("degrees_of_freedom", "degreesOfFreedom", TRUE)
  ),
  required_nonzero = c("n_or_n1", "n2_or_df1")
)
