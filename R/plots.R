# Native theme-free Vega-Lite v6 plots for `jaspBFFNg` via `jaspGraphsNg`.
# Strict VL6 invariants:
#   - Zero hardcoded themes/fonts/backgrounds/ink colors
#   - Zero `jasp_zoom`
#   - `clip = TRUE` on all curves, rules, points, and text annotations
#   - `vl_text()` (never `vl_t()`) for text channels
#   - Lazy `data.frame` objects (never pre-encoded with `vl_spec()`)
#   - `as.list()` for single-element `vl_scale()` / `sort` arrays
#   - `legends.length >= 1` on all multi-series & annotated plots

.bff_format_bf_labels <- function(log_bf) {
  lb <- as.numeric(log_bf)
  out <- rep("NaN", length(lb))
  out[is.infinite(lb) & lb > 0.0] <- "\u221e"
  out[is.infinite(lb) & lb < 0.0] <- "0"

  fin <- is.finite(lb)
  if (!any(fin)) return(out)

  big <- fin & abs(lb) > 20.0
  if (any(big)) {
    log10_v <- lb[big] / log(10.0)
    exp_p <- as.integer(floor(log10_v))
    out[big] <- sprintf("%.2fe%+d", 10.0^(log10_v - exp_p), exp_p)
  }
  mid <- fin & !big
  if (any(mid)) {
    vals <- exp(lb[mid])
    out[mid] <- ifelse(
      vals >= 100.0, sprintf("%.1f", vals),
      ifelse(vals >= 0.01, sprintf("%.3g", vals), sprintf("%.2e", vals))
    )
  }
  out
}

.bff_axis_ticks <- function(y_min, y_max) {
  cand_pos <- log(c(1 / 100, 1 / 30, 1 / 10, 1 / 3, 1, 3, 10, 30, 100))
  cand_lbl <- c("1/100", "1/30", "1/10", "1/3", "1", "3", "10", "30", "100")

  lo <- min(y_min, 0.0)
  hi <- max(y_max, 0.0)
  if (lo < log(1 / 100) - 1.5 || hi > log(100) + 1.5 || (hi - lo) > 14.0) {
    vals <- sort(unique(c(round(seq(lo, hi, length.out = 7L), 2L), 0.0)))
    return(list(values = vals, label_expr = NULL))
  }

  vals <- cand_pos[cand_pos >= (lo - 0.15) & cand_pos <= (hi + 0.15)]
  if (!any(abs(vals) < 1e-12)) vals <- sort(c(vals, 0.0))
  parts <- sprintf("abs(datum.value - %.6f) < 0.02 ? '%s'", cand_pos, cand_lbl)
  expr <- paste0(paste(parts, collapse = " : "), " : format(exp(datum.value), '.2g')")
  list(values = as.numeric(vals), label_expr = expr)
}

.bff_evidence_band_layers <- function(x_max, y_min, y_max, plot_bf_type, hypothesis, x_enc, y_enc) {
  is_bf01 <- identical(plot_bf_type, "BF01")
  # jg_jeffreys_thresholds_df("LogBF10") returns symmetric log-scale rules and H1/H0 band midpoints.
  # For BF01 (plotted y = -log(BF10) = log(BF01)), query on [-y_max, -y_min] and negate y.
  th <- jaspGraphsNg::jg_jeffreys_thresholds_df(
    y_min      = if (is_bf01) -y_max else y_min,
    y_max      = if (is_bf01) -y_min else y_max,
    bf_type    = "LogBF10",
    hypothesis = hypothesis
  )
  rules_df <- th$rules
  lbl_df <- th$labels
  if (is_bf01) {
    if (nrow(rules_df) > 0L) rules_df$y <- -rules_df$y
    if (nrow(lbl_df) > 0L) lbl_df$y <- -lbl_df$y
  }

  under <- list()
  if (nrow(rules_df) > 0L) {
    other_df <- rules_df[!rules_df$is_null, , drop = FALSE]
    null_df  <- rules_df[rules_df$is_null, , drop = FALSE]
    if (nrow(other_df) > 0L) {
      under[[length(under) + 1L]] <- jaspGraphsNg::vl_chart(other_df) |>
        jaspGraphsNg::vl_mark_rule(strokeDash = c(3, 3), opacity = 0.35, strokeWidth = 1.0, clip = TRUE) |>
        jaspGraphsNg::vl_encode(y = y_enc)
    }
    if (nrow(null_df) > 0L) {
      under[[length(under) + 1L]] <- jaspGraphsNg::vl_chart(null_df) |>
        jaspGraphsNg::vl_mark_rule(opacity = 0.65, strokeWidth = 1.2, clip = TRUE) |>
        jaspGraphsNg::vl_encode(y = y_enc)
    }
  }

  over <- list()
  if (nrow(lbl_df) > 0L) {
    lbl_df$omega <- rep(as.numeric(x_max), nrow(lbl_df))
    over[[1L]] <- jaspGraphsNg::vl_chart(lbl_df) |>
      jaspGraphsNg::vl_mark_text(align = "right", dx = -4, fontSize = 9.5, opacity = 0.65, clip = TRUE) |>
      jaspGraphsNg::vl_encode(x = x_enc, y = y_enc, text = jaspGraphsNg::vl_text("evidence"))
  }

  list(under = under, over = over)
}

#' Build a theme-free Vega-Lite v6 Bayes Factor Function curve plot.
#' Supports single-study and multi-study (individual + aggregated curves) views.
bff_plot_curve <- function(omega,
                           log_bf10,
                           effect_size_label,
                           hypothesis = c("two-sided", "greater", "less"),
                           bf_type = c("BF10", "BF01", "LogBF10"),
                           max_omega,
                           max_log_bf10,
                           user_omega = NULL,
                           user_log_bf10 = NULL,
                           additional_info = TRUE,
                           study_curves = NULL,
                           width = 420L,
                           height = 340L) {
  hypothesis <- match.arg(hypothesis)
  bf_type <- match.arg(bf_type)

  # Classic jaspBFF semantics: plot BF01 when BF01 is selected, otherwise BF10 scale.
  plot_bf_type <- if (identical(bf_type, "BF01")) "BF01" else "BF10"
  sign_mult <- if (identical(plot_bf_type, "BF01")) -1.0 else 1.0

  w_num <- as.numeric(omega)
  l_num <- as.numeric(log_bf10)
  fin <- is.finite(w_num) & is.finite(l_num)
  xs <- w_num[fin]
  ys <- sign_mult * l_num[fin]
  if (length(xs) < 2L) {
    stop("Not enough finite Bayes factor values to plot the BFF curve.", call. = FALSE)
  }

  bf_strs <- .bff_format_bf_labels(ys)
  bf_sym <- jaspBayesNg::jb_bf_header(plot_bf_type, hypothesis = hypothesis)
  y_vals_all <- ys
  x_vals_all <- xs

  is_multi <- !is.null(study_curves) && is.list(study_curves) && length(study_curves) >= 2L
  study_rows <- list()
  study_series_names <- character(0)
  if (is_multi) {
    for (idx in seq_along(study_curves)) {
      sc <- study_curves[[idx]]
      sw <- as.numeric(sc$omega)
      sl <- as.numeric(sc$log_bf)
      sfin <- is.finite(sw) & is.finite(sl)
      if (sum(sfin) < 2L) next
      sx <- sw[sfin]
      sy <- sign_mult * sl[sfin]
      s_lbl <- as.character(if (!is.null(sc$label)) sc$label else sprintf("Study %d", idx))[1L]
      study_series_names <- c(study_series_names, s_lbl)
      study_rows[[length(study_rows) + 1L]] <- data.frame(
        omega = sx, y = sy, bf_text = .bff_format_bf_labels(sy),
        series = rep(s_lbl, length(sx)), stringsAsFactors = FALSE
      )
      y_vals_all <- c(y_vals_all, sy)
      x_vals_all <- c(x_vals_all, sx)
    }
    if (length(study_rows) == 0L) is_multi <- FALSE
  }

  # Optional marker points for maximum evidence and user-specified prior mode.
  m_omega <- numeric(0)
  m_y <- numeric(0)
  m_label <- character(0)
  m_bf <- character(0)
  if (isTRUE(additional_info)) {
    max_w <- as.numeric(max_omega)[1L]
    max_y <- sign_mult * as.numeric(max_log_bf10)[1L]
    if (is.finite(max_w) && is.finite(max_y)) {
      max_sym <- sprintf("%s(%s)", if (identical(plot_bf_type, "BF01")) "min" else "max", bf_sym)
      max_txt <- .bff_format_bf_labels(max_y)
      m_omega <- c(m_omega, max_w)
      m_y <- c(m_y, max_y)
      m_bf <- c(m_bf, max_txt)
      m_label <- c(m_label, sprintf("BFF: %s = %s (at mode %.2f)", max_sym, max_txt, max_w))
    }
    if (!is.null(user_omega) && !is.null(user_log_bf10)) {
      u_w <- as.numeric(user_omega)[1L]
      u_y <- sign_mult * as.numeric(user_log_bf10)[1L]
      if (is.finite(u_w) && is.finite(u_y)) {
        u_txt <- .bff_format_bf_labels(u_y)
        m_omega <- c(m_omega, u_w)
        m_y <- c(m_y, u_y)
        m_bf <- c(m_bf, u_txt)
        m_label <- c(m_label, sprintf("User prior: %s = %s (at mode %.2f)", bf_sym, u_txt, u_w))
      }
    }
    y_vals_all <- c(y_vals_all, m_y)
    x_vals_all <- c(x_vals_all, m_omega)
  }

  x_min <- min(x_vals_all)
  x_max <- max(x_vals_all)
  raw_y_lo <- min(min(y_vals_all), 0.0)
  raw_y_hi <- max(max(y_vals_all), 0.0)
  pad <- max(0.35, 0.08 * (raw_y_hi - raw_y_lo))
  y_lo <- raw_y_lo - pad
  y_hi <- raw_y_hi + pad

  ticks <- .bff_axis_ticks(y_lo, y_hi)
  if (!is.null(ticks$label_expr)) {
    y_axis <- jaspGraphsNg::vl_axis(values = ticks$values, labelExpr = ticks$label_expr)
    y_title <- bf_sym
  } else {
    y_axis <- jaspGraphsNg::vl_axis(values = ticks$values)
    y_title <- sprintf("log(%s)", bf_sym)
  }

  x_title <- sprintf("Prior mode (%s)", effect_size_label)
  x_enc <- jaspGraphsNg::vl_q("omega", title = x_title, scale = jaspGraphsNg::vl_scale(domain = c(x_min, x_max), zero = FALSE))
  y_enc <- jaspGraphsNg::vl_q("y", title = y_title, scale = jaspGraphsNg::vl_scale(domain = c(y_lo, y_hi), zero = FALSE), axis = y_axis)
  base_tt <- list(
    jaspGraphsNg::vl_tooltip("omega:Q", format = ".3f", title = x_title),
    jaspGraphsNg::vl_tooltip("bf_text:N", title = bf_sym),
    jaspGraphsNg::vl_tooltip("y:Q", format = ".3f", title = sprintf("log(%s)", bf_sym))
  )

  bands <- .bff_evidence_band_layers(x_max, y_lo, y_hi, plot_bf_type, hypothesis, x_enc, y_enc)
  layers <- bands$under
  has_markers <- length(m_label) > 0L
  marker_leg <- jaspGraphsNg::vl_legend(orient = "top", direction = "vertical", labelLimit = 360L)

  if (is_multi) {
    study_df <- do.call(rbind, study_rows)
    agg_df <- data.frame(
      omega = xs, y = ys, bf_text = bf_strs,
      series = rep("Aggregated BFF", length(xs)), stringsAsFactors = FALSE
    )
    col_enc <- jaspGraphsNg::vl_n(
      "series",
      title  = NULL,
      sort   = as.list(c("Aggregated BFF", study_series_names)),
      legend = jaspGraphsNg::vl_legend(orient = "top", direction = "horizontal", labelLimit = 360L)
    )
    multi_tt <- c(list(jaspGraphsNg::vl_tooltip("series:N", title = "Curve")), base_tt)

    layers <- c(layers, list(
      jaspGraphsNg::vl_chart(study_df) |>
        jaspGraphsNg::vl_mark_line(strokeWidth = 1.25, strokeDash = c(4, 3), opacity = 0.65, clip = TRUE) |>
        jaspGraphsNg::vl_encode(x = x_enc, y = y_enc, color = col_enc, tooltip = multi_tt),
      jaspGraphsNg::vl_chart(agg_df) |>
        jaspGraphsNg::vl_mark_line(strokeWidth = 2.4, clip = TRUE) |>
        jaspGraphsNg::vl_encode(x = x_enc, y = y_enc, color = col_enc, tooltip = multi_tt)
    ))

    if (has_markers) {
      pts_df <- data.frame(
        omega = m_omega, y = m_y, marker = m_label,
        series = rep("Aggregated BFF", length(m_label)), bf_text = m_bf, stringsAsFactors = FALSE
      )
      layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(pts_df) |>
        jaspGraphsNg::vl_mark_point(filled = TRUE, size = 95, strokeWidth = 1.2, clip = TRUE) |>
        jaspGraphsNg::vl_encode(
          x     = x_enc,
          y     = y_enc,
          color = col_enc,
          shape = jaspGraphsNg::vl_n("marker", title = NULL, sort = as.list(m_label), legend = marker_leg),
          tooltip = list(
            jaspGraphsNg::vl_tooltip("marker:N", title = "Marker"),
            jaspGraphsNg::vl_tooltip("omega:Q", format = ".3f", title = x_title),
            jaspGraphsNg::vl_tooltip("bf_text:N", title = bf_sym)
          )
        )
    }
  } else {
    curve_df <- data.frame(omega = xs, y = ys, bf_text = bf_strs, stringsAsFactors = FALSE)
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(curve_df) |>
      jaspGraphsNg::vl_mark_line(strokeWidth = 2.0, clip = TRUE) |>
      jaspGraphsNg::vl_encode(x = x_enc, y = y_enc, tooltip = base_tt)

    if (has_markers) {
      pts_df <- data.frame(
        omega = m_omega, y = m_y, series = m_label, bf_text = m_bf, stringsAsFactors = FALSE
      )
      marker_enc <- jaspGraphsNg::vl_n("series", title = NULL, sort = as.list(m_label), legend = marker_leg)
      layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(pts_df) |>
        jaspGraphsNg::vl_mark_point(filled = TRUE, size = 95, strokeWidth = 1.2, clip = TRUE) |>
        jaspGraphsNg::vl_encode(
          x = x_enc, y = y_enc, color = marker_enc, shape = marker_enc,
          tooltip = list(
            jaspGraphsNg::vl_tooltip("series:N", title = "Marker"),
            jaspGraphsNg::vl_tooltip("omega:Q", format = ".3f", title = x_title),
            jaspGraphsNg::vl_tooltip("bf_text:N", title = bf_sym)
          )
        )
    }
  }

  chart <- jaspGraphsNg::vl_layer(c(layers, bands$over)) |>
    jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
  if (is_multi || has_markers) {
    chart <- chart |>
      jaspGraphsNg::vl_resolve_scale(color = "shared", shape = "shared") |>
      jaspGraphsNg::vl_resolve_legend(color = "shared", shape = "shared")
  }
  chart
}

#' Build a theme-free Vega-Lite v6 Prior and Posterior density plot via `jaspGraphsNg`.
bff_plot_prior_posterior <- function(pp,
                                     effect_size_label,
                                     additional_info = TRUE,
                                     width = 420L,
                                     height = 340L) {
  show_info <- isTRUE(additional_info)
  has_cri <- show_info && is.finite(pp$ci_lo) && is.finite(pp$ci_hi)
  jaspGraphsNg::jg_prior_and_posterior(
    x                  = pp$x,
    prior_density      = pp$prior,
    posterior_density  = pp$posterior,
    bf10               = NULL,
    median             = if (show_info && is.finite(pp$post_median)) as.numeric(pp$post_median) else NULL,
    ci_lower           = if (has_cri) as.numeric(pp$ci_lo) else NULL,
    ci_upper           = if (has_cri) as.numeric(pp$ci_hi) else NULL,
    ci_level           = 0.95,
    parameter_label    = effect_size_label,
    show_pizza         = FALSE,
    show_savage_dickey = FALSE,
    show_cri           = has_cri,
    width              = as.integer(width),
    height             = as.integer(height)
  )
}
