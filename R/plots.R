# Native theme-free Vega-Lite v6 plots for `jaspBFFNg` via `jaspGraphsNg`.
# Strict VL6 invariants:
#   - Zero hardcoded themes/fonts/backgrounds/ink colors
#   - Zero `jasp_zoom`
#   - `clip = TRUE` on all curves, rules, points, and text annotations
#   - `vl_text()` (never `vl_t()`) for text channels
#   - Lazy `data.frame` objects (never pre-encoded with `vl_spec()`)
#   - `as.list()` for single-element `vl_scale()` / `sort` arrays
#   - `legends.length >= 1` on all multi-series & annotated plots

.bff_format_bf_label <- function(log_bf) {
  lb <- as.numeric(log_bf)[1L]
  if (!is.finite(lb)) {
    if (is.nan(lb) || is.na(lb)) return("NaN")
    return(if (lb > 0.0) "\u221e" else "0")
  }
  if (lb > 20.0 || lb < -20.0) {
    log10_v <- lb / log(10.0)
    exp_p <- as.integer(floor(log10_v))
    mant <- 10.0^(log10_v - exp_p)
    sign_str <- if (exp_p >= 0L) "+" else ""
    return(sprintf("%.2fe%s%d", mant, sign_str, exp_p))
  }
  val <- exp(lb)
  if (val >= 100.0) return(sprintf("%.1f", val))
  if (val >= 0.01)  return(sprintf("%.3g", val))
  sprintf("%.2e", val)
}

.bff_axis_ticks <- function(y_min, y_max) {
  cand_pos <- c(
    log(1.0 / 100.0), log(1.0 / 30.0), log(1.0 / 10.0), log(1.0 / 3.0),
    0.0,
    log(3.0), log(10.0), log(30.0), log(100.0)
  )
  cand_lbl <- c("1/100", "1/30", "1/10", "1/3", "1", "3", "10", "30", "100")

  lo <- min(y_min, 0.0)
  hi <- max(y_max, 0.0)
  span <- hi - lo

  if (lo < log(1.0 / 100.0) - 1.5 || hi > log(100.0) + 1.5 || span > 14.0) {
    raw_ticks <- seq(lo, hi, length.out = 7L)
    vals <- sort(unique(c(round(raw_ticks, 2L), 0.0)))
    return(list(values = vals, label_expr = NULL))
  }

  keep <- cand_pos >= (lo - 0.15) & cand_pos <= (hi + 0.15)
  vals <- cand_pos[keep]
  if (!any(abs(vals) < 1e-12)) {
    vals <- sort(c(vals, 0.0))
  }
  parts <- sprintf("abs(datum.value - %.6f) < 0.02 ? '%s'", cand_pos, cand_lbl)
  expr <- paste0(paste(parts, collapse = " : "), " : format(exp(datum.value), '.2g')")
  list(values = as.numeric(vals), label_expr = expr)
}

.bff_evidence_band_layers <- function(x_max, y_min, y_max, plot_bf_type, hypothesis,
                                      x_title, y_title, x_scale, y_scale, y_axis) {
  th <- jaspGraphsNg::jg_jeffreys_thresholds_df(
    y_min      = y_min,
    y_max      = y_max,
    bf_type    = "LogBF10",
    hypothesis = hypothesis
  )
  under <- list()
  over <- list()

  rules_df <- th$rules
  if (nrow(rules_df) > 0L) {
    if (identical(plot_bf_type, "BF01")) {
      rules_df$y <- -rules_df$y
    }
    null_df  <- rules_df[rules_df$is_null, , drop = FALSE]
    other_df <- rules_df[!rules_df$is_null, , drop = FALSE]
    if (nrow(other_df) > 0L) {
      under[[length(under) + 1L]] <- jaspGraphsNg::vl_chart(other_df) |>
        jaspGraphsNg::vl_mark_rule(strokeDash = c(3, 3), opacity = 0.35, strokeWidth = 1.0, clip = TRUE) |>
        jaspGraphsNg::vl_encode(
          y = jaspGraphsNg::vl_q("y", title = y_title, scale = y_scale, axis = y_axis)
        )
    }
    if (nrow(null_df) > 0L) {
      under[[length(under) + 1L]] <- jaspGraphsNg::vl_chart(null_df) |>
        jaspGraphsNg::vl_mark_rule(opacity = 0.65, strokeWidth = 1.2, clip = TRUE) |>
        jaspGraphsNg::vl_encode(
          y = jaspGraphsNg::vl_q("y", title = y_title, scale = y_scale, axis = y_axis)
        )
    }
  }

  h1_lbl <- switch(hypothesis, greater = "H\u208a", less = "H\u208b", "H\u2081")
  h0_lbl <- "H\u2080"
  bands_lo <- c(0.0, log(3.0), log(10.0), log(30.0), log(100.0))
  bands_hi <- c(log(3.0), log(10.0), log(30.0), log(100.0), max(y_max, log(100.0) + 1.0))
  bands_nm <- c("Anecdotal", "Moderate", "Strong", "Very Strong", "Extreme")

  lbl_x <- numeric(0)
  lbl_y <- numeric(0)
  lbl_t <- character(0)

  for (i in seq_along(bands_nm)) {
    lo_b <- bands_lo[i]
    hi_b <- bands_hi[i]
    nm <- bands_nm[i]
    if (y_max > lo_b + 0.15) {
      mid <- 0.5 * (max(lo_b, y_min) + min(hi_b, y_max))
      if (y_min <= mid && mid <= y_max) {
        ev_dir <- if (identical(plot_bf_type, "BF01")) h0_lbl else h1_lbl
        lbl_x <- c(lbl_x, as.numeric(x_max))
        lbl_y <- c(lbl_y, as.numeric(mid))
        lbl_t <- c(lbl_t, sprintf("%s (%s)", nm, ev_dir))
      }
    }
    neg_hi <- -lo_b
    neg_lo <- -hi_b
    if (y_min < neg_hi - 0.15) {
      mid <- 0.5 * (max(neg_lo, y_min) + min(neg_hi, y_max))
      if (y_min <= mid && mid <= y_max) {
        ev_dir <- if (identical(plot_bf_type, "BF01")) h1_lbl else h0_lbl
        lbl_x <- c(lbl_x, as.numeric(x_max))
        lbl_y <- c(lbl_y, as.numeric(mid))
        lbl_t <- c(lbl_t, sprintf("%s (%s)", nm, ev_dir))
      }
    }
  }

  if (length(lbl_t) > 0L) {
    lbl_df <- data.frame(
      x     = lbl_x,
      y     = lbl_y,
      label = lbl_t,
      stringsAsFactors = FALSE
    )
    over[[length(over) + 1L]] <- jaspGraphsNg::vl_chart(lbl_df) |>
      jaspGraphsNg::vl_mark_text(align = "right", dx = -4, fontSize = 9.5, opacity = 0.65, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x    = jaspGraphsNg::vl_q("x", title = x_title, scale = x_scale),
        y    = jaspGraphsNg::vl_q("y", title = y_title, scale = y_scale, axis = y_axis),
        text = jaspGraphsNg::vl_text("label")
      )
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
  bf_strs <- vapply(ys, .bff_format_bf_label, character(1L))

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
        omega   = sx,
        y       = sy,
        bf_text = vapply(sy, .bff_format_bf_label, character(1L)),
        series  = rep(s_lbl, length(sx)),
        stringsAsFactors = FALSE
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
    max_y <- sign_mult * as.numeric(max_log_bf10)[1L]
    max_w <- as.numeric(max_omega)[1L]
    if (is.finite(max_w) && is.finite(max_y)) {
      max_sym <- if (identical(plot_bf_type, "BF01")) {
        sprintf("min(%s)", jaspGraphsNg::jg_bf_symbol("BF01", hypothesis))
      } else {
        sprintf("max(%s)", jaspGraphsNg::jg_bf_symbol("BF10", hypothesis))
      }
      max_txt <- .bff_format_bf_label(max_y)
      m_omega <- c(m_omega, max_w)
      m_y <- c(m_y, max_y)
      m_bf <- c(m_bf, max_txt)
      m_label <- c(m_label, sprintf("BFF: %s = %s (at mode %.2f)", max_sym, max_txt, max_w))
      y_vals_all <- c(y_vals_all, max_y)
      x_vals_all <- c(x_vals_all, max_w)
    }

    if (!is.null(user_omega) && !is.null(user_log_bf10)) {
      u_w <- as.numeric(user_omega)[1L]
      u_y <- sign_mult * as.numeric(user_log_bf10)[1L]
      if (is.finite(u_w) && is.finite(u_y)) {
        u_sym <- jaspGraphsNg::jg_bf_symbol(plot_bf_type, hypothesis)
        u_txt <- .bff_format_bf_label(u_y)
        m_omega <- c(m_omega, u_w)
        m_y <- c(m_y, u_y)
        m_bf <- c(m_bf, u_txt)
        m_label <- c(m_label, sprintf("User prior: %s = %s (at mode %.2f)", u_sym, u_txt, u_w))
        y_vals_all <- c(y_vals_all, u_y)
        x_vals_all <- c(x_vals_all, u_w)
      }
    }
  }

  x_min <- min(x_vals_all)
  x_max <- max(x_vals_all)
  raw_y_lo <- min(min(y_vals_all), 0.0)
  raw_y_hi <- max(max(y_vals_all), 0.0)
  pad <- max(0.35, 0.08 * (raw_y_hi - raw_y_lo))
  y_lo <- raw_y_lo - pad
  y_hi <- raw_y_hi + pad

  ticks <- .bff_axis_ticks(y_lo, y_hi)
  bf_sym <- jaspGraphsNg::jg_bf_symbol(plot_bf_type, hypothesis)
  if (!is.null(ticks$label_expr)) {
    y_axis <- jaspGraphsNg::vl_axis(values = ticks$values, labelExpr = ticks$label_expr)
    y_title <- bf_sym
  } else {
    y_axis <- jaspGraphsNg::vl_axis(values = ticks$values)
    y_title <- sprintf("log(%s)", bf_sym)
  }

  x_title <- sprintf("Prior mode (%s)", effect_size_label)
  x_scale <- jaspGraphsNg::vl_scale(domain = c(x_min, x_max), zero = FALSE)
  y_scale <- jaspGraphsNg::vl_scale(domain = c(y_lo, y_hi), zero = FALSE)

  bands <- .bff_evidence_band_layers(
    x_max        = x_max,
    y_min        = y_lo,
    y_max        = y_hi,
    plot_bf_type = plot_bf_type,
    hypothesis   = hypothesis,
    x_title      = x_title,
    y_title      = y_title,
    x_scale      = x_scale,
    y_scale      = y_scale,
    y_axis       = y_axis
  )

  layers <- bands$under

  if (is_multi) {
    study_df <- do.call(rbind, study_rows)
    agg_df <- data.frame(
      omega   = xs,
      y       = ys,
      bf_text = bf_strs,
      series  = rep("Aggregated BFF", length(xs)),
      stringsAsFactors = FALSE
    )
    series_order <- c("Aggregated BFF", study_series_names)
    col_enc <- jaspGraphsNg::vl_n(
      "series",
      title  = NULL,
      sort   = as.list(series_order),
      legend = jaspGraphsNg::vl_legend(orient = "top", direction = "horizontal", labelLimit = 360L)
    )

    study_line <- jaspGraphsNg::vl_chart(study_df) |>
      jaspGraphsNg::vl_mark_line(strokeWidth = 1.25, strokeDash = c(4, 3), opacity = 0.65, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x     = jaspGraphsNg::vl_q("omega", title = x_title, scale = x_scale),
        y     = jaspGraphsNg::vl_q("y", title = y_title, scale = y_scale, axis = y_axis),
        color = col_enc,
        tooltip = list(
          jaspGraphsNg::vl_tooltip("series:N", title = "Curve"),
          jaspGraphsNg::vl_tooltip("omega:Q", format = ".3f", title = x_title),
          jaspGraphsNg::vl_tooltip("bf_text:N", title = bf_sym),
          jaspGraphsNg::vl_tooltip("y:Q", format = ".3f", title = sprintf("log(%s)", bf_sym))
        )
      )

    agg_line <- jaspGraphsNg::vl_chart(agg_df) |>
      jaspGraphsNg::vl_mark_line(strokeWidth = 2.4, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x     = jaspGraphsNg::vl_q("omega", title = x_title, scale = x_scale),
        y     = jaspGraphsNg::vl_q("y", title = y_title, scale = y_scale, axis = y_axis),
        color = col_enc,
        tooltip = list(
          jaspGraphsNg::vl_tooltip("series:N", title = "Curve"),
          jaspGraphsNg::vl_tooltip("omega:Q", format = ".3f", title = x_title),
          jaspGraphsNg::vl_tooltip("bf_text:N", title = bf_sym),
          jaspGraphsNg::vl_tooltip("y:Q", format = ".3f", title = sprintf("log(%s)", bf_sym))
        )
      )

    layers <- c(layers, list(study_line, agg_line))

    if (length(m_label) > 0L) {
      pts_df <- data.frame(
        omega   = m_omega,
        y       = m_y,
        marker  = m_label,
        series  = rep("Aggregated BFF", length(m_label)),
        bf_text = m_bf,
        stringsAsFactors = FALSE
      )
      pts <- jaspGraphsNg::vl_chart(pts_df) |>
        jaspGraphsNg::vl_mark_point(filled = TRUE, size = 95, strokeWidth = 1.2, clip = TRUE) |>
        jaspGraphsNg::vl_encode(
          x     = jaspGraphsNg::vl_q("omega", title = x_title, scale = x_scale),
          y     = jaspGraphsNg::vl_q("y", title = y_title, scale = y_scale, axis = y_axis),
          color = col_enc,
          shape = jaspGraphsNg::vl_n(
            "marker",
            title  = NULL,
            sort   = as.list(m_label),
            legend = jaspGraphsNg::vl_legend(orient = "top", direction = "vertical", labelLimit = 360L)
          ),
          tooltip = list(
            jaspGraphsNg::vl_tooltip("marker:N", title = "Marker"),
            jaspGraphsNg::vl_tooltip("omega:Q", format = ".3f", title = x_title),
            jaspGraphsNg::vl_tooltip("bf_text:N", title = bf_sym)
          )
        )
      layers[[length(layers) + 1L]] <- pts
    }

    layers <- c(layers, bands$over)
    chart <- jaspGraphsNg::vl_layer(layers) |>
      jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height)) |>
      jaspGraphsNg::vl_resolve_scale(color = "shared", shape = "shared") |>
      jaspGraphsNg::vl_resolve_legend(color = "shared", shape = "shared")
    return(chart)
  }

  # Single-study BFF curve plot
  curve_df <- data.frame(
    omega   = xs,
    y       = ys,
    bf_text = bf_strs,
    stringsAsFactors = FALSE
  )
  line_layer <- jaspGraphsNg::vl_chart(curve_df) |>
    jaspGraphsNg::vl_mark_line(strokeWidth = 2.0, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x = jaspGraphsNg::vl_q("omega", title = x_title, scale = x_scale),
      y = jaspGraphsNg::vl_q("y", title = y_title, scale = y_scale, axis = y_axis),
      tooltip = list(
        jaspGraphsNg::vl_tooltip("omega:Q", format = ".3f", title = x_title),
        jaspGraphsNg::vl_tooltip("bf_text:N", title = bf_sym),
        jaspGraphsNg::vl_tooltip("y:Q", format = ".3f", title = sprintf("log(%s)", bf_sym))
      )
    )
  layers[[length(layers) + 1L]] <- line_layer

  if (length(m_label) > 0L) {
    pts_df <- data.frame(
      omega   = m_omega,
      y       = m_y,
      series  = m_label,
      bf_text = m_bf,
      stringsAsFactors = FALSE
    )
    leg <- jaspGraphsNg::vl_legend(orient = "top", direction = "vertical", labelLimit = 360L)
    pts_layer <- jaspGraphsNg::vl_chart(pts_df) |>
      jaspGraphsNg::vl_mark_point(filled = TRUE, size = 95, strokeWidth = 1.2, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x     = jaspGraphsNg::vl_q("omega", title = x_title, scale = x_scale),
        y     = jaspGraphsNg::vl_q("y", title = y_title, scale = y_scale, axis = y_axis),
        color = jaspGraphsNg::vl_n("series", title = NULL, sort = as.list(m_label), legend = leg),
        shape = jaspGraphsNg::vl_n("series", title = NULL, sort = as.list(m_label), legend = leg),
        tooltip = list(
          jaspGraphsNg::vl_tooltip("series:N", title = "Marker"),
          jaspGraphsNg::vl_tooltip("omega:Q", format = ".3f", title = x_title),
          jaspGraphsNg::vl_tooltip("bf_text:N", title = bf_sym)
        )
      )
    layers[[length(layers) + 1L]] <- pts_layer
  }

  layers <- c(layers, bands$over)
  chart <- jaspGraphsNg::vl_layer(layers) |>
    jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
  if (length(m_label) > 0L) {
    chart <- chart |>
      jaspGraphsNg::vl_resolve_scale(color = "shared", shape = "shared") |>
      jaspGraphsNg::vl_resolve_legend(color = "shared", shape = "shared")
  }
  chart
}

#' Build a theme-free Vega-Lite v6 Prior and Posterior density plot.
bff_plot_prior_posterior <- function(pp,
                                     effect_size_label,
                                     additional_info = TRUE,
                                     width = 420L,
                                     height = 340L) {
  x_arr <- as.numeric(pp$x)
  prior_arr <- as.numeric(pp$prior)
  post_arr <- as.numeric(pp$posterior)
  n <- length(x_arr)
  if (n < 2L) {
    stop("Not enough grid points for prior and posterior plot.", call. = FALSE)
  }

  curves_df <- data.frame(
    x       = c(x_arr, x_arr),
    density = c(prior_arr, post_arr),
    curve   = c(rep("Prior", n), rep("Posterior", n)),
    stringsAsFactors = FALSE
  )

  has_cri <- isTRUE(additional_info) && is.finite(pp$ci_lo) && is.finite(pp$ci_hi)
  max_y <- max(c(prior_arr, post_arr, 1e-6), na.rm = TRUE)
  y_top <- max_y * if (has_cri) 1.22 else 1.10

  x_scale <- jaspGraphsNg::vl_scale(domain = c(min(x_arr), max(x_arr)), zero = FALSE)
  y_scale <- jaspGraphsNg::vl_scale(domain = c(0.0, y_top))
  leg <- jaspGraphsNg::vl_legend(orient = "top", direction = "horizontal")

  line_layer <- jaspGraphsNg::vl_chart(curves_df) |>
    jaspGraphsNg::vl_mark_line(strokeWidth = 2.0, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x = jaspGraphsNg::vl_q("x", title = effect_size_label, scale = x_scale),
      y = jaspGraphsNg::vl_q("density", title = "Density", scale = y_scale),
      color = jaspGraphsNg::vl_n("curve", title = NULL, sort = c("Posterior", "Prior"), legend = leg),
      strokeDash = jaspGraphsNg::vl_n(
        "curve",
        title  = NULL,
        sort   = c("Posterior", "Prior"),
        scale  = jaspGraphsNg::vl_scale(
          domain = c("Posterior", "Prior"),
          range  = I(list(I(list(1, 0)), I(list(6, 4))))
        ),
        legend = leg
      ),
      tooltip = list(
        jaspGraphsNg::vl_tooltip("curve:N", title = "Distribution"),
        jaspGraphsNg::vl_tooltip("x:Q", format = ".3f", title = effect_size_label),
        jaspGraphsNg::vl_tooltip("density:Q", format = ".4f", title = "Density")
      )
    )

  layers <- list(line_layer)

  if (has_cri) {
    bar_y <- max_y * 1.12
    ci_df <- data.frame(lo = as.numeric(pp$ci_lo), hi = as.numeric(pp$ci_hi), y = bar_y)
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(ci_df) |>
      jaspGraphsNg::vl_mark_rule(strokeWidth = 2.0, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x  = jaspGraphsNg::vl_q("lo", title = effect_size_label, scale = x_scale),
        x2 = jaspGraphsNg::vl_field("hi"),
        y  = jaspGraphsNg::vl_q("y", title = "Density", scale = y_scale)
      )

    ticks_df <- data.frame(
      x     = c(as.numeric(pp$ci_lo), as.numeric(pp$ci_hi)),
      y     = c(bar_y, bar_y),
      label = c("95% CrI Lower", "95% CrI Upper"),
      stringsAsFactors = FALSE
    )
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(ticks_df) |>
      jaspGraphsNg::vl_mark_tick(thickness = 2.0, size = 10, orient = "vertical", clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x = jaspGraphsNg::vl_q("x", title = effect_size_label, scale = x_scale),
        y = jaspGraphsNg::vl_q("y", title = "Density", scale = y_scale),
        tooltip = list(
          jaspGraphsNg::vl_tooltip("label:N"),
          jaspGraphsNg::vl_tooltip("x:Q", format = ".3f", title = effect_size_label)
        )
      )

    if (is.finite(pp$post_median)) {
      med_df <- data.frame(
        x     = as.numeric(pp$post_median),
        y     = bar_y,
        label = sprintf("Posterior median = %.3f (95%% CrI [%.3f, %.3f])", pp$post_median, pp$ci_lo, pp$ci_hi),
        stringsAsFactors = FALSE
      )
      layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(med_df) |>
        jaspGraphsNg::vl_mark_point(filled = TRUE, size = 65, clip = TRUE) |>
        jaspGraphsNg::vl_encode(
          x = jaspGraphsNg::vl_q("x", title = effect_size_label, scale = x_scale),
          y = jaspGraphsNg::vl_q("y", title = "Density", scale = y_scale),
          tooltip = list(
            jaspGraphsNg::vl_tooltip("label:N", title = "Summary"),
            jaspGraphsNg::vl_tooltip("x:Q", format = ".3f", title = "Median")
          )
        )
    }
  }

  jaspGraphsNg::vl_layer(layers) |>
    jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height)) |>
    jaspGraphsNg::vl_resolve_scale(color = "shared", strokeDash = "shared") |>
    jaspGraphsNg::vl_resolve_legend(color = "shared", strokeDash = "shared")
}
