# Typed QML option schemas and input resolvers for `jaspBFFNg`.
# Supports:
#   - Scalar numeric inputs and QML `{value, types, optionKey}` envelopes
#   - `$jaspFloat` non-finite sentinels (cleanly rejected with validation error)
#   - Safe formula expressions (`"5/2"`, `"sqrt(1)"`, `"c(2.0, 2.5)"`, `"2.0, 2.5"`)
#   - Multi-study numeric vectors / lists

.bff_base_option_fields <- function() {
  list(
    alternative_hypothesis                     = jaspNg::opt_enum(c("equal", "greater", "less"), default = "equal"),
    bayes_factor_type                          = jaspNg::opt_enum(c("BF10", "BF01", "LogBF10"), default = "BF10"),
    bayes_factor_with_prior_mode               = jaspNg::opt_bool(default = FALSE),
    bayes_factor_with_prior_mode_value         = jaspNg::opt_any(default = 1.0),
    plot_bayes_factor_function                 = jaspNg::opt_bool(default = TRUE),
    plot_bayes_factor_function_additional_info = jaspNg::opt_bool(default = TRUE),
    plot_prior_and_posterior                   = jaspNg::opt_bool(default = FALSE),
    plot_prior_and_posterior_additional_info   = jaspNg::opt_bool(default = TRUE),
    prior_dispersion_r                         = jaspNg::opt_any(default = 1.0),
    plot_width                                 = jaspNg::opt_int(default = 420L),
    plot_height                                = jaspNg::opt_int(default = 340L)
  )
}

.bff_make_options <- function(...) {
  do.call(jaspNg::jasp_options, c(list(...), .bff_base_option_fields()))
}

BFFOneSampleZTestOptions <- .bff_make_options(
  z_statistic = jaspNg::opt_any(default = 0.0),
  sample_size = jaspNg::opt_any(default = 0L)
)

BFFIndependentSamplesZTestOptions <- .bff_make_options(
  z_statistic         = jaspNg::opt_any(default = 0.0),
  sample_size_group_1 = jaspNg::opt_any(default = 0L),
  sample_size_group_2 = jaspNg::opt_any(default = 0L)
)

BFFOneSampleTTestOptions <- .bff_make_options(
  t_statistic = jaspNg::opt_any(default = 0.0),
  sample_size = jaspNg::opt_any(default = 0L)
)

BFFIndependentSamplesTTestOptions <- .bff_make_options(
  t_statistic         = jaspNg::opt_any(default = 0.0),
  sample_size_group_1 = jaspNg::opt_any(default = 0L),
  sample_size_group_2 = jaspNg::opt_any(default = 0L)
)

BFFANOVAOptions <- .bff_make_options(
  f_statistic          = jaspNg::opt_any(default = 0.0),
  sample_size          = jaspNg::opt_any(default = 0L),
  degrees_of_freedom_1 = jaspNg::opt_any(default = 0L),
  degrees_of_freedom_2 = jaspNg::opt_any(default = 0L)
)

BFFChi2Options <- .bff_make_options(
  chi2_statistic     = jaspNg::opt_any(default = 0.0),
  sample_size        = jaspNg::opt_any(default = 0L),
  degrees_of_freedom = jaspNg::opt_any(default = 0L)
)

# ── Scalar & Vector Input Coercion Helpers ───────────────────────────────────

.bff_clamp_plot_dim <- function(val, default) {
  v <- jaspNg::jasp_cell_int(val)
  if (is.null(v) || v <= 0L) v <- as.integer(default)
  max(200L, min(1600L, v))
}

.bff_parse_formula_string <- function(s, name) {
  cleaned <- trimws(gsub("\u2212", "-", s, fixed = TRUE))
  if (!nzchar(cleaned)) return(numeric(0))
  expr <- if (grepl(",", cleaned, fixed = TRUE) && !grepl("^c\\s*\\(", cleaned)) {
    tryCatch(
      return(as.numeric(jaspNg::jasp_eval_formula(cleaned))),
      error = function(e) paste0("c(", cleaned, ")")
    )
  } else {
    cleaned
  }
  tryCatch(
    as.numeric(jaspNg::jasp_eval_formula(expr)),
    error = function(e) {
      stop(sprintf("Invalid numeric expression for '%s': '%s'.", name, s), call. = FALSE)
    }
  )
}

.bff_parse_scalar_double <- function(raw_val, default, name) {
  val <- jaspNg::jasp_unwrap_scalar(raw_val)
  if (is.null(val) || (is.atomic(val) && length(val) == 0L)) {
    return(as.numeric(default)[1L])
  }
  if (is.list(val) || length(val) != 1L) {
    stop(sprintf("Option '%s' must be a single finite number.", name), call. = FALSE)
  }
  if (is.character(val)) val <- gsub("\u2212", "-", val, fixed = TRUE)
  jaspNg::jasp_parse_formula_num(val, default = as.numeric(default)[1L], name = name, allow_inf = FALSE)
}

.bff_parse_numeric_vector <- function(raw_val, default, name, integer_only = FALSE) {
  val <- jaspNg::jasp_unwrap_qml_recursive(raw_val)
  if (is.null(val) || length(val) == 0L) {
    out <- as.numeric(default)
  } else if (is.list(val) && !is.data.frame(val)) {
    out <- unlist(
      lapply(val, .bff_parse_numeric_vector, default = NA_real_, name = name, integer_only = FALSE),
      use.names = FALSE
    )
  } else if (is.numeric(val)) {
    out <- as.numeric(val)
  } else if (is.character(val)) {
    if (length(val) == 1L && (is.na(val[1L]) || !nzchar(trimws(val[1L])))) {
      out <- as.numeric(default)
    } else {
      out <- unlist(lapply(val, function(s) {
        if (is.na(s) || !nzchar(trimws(s))) {
          stop(sprintf("Option '%s' contains an empty element.", name), call. = FALSE)
        }
        .bff_parse_formula_string(s, name)
      }), use.names = FALSE)
    }
  } else {
    stop(sprintf("Option '%s' must be numeric.", name), call. = FALSE)
  }

  if (length(out) == 0L) out <- as.numeric(default)
  if (any(!is.finite(out))) {
    stop(sprintf("Option '%s' must contain only finite numbers.", name), call. = FALSE)
  }
  if (isTRUE(integer_only)) {
    if (any(abs(out - round(out)) > 1e-9)) {
      stop(sprintf("Option '%s' must contain integer values.", name), call. = FALSE)
    }
    out <- round(out)
  }
  as.numeric(out)
}

# Resolve a named list of study fields (scalar, vector, list, QML envelopes, or formula strings).
.bff_resolve_study_inputs <- function(field_specs) {
  vec_vals <- lapply(field_specs, function(spec) {
    .bff_parse_numeric_vector(
      spec$raw,
      default      = spec$default,
      name         = spec$label,
      integer_only = isTRUE(spec$integer_only)
    )
  })

  lens <- vapply(vec_vals, length, integer(1L))
  max_len <- max(lens)
  if (any(lens != 1L & lens != max_len)) {
    labels <- vapply(field_specs, `[[`, character(1L), "label")
    stop(
      sprintf(
        "Multi-study input lengths do not match (%s).",
        paste(sprintf("%s=%d", labels, lens), collapse = ", ")
      ),
      call. = FALSE
    )
  }
  if (max_len > 1L) {
    vec_vals <- lapply(vec_vals, function(v) if (length(v) == 1L) rep(v, max_len) else v)
  }

  list(values = vec_vals, n_studies = as.integer(max_len))
}
