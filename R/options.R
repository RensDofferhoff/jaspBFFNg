# Typed QML option schemas and input resolvers for `jaspBFFNg`.
# Supports:
#   - Scalar numeric inputs and QML `{value, types, optionKey}` envelopes
#   - `$jaspFloat` non-finite sentinels (cleanly rejected with validation error)
#   - Safe formula expressions (`"5/2"`, `"sqrt(1)"`, `"c(2.0, 2.5)"`, `"2.0, 2.5"`)
#   - Multi-study numeric vectors / lists

.bff_base_option_fields <- function() {
  list(
    alternative_hypothesis = jaspNg::opt_enum(
      c("equal", "greater", "less"),
      default = "equal",
      alias   = "alternativeHypothesis"
    ),
    bayes_factor_type = jaspNg::opt_enum(
      c("BF10", "BF01", "LogBF10"),
      default = "BF10",
      alias   = "bayesFactorType"
    ),
    bayes_factor_with_prior_mode = jaspNg::opt_bool(
      default = FALSE,
      alias   = "bayesFactorWithPriorMode"
    ),
    bayes_factor_with_prior_mode_value = jaspNg::opt_any(
      default = 1.0,
      alias   = "bayesFactorWithPriorModeValue"
    ),
    plot_bayes_factor_function = jaspNg::opt_bool(
      default = TRUE,
      alias   = "plotBayesFactorFunction"
    ),
    plot_bayes_factor_function_additional_info = jaspNg::opt_bool(
      default = TRUE,
      alias   = "plotBayesFactorFunctionAdditionalInfo"
    ),
    plot_prior_and_posterior = jaspNg::opt_bool(
      default = FALSE,
      alias   = "plotPriorAndPosterior"
    ),
    plot_prior_and_posterior_additional_info = jaspNg::opt_bool(
      default = TRUE,
      alias   = "plotPriorAndPosteriorAdditionalInfo"
    ),
    prior_dispersion_r = jaspNg::opt_any(
      default = 1.0,
      alias   = "priorDispersionR"
    ),
    plot_width = jaspNg::opt_int(
      default = 420L,
      alias   = "plotWidth"
    ),
    plot_height = jaspNg::opt_int(
      default = 340L,
      alias   = "plotHeight"
    )
  )
}

.bff_make_options <- function(...) {
  do.call(jaspNg::jasp_options, c(list(...), .bff_base_option_fields()))
}

BFFOneSampleZTestOptions <- .bff_make_options(
  z_statistic = jaspNg::opt_any(default = 0.0, alias = "zStatistic"),
  sample_size = jaspNg::opt_any(default = 0L,  alias = "sampleSize")
)

BFFIndependentSamplesZTestOptions <- .bff_make_options(
  z_statistic         = jaspNg::opt_any(default = 0.0, alias = "zStatistic"),
  sample_size_group_1 = jaspNg::opt_any(default = 0L,  alias = "sampleSizeGroup1"),
  sample_size_group_2 = jaspNg::opt_any(default = 0L,  alias = "sampleSizeGroup2")
)

BFFOneSampleTTestOptions <- .bff_make_options(
  t_statistic = jaspNg::opt_any(default = 0.0, alias = "tStatistic"),
  sample_size = jaspNg::opt_any(default = 0L,  alias = "sampleSize")
)

BFFIndependentSamplesTTestOptions <- .bff_make_options(
  t_statistic         = jaspNg::opt_any(default = 0.0, alias = "tStatistic"),
  sample_size_group_1 = jaspNg::opt_any(default = 0L,  alias = "sampleSizeGroup1"),
  sample_size_group_2 = jaspNg::opt_any(default = 0L,  alias = "sampleSizeGroup2")
)

BFFANOVAOptions <- .bff_make_options(
  f_statistic          = jaspNg::opt_any(default = 0.0, alias = "fStatistic"),
  sample_size          = jaspNg::opt_any(default = 0L,  alias = "sampleSize"),
  degrees_of_freedom_1 = jaspNg::opt_any(default = 0L,  alias = "degreesOfFreedom1"),
  degrees_of_freedom_2 = jaspNg::opt_any(default = 0L,  alias = "degreesOfFreedom2")
)

BFFChi2Options <- .bff_make_options(
  chi2_statistic     = jaspNg::opt_any(default = 0.0, alias = "chi2Statistic"),
  sample_size        = jaspNg::opt_any(default = 0L,  alias = "sampleSize"),
  degrees_of_freedom = jaspNg::opt_any(default = 0L,  alias = "degreesOfFreedom")
)

# ── Scalar & Vector / Dataset-Column Input Coercion Helpers ──────────────────

.bff_clamp_plot_dim <- function(val, default) {
  v <- suppressWarnings(as.integer(val)[1L])
  if (is.na(v) || v <= 0L) v <- as.integer(default)
  max(200L, min(1600L, v))
}

.bff_parse_formula_string <- function(s, name) {
  cleaned <- trimws(gsub("\u2212", "-", s, fixed = TRUE))
  if (!nzchar(cleaned)) return(numeric(0))
  vals <- tryCatch(
    jaspNg::jasp_eval_formula(cleaned),
    error = function(e1) {
      if (grepl(",", cleaned, fixed = TRUE) && !grepl("^c\\s*\\(", cleaned)) {
        tryCatch(
          jaspNg::jasp_eval_formula(paste0("c(", cleaned, ")")),
          error = function(e2) {
            stop(sprintf("Invalid numeric expression for '%s': '%s'.", name, s), call. = FALSE)
          }
        )
      } else {
        stop(sprintf("Invalid numeric expression for '%s': '%s'.", name, s), call. = FALSE)
      }
    }
  )
  as.numeric(vals)
}

.bff_parse_scalar_double <- function(raw_val, default, name) {
  val <- jaspNg::jasp_unwrap_scalar(raw_val)
  if (is.null(val) || (is.atomic(val) && length(val) == 0L)) {
    return(as.numeric(default)[1L])
  }
  if (is.logical(val)) {
    stop(sprintf("Option '%s' must be a finite number.", name), call. = FALSE)
  }
  if (is.numeric(val)) {
    if (length(val) != 1L) {
      stop(sprintf("Option '%s' must be a single finite number.", name), call. = FALSE)
    }
    v <- as.numeric(val)[1L]
    if (is.na(v) || !is.finite(v)) {
      stop(sprintf("Option '%s' must be a finite number.", name), call. = FALSE)
    }
    return(v)
  }
  if (is.character(val)) {
    if (length(val) != 1L) {
      stop(sprintf("Option '%s' must be a single finite number.", name), call. = FALSE)
    }
    s <- trimws(val[1L])
    if (is.na(s) || !nzchar(s)) return(as.numeric(default)[1L])
    parsed <- .bff_parse_formula_string(s, name)
    if (length(parsed) != 1L || !is.finite(parsed[1L])) {
      stop(sprintf("Option '%s' must evaluate to a single finite number.", name), call. = FALSE)
    }
    return(as.numeric(parsed[1L]))
  }
  stop(sprintf("Option '%s' must be a finite number.", name), call. = FALSE)
}

.bff_parse_numeric_vector <- function(raw_val, default, name, integer_only = FALSE) {
  val <- jaspNg::jasp_unwrap_qml_recursive(raw_val)
  if (is.null(val) || (is.atomic(val) && length(val) == 0L) ||
      (is.list(val) && length(val) == 0L)) {
    out <- as.numeric(default)
  } else if (is.list(val) && !is.data.frame(val)) {
    pieces <- lapply(val, function(el) {
      .bff_parse_numeric_vector(el, default = NA_real_, name = name, integer_only = FALSE)
    })
    out <- unlist(pieces, use.names = FALSE)
  } else if (is.logical(val)) {
    stop(sprintf("Option '%s' must be numeric.", name), call. = FALSE)
  } else if (is.numeric(val)) {
    out <- as.numeric(val)
  } else if (is.character(val)) {
    if (length(val) == 1L) {
      s <- trimws(val[1L])
      if (is.na(s) || !nzchar(s)) {
        out <- as.numeric(default)
      } else {
        out <- .bff_parse_formula_string(s, name)
      }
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

  if (length(out) == 0L) {
    out <- as.numeric(default)
  }
  if (any(is.na(out)) || any(!is.finite(out))) {
    stop(sprintf("Option '%s' must contain only finite numbers.", name), call. = FALSE)
  }
  if (isTRUE(integer_only)) {
    if (any(abs(out - round(out)) > 1e-9)) {
      stop(sprintf("Option '%s' must contain integer values.", name), call. = FALSE)
    }
    out <- as.numeric(round(out))
  }
  as.numeric(out)
}

# Resolve a named list of study fields (each supporting scalar, vector, list,
# QML `{value, types}` envelopes, or safe formula expressions).
.bff_resolve_study_inputs <- function(field_specs) {
  vec_vals <- list()

  for (nm in names(field_specs)) {
    spec <- field_specs[[nm]]
    vec_vals[[nm]] <- .bff_parse_numeric_vector(
      spec$raw,
      default      = spec$default,
      name         = spec$label,
      integer_only = isTRUE(spec$integer_only)
    )
  }

  lens <- vapply(vec_vals, length, integer(1L))
  max_len <- max(lens)
  if (any(lens != 1L & lens != max_len)) {
    stop(
      sprintf(
        "Multi-study input lengths do not match (%s).",
        paste(sprintf("%s=%d", names(lens), lens), collapse = ", ")
      ),
      call. = FALSE
    )
  }
  for (nm in names(vec_vals)) {
    if (length(vec_vals[[nm]]) == 1L && max_len > 1L) {
      vec_vals[[nm]] <- rep(vec_vals[[nm]], max_len)
    }
  }

  list(
    values    = vec_vals,
    n_studies = as.integer(max_len)
  )
}
