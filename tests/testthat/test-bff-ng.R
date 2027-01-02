# 4-Layer Test Suite for `jaspBFFNg` (CRAN `BFF` 5.0.0 + NEO R NG SDK):
#   Layer 0: jasp_check() static QML/manifest/options/enum validation + hygiene checks
#   Layer 1: Direct numerical parity against BFF::z_test_BFF(), BFF::t_test_BFF(),
#            BFF::f_test_BFF(), and BFF::chi2_test_BFF() across all 6 analyses
#            (single-study & multi-study, BF10/BF01/LogBF10, directional & r > 1, prior/posterior)
#   Layer 2: Step DAG & local disk CAS warm hits (display/BF/plot toggles + loop-outside-step
#            multi-study independence on reorder/append)
#   Layer 3: Empty-dataset + open-dataset + D11 `_end` encoded dataset + QML `{types, value}`
#            envelopes + formula strings + invalid/extreme edge cases + expect_valid_document()
#            + expect_no_leaked_tokens(check_ids = TRUE) + strict Node vega-lite@6.5.0
#            + vega.parse() compile check on ALL emitted plots (0 errors, 0 warnings,
#            legends.length >= 1 on multi-series/annotated plots)

.bff_collect_plots <- function(nodes) {
  out <- list()
  for (n in unclass(nodes)) {
    if (identical(n$type, "plot") && identical(n$kind, "vega_lite")) {
      out[[length(out) + 1L]] <- n
    } else if (identical(n$type, "section") && is.list(n$children)) {
      out <- c(out, .bff_collect_plots(n$children))
    }
  }
  out
}

.bff_find_vl6_node_modules <- function() {
  cand_roots <- unique(c(
    normalizePath(file.path(getwd(), "..", "..", "..", "web", "node_modules", ".pnpm"), mustWork = FALSE),
    normalizePath(file.path(getwd(), "..", "..", "web", "node_modules", ".pnpm"), mustWork = FALSE),
    "/home/sp42/jasp-desktop/web/node_modules/.pnpm"
  ))
  for (rt in cand_roots) {
    if (!dir.exists(rt)) next
    dirs <- list.dirs(rt, full.names = TRUE, recursive = FALSE)
    vl6 <- dirs[grepl("^vega-lite@6\\.", basename(dirs))]
    if (length(vl6) > 0L) {
      nm_dir <- file.path(vl6[1L], "node_modules")
      if (file.exists(file.path(nm_dir, "vega-lite", "build", "index.js")) &&
          file.exists(file.path(nm_dir, "vega", "index.js"))) {
        return(nm_dir)
      }
    }
  }
  NULL
}

.bff_compile_vl6_specs <- function(plot_items) {
  nm_dir <- .bff_find_vl6_node_modules()
  testthat::skip_if(is.null(nm_dir), "Node vega-lite@6.x not found")
  node_bin <- Sys.which("node")
  testthat::skip_if(!nzchar(node_bin), "node binary not found")

  spec_file <- tempfile("bff_vl6_specs_", fileext = ".jsonl")
  on.exit(unlink(spec_file), add = TRUE)
  lines <- vapply(plot_items, function(p) {
    jaspNg::jasp_to_json(list(
      id             = p$id,
      title          = p$title,
      expect_legend  = isTRUE(p$expect_legend),
      spec           = p$spec
    ))
  }, character(1L))
  writeLines(lines, spec_file, useBytes = TRUE)

  vl_js <- file.path(nm_dir, "vega-lite", "build", "index.js")
  vg_js <- file.path(nm_dir, "vega", "index.js")
  js_code <- paste(
    'import fs from "fs";',
    sprintf('const vl = await import(%s);', jsonlite::toJSON(vl_js, auto_unbox = TRUE)),
    sprintf('const vega = await import(%s);', jsonlite::toJSON(vg_js, auto_unbox = TRUE)),
    'const raw = fs.readFileSync(process.argv[2], "utf8").trim();',
    'const items = raw ? raw.split(/\\r?\\n/).map(l => JSON.parse(l)) : [];',
    'let errs = 0, warns = 0, checked = 0, legendChecks = 0, legendFails = 0;',
    'const seen = new Set();',
    'const msgs = [];',
    'for (const it of items) {',
    '  const sig = JSON.stringify(it.spec);',
    '  if (sig.includes("jasp_zoom")) {',
    '    errs++; msgs.push("ZOOM " + it.id + ": forbidden jasp_zoom found");',
    '  }',
    '  if (seen.has(sig)) continue;',
    '  seen.add(sig); checked++;',
    '  const logger = {',
    '    level: () => 4,',
    '    warn: (...a) => { warns++; msgs.push("WARN " + it.id + ": " + a.join(" ")); },',
    '    error: (...a) => { errs++; msgs.push("ERR " + it.id + ": " + a.join(" ")); },',
    '    info: () => {}, debug: () => {}',
    '  };',
    '  try {',
    '    const compiled = vl.compile(it.spec, { logger });',
    '    vega.parse(compiled.spec);',
    '    if (it.expect_legend) {',
    '      legendChecks++;',
    '      const legends = Array.isArray(compiled.spec.legends) ? compiled.spec.legends : [];',
    '      if (legends.length < 1) {',
    '        legendFails++; errs++;',
    '        msgs.push("LEGEND " + it.id + ": expected legends.length >= 1, got " + legends.length);',
    '      }',
    '    }',
    '  } catch (e) {',
    '    errs++; msgs.push("EXC " + it.id + ": " + e.message);',
    '  }',
    '}',
    'console.log(JSON.stringify({ checked, total: items.length, errs, warns, legendChecks, legendFails, msgs }));',
    sep = "\n"
  )
  js_file <- tempfile("bff_vl6_check_", fileext = ".mjs")
  on.exit(unlink(js_file), add = TRUE)
  writeLines(js_code, js_file, useBytes = TRUE)

  out <- system2(node_bin, c(js_file, spec_file), stdout = TRUE, stderr = TRUE)
  parsed <- jsonlite::fromJSON(out[length(out)], simplifyVector = FALSE)
  list(
    checked      = as.integer(parsed$checked),
    total        = as.integer(parsed$total),
    errs         = as.integer(parsed$errs),
    warns        = as.integer(parsed$warns),
    legendChecks = as.integer(parsed$legendChecks),
    legendFails  = as.integer(parsed$legendFails),
    msgs         = unlist(parsed$msgs, use.names = FALSE)
  )
}

# Accumulate all emitted plots across Layers 1-3 for strict Node VL6 compile gate!
.bff_emitted_plots <- new.env(parent = emptyenv())
.bff_emitted_plots$items <- list()

.bff_run_and_record <- function(fn, data = NULL, options = list(), expect_legend = FALSE, ...) {
  res <- jaspNg::jasp_test_run(fn, data = data, options = options, ...)
  jaspNg::expect_valid_document(res$document)
  jaspNg::expect_no_leaked_tokens(res$document, check_ids = TRUE)
  ps <- .bff_collect_plots(res$document$nodes)
  if (length(ps) > 0L) {
    for (p in ps) {
      p$expect_legend <- isTRUE(expect_legend) || identical(p$id, "priorAndPosteriorPlot")
      .bff_emitted_plots$items[[length(.bff_emitted_plots$items) + 1L]] <- p
    }
  }
  res
}

# =============================================================================
# LAYER 0: Static QML + Manifest + Options + Package Hygiene Gate
# =============================================================================

testthat::test_that("Layer 0: jasp_check passes with 0 warnings and zero forbidden deps/calls", {
  warns <- jaspNg::jasp_check(jaspBFFNg::MODULE, check_qml_options = TRUE)
  testthat::expect_identical(warns, character(0))

  expected_analyses <- c(
    "bffOneSampleZTest",
    "bffIndependentSamplesZTest",
    "bffOneSampleTTest",
    "bffIndependentSamplesTTest",
    "bffANOVA",
    "bffChi2"
  )
  testthat::expect_setequal(names(jaspBFFNg::MODULE$analyses), expected_analyses)

  pkg_root <- tryCatch(getNamespaceInfo("jaspBFFNg", "path"), error = function(e) "")
  testthat::expect_true(nzchar(pkg_root) && dir.exists(pkg_root))

  desc_txt <- paste(readLines(file.path(pkg_root, "DESCRIPTION"), warn = FALSE), collapse = "\n")
  ns_txt   <- paste(readLines(file.path(pkg_root, "NAMESPACE"), warn = FALSE), collapse = "\n")
  r_files  <- list.files(file.path(pkg_root, "R"), pattern = "\\.R$", full.names = TRUE)
  r_txt    <- paste(unlist(lapply(r_files, readLines, warn = FALSE)), collapse = "\n")
  all_txt  <- paste(desc_txt, ns_txt, r_txt, sep = "\n")

  forbidden <- c(
    "jaspBase", "jaspGraphs\\b", "ggplot2", "svglite",
    "gridExtra", "jaspResults", "jaspbayes[-_]rs", paste0("\\bJ", "MP\\b")
  )
  for (pat in forbidden) {
    testthat::expect_false(
      grepl(pat, all_txt, perl = TRUE),
      info = sprintf("Forbidden pattern '%s' found in package sources", pat)
    )
  }

  # Ensure BFF::posterior_plot is never called in executable code
  r_code_no_comments <- gsub("#[^\n]*", "", r_txt, perl = TRUE)
  testthat::expect_false(grepl("posterior_plot\\s*\\(", r_code_no_comments, perl = TRUE))
})

# =============================================================================
# LAYER 1: Direct Numerical Parity vs CRAN BFF 5.0.0 (Single & Multi-Study)
# =============================================================================

testthat::test_that("Layer 1: Classic regression one-sample Z-test and all 6 analyses match BFF 5.0.0", {
  # Mirrors upstream tests/testthat/test-regression-bffonesampleztest.R
  r_z1 <- .bff_run_and_record(
    jaspBFFNg::bffOneSampleZTest,
    options = list(
      zStatistic              = 2.5,
      sampleSize              = 50L,
      alternativeHypothesis   = "equal",
      priorDispersionR        = 1,
      bayesFactorType         = "BF10",
      plotBayesFactorFunction = FALSE
    )
  )
  row_z1 <- r_z1$table("summaryTable")$rows[[1L]]
  ref_z1 <- BFF::z_test_BFF(z_stat = 2.5, n = 50, one_sample = TRUE, alternative = "two.sided", r = 1)
  testthat::expect_equal(row_z1$bf, exp(ref_z1$log_bf_h1), tolerance = 1e-12)
  testthat::expect_equal(row_z1$priorMode, ref_z1$omega_h1, tolerance = 1e-12)

  # All 6 active analyses across BF10, BF01, LogBF10 + fixed omega = 0.5
  cases <- list(
    list(
      fn    = jaspBFFNg::bffOneSampleZTest,
      opts  = list(zStatistic = 2.5, sampleSize = 50L),
      ref   = BFF::z_test_BFF(z_stat = 2.5, n = 50, one_sample = TRUE, alternative = "two.sided", r = 1),
      ref_o = BFF::z_test_BFF(z_stat = 2.5, n = 50, one_sample = TRUE, alternative = "two.sided", r = 1, omega = 0.5)
    ),
    list(
      fn    = jaspBFFNg::bffIndependentSamplesZTest,
      opts  = list(zStatistic = 2.5, sampleSizeGroup1 = 50L, sampleSizeGroup2 = 50L),
      ref   = BFF::z_test_BFF(z_stat = 2.5, n1 = 50, n2 = 50, one_sample = FALSE, alternative = "two.sided", r = 1),
      ref_o = BFF::z_test_BFF(z_stat = 2.5, n1 = 50, n2 = 50, one_sample = FALSE, alternative = "two.sided", r = 1, omega = 0.5)
    ),
    list(
      fn    = jaspBFFNg::bffOneSampleTTest,
      opts  = list(tStatistic = 2.5, sampleSize = 50L),
      ref   = BFF::t_test_BFF(t_stat = 2.5, n = 50, one_sample = TRUE, alternative = "two.sided", r = 1),
      ref_o = BFF::t_test_BFF(t_stat = 2.5, n = 50, one_sample = TRUE, alternative = "two.sided", r = 1, omega = 0.5)
    ),
    list(
      fn    = jaspBFFNg::bffIndependentSamplesTTest,
      opts  = list(tStatistic = -3.0, sampleSizeGroup1 = 25L, sampleSizeGroup2 = 25L),
      ref   = BFF::t_test_BFF(t_stat = -3.0, n1 = 25, n2 = 25, one_sample = FALSE, alternative = "two.sided", r = 1),
      ref_o = BFF::t_test_BFF(t_stat = -3.0, n1 = 25, n2 = 25, one_sample = FALSE, alternative = "two.sided", r = 1, omega = 0.5)
    ),
    list(
      fn    = jaspBFFNg::bffANOVA,
      opts  = list(fStatistic = 3.8, sampleSize = 60L, degreesOfFreedom1 = 2L, degreesOfFreedom2 = 57L),
      ref   = BFF::f_test_BFF(f_stat = 3.8, n = 60, df1 = 2, df2 = 57, r = 1),
      ref_o = BFF::f_test_BFF(f_stat = 3.8, n = 60, df1 = 2, df2 = 57, r = 1, omega = 0.5)
    ),
    list(
      fn    = jaspBFFNg::bffChi2,
      opts  = list(chi2Statistic = 10.5, sampleSize = 80L, degreesOfFreedom = 3L),
      # Exact Johnson et al. (2023) closed-form for r = 1:
      # tau2(w) = n * w^2 / df; BF10 = (1+tau2)^(-df/2-1) * (1 + tau2*h/(df*(1+tau2))) * exp(tau2*h/(2*(1+tau2)))
      ref   = {
        om_s <- seq(0.01, 3, by = 0.01)
        lbf_s <- vapply(om_s, function(w) {
          t2 <- 80 * w^2 / 3
          a <- t2 / (1 + t2)
          -(3 / 2 + 1) * log1p(t2) + 0.5 * a * 10.5 + log1p(a * 10.5 / 3)
        }, numeric(1L))
        lbf_all <- c(0, lbf_s)
        om_all <- c(0, om_s)
        i_max <- which.max(lbf_all)
        list(log_bf_h1 = lbf_all[i_max], omega_h1 = om_all[i_max])
      },
      ref_o = {
        t2 <- 80 * 0.5^2 / 3
        a <- t2 / (1 + t2)
        list(log_bf_h1 = -(3 / 2 + 1) * log1p(t2) + 0.5 * a * 10.5 + log1p(a * 10.5 / 3), omega_h1 = 0.5)
      }
    )
  )

  for (cs in cases) {
    r10 <- .bff_run_and_record(
      cs$fn,
      options = c(cs$opts, list(
        bayesFactorType                       = "BF10",
        bayesFactorWithPriorMode              = TRUE,
        bayesFactorWithPriorModeValue         = 0.5,
        plotBayesFactorFunction               = TRUE,
        plotBayesFactorFunctionAdditionalInfo = TRUE
      )),
      expect_legend = TRUE
    )
    r01 <- .bff_run_and_record(
      cs$fn,
      options = c(cs$opts, list(
        bayesFactorType                       = "BF01",
        bayesFactorWithPriorMode              = TRUE,
        bayesFactorWithPriorModeValue         = 0.5,
        plotBayesFactorFunction               = TRUE,
        plotBayesFactorFunctionAdditionalInfo = FALSE
      )),
      expect_legend = FALSE
    )
    rlog <- .bff_run_and_record(
      cs$fn,
      options = c(cs$opts, list(
        bayesFactorType                       = "LogBF10",
        bayesFactorWithPriorMode              = FALSE,
        plotBayesFactorFunction               = TRUE,
        plotBayesFactorFunctionAdditionalInfo = TRUE
      )),
      expect_legend = TRUE
    )

    b10  <- r10$table("summaryTable")$rows[[1L]]$bf
    b01  <- r01$table("summaryTable")$rows[[1L]]$bf
    blog <- rlog$table("summaryTable")$rows[[1L]]$bf

    testthat::expect_equal(b10, exp(cs$ref$log_bf_h1), tolerance = 1e-11)
    testthat::expect_equal(b01, exp(-cs$ref$log_bf_h1), tolerance = 1e-11)
    testthat::expect_equal(blog, cs$ref$log_bf_h1, tolerance = 1e-11)
    testthat::expect_equal(r10$table("summaryTable")$rows[[1L]]$priorMode, cs$ref$omega_h1, tolerance = 1e-12)

    o10 <- r10$table("omegaTable")$rows[[1L]]
    o01 <- r01$table("omegaTable")$rows[[1L]]
    testthat::expect_equal(o10$priorMode, 0.5, tolerance = 1e-12)
    testthat::expect_equal(o10$bf, exp(cs$ref_o$log_bf_h1), tolerance = 1e-11)
    testthat::expect_equal(o01$bf, exp(-cs$ref_o$log_bf_h1), tolerance = 1e-11)
  }
})

testthat::test_that("Layer 1: Directional hypotheses, fractional r > 1, and prior/posterior plots match BFF 5.0.0", {
  for (r_val in c(1.0, 2.5)) {
    for (alt in c("equal", "greater", "less")) {
      alt_r <- switch(alt, equal = "two.sided", greater = "greater", less = "less")

      res_z <- .bff_run_and_record(
        jaspBFFNg::bffOneSampleZTest,
        options = list(
          zStatistic            = 2.2,
          sampleSize            = 40L,
          alternativeHypothesis = alt,
          priorDispersionR      = r_val,
          bayesFactorType       = "BF10",
          plotPriorAndPosterior = identical(r_val, 1.0) && identical(alt, "greater")
        ),
        expect_legend = TRUE
      )
      ref_z <- BFF::z_test_BFF(z_stat = 2.2, n = 40, one_sample = TRUE, alternative = alt_r, r = r_val)
      testthat::expect_equal(res_z$table("summaryTable")$rows[[1L]]$bf, exp(ref_z$log_bf_h1), tolerance = 1e-11)

      res_t <- .bff_run_and_record(
        jaspBFFNg::bffIndependentSamplesTTest,
        options = list(
          tStatistic            = -2.4,
          sampleSizeGroup1      = 25L,
          sampleSizeGroup2      = 18L,
          alternativeHypothesis = alt,
          priorDispersionR      = r_val,
          bayesFactorType       = "BF01",
          plotPriorAndPosterior = identical(r_val, 2.5) && identical(alt, "less")
        ),
        expect_legend = TRUE
      )
      ref_t <- BFF::t_test_BFF(t_stat = -2.4, n1 = 25, n2 = 18, one_sample = FALSE, alternative = alt_r, r = r_val)
      testthat::expect_equal(res_t$table("summaryTable")$rows[[1L]]$bf, exp(-ref_t$log_bf_h1), tolerance = 1e-11)

      fn_texts <- vapply(res_z$table("summaryTable")$footnotes, function(f) f$text, character(1L))
      if (r_val != 1.0) {
        testthat::expect_true(any(grepl("r = 2.50", fn_texts, fixed = TRUE)))
      } else {
        testthat::expect_false(any(grepl("prior dispersion r =", fn_texts, fixed = TRUE)))
      }
    }
  }

  # Higher-order r + prior/posterior plots for ANOVA & Chi2
  r_f <- .bff_run_and_record(
    jaspBFFNg::bffANOVA,
    options = list(
      fStatistic            = 4.5,
      sampleSize            = 60L,
      degreesOfFreedom1     = 2L,
      degreesOfFreedom2     = 57L,
      priorDispersionR      = 2.5,
      bayesFactorType       = "LogBF10",
      plotPriorAndPosterior = TRUE
    ),
    expect_legend = TRUE
  )
  ref_f <- BFF::f_test_BFF(f_stat = 4.5, n = 60, df1 = 2, df2 = 57, r = 2.5)
  testthat::expect_equal(r_f$table("summaryTable")$rows[[1L]]$bf, ref_f$log_bf_h1, tolerance = 1e-11)

  r_c <- .bff_run_and_record(
    jaspBFFNg::bffChi2,
    options = list(
      chi2Statistic         = 8.5,
      sampleSize            = 100L,
      degreesOfFreedom      = 2L,
      priorDispersionR      = 2.5,
      bayesFactorType       = "LogBF10",
      plotPriorAndPosterior = TRUE
    ),
    expect_legend = TRUE
  )
  # Independent quadrature oracle at reported omega_h1 (r = 2.5, df = 2, n = 100, chi2 = 8.5)
  om_c <- r_c$table("summaryTable")$rows[[1L]]$priorMode
  tau2_c <- (100 * om_c^2) / (2 + 2 * 2.5 - 2)
  q_c <- stats::integrate(
    function(lam) stats::dchisq(8.5, df = 2, ncp = lam) * stats::dgamma(lam, shape = 1 + 2.5, scale = 2 * tau2_c),
    lower = 0, upper = Inf, rel.tol = 1e-11
  )$value / stats::dchisq(8.5, df = 2)
  testthat::expect_equal(om_c, 0.22, tolerance = 1e-12)
  testthat::expect_equal(r_c$table("summaryTable")$rows[[1L]]$bf, log(q_c), tolerance = 1e-8)
})

testthat::test_that("Layer 1: Multi-study aggregation across all 6 analyses matches exact BFF log-BF sums", {
  # 1. One-sample Z-test multi-study vs direct BFF::z_test_BFF() vector call
  rz_m <- .bff_run_and_record(
    jaspBFFNg::bffOneSampleZTest,
    options = list(
      zStatistic                    = c(2.0, 2.5, 1.8),
      sampleSize                    = c(40L, 50L, 45L),
      alternativeHypothesis         = "equal",
      bayesFactorType               = "LogBF10",
      bayesFactorWithPriorMode      = TRUE,
      bayesFactorWithPriorModeValue = 0.4,
      plotBayesFactorFunction       = TRUE
    ),
    expect_legend = TRUE
  )
  ref_zm <- BFF::z_test_BFF(z_stat = c(2.0, 2.5, 1.8), n = c(40, 50, 45), one_sample = TRUE)
  ref_zm_o <- BFF::z_test_BFF(z_stat = c(2.0, 2.5, 1.8), n = c(40, 50, 45), one_sample = TRUE, omega = 0.4)
  testthat::expect_equal(rz_m$table("summaryTable")$rows[[1L]]$n, 3L)
  testthat::expect_equal(rz_m$table("summaryTable")$rows[[1L]]$bf, ref_zm$log_bf_h1, tolerance = 1e-12)
  testthat::expect_equal(rz_m$table("summaryTable")$rows[[1L]]$priorMode, ref_zm$omega_h1, tolerance = 1e-12)
  testthat::expect_equal(rz_m$table("omegaTable")$rows[[1L]]$bf, ref_zm_o$log_bf_h1, tolerance = 1e-12)

  # 2. Independent-samples Z-test multi-study vs direct BFF::z_test_BFF() vector call
  riz_m <- .bff_run_and_record(
    jaspBFFNg::bffIndependentSamplesZTest,
    options = list(
      zStatistic                            = c(2.0, 2.5),
      sampleSizeGroup1                      = c(20L, 30L),
      sampleSizeGroup2                      = c(25L, 22L),
      alternativeHypothesis                 = "greater",
      bayesFactorType                       = "LogBF10",
      plotBayesFactorFunction               = TRUE,
      plotBayesFactorFunctionAdditionalInfo = FALSE
    ),
    expect_legend = TRUE
  )
  ref_izm <- BFF::z_test_BFF(z_stat = c(2.0, 2.5), n1 = c(20, 30), n2 = c(25, 22), one_sample = FALSE, alternative = "greater")
  testthat::expect_equal(riz_m$table("summaryTable")$rows[[1L]]$bf, ref_izm$log_bf_h1, tolerance = 1e-12)

  # 3. One-sample T-test multi-study vs exact sum of single-study BFF::t_test_BFF()
  rt_m <- .bff_run_and_record(
    jaspBFFNg::bffOneSampleTTest,
    options = list(
      tStatistic              = c(2.0, 2.5),
      sampleSize              = c(40L, 50L),
      alternativeHypothesis   = "equal",
      bayesFactorType         = "LogBF10",
      plotBayesFactorFunction = TRUE
    ),
    expect_legend = TRUE
  )
  t1 <- BFF::t_test_BFF(t_stat = 2.0, n = 40, one_sample = TRUE)
  t2 <- BFF::t_test_BFF(t_stat = 2.5, n = 50, one_sample = TRUE)
  t_sum <- t1$BFF$log_bf + t2$BFF$log_bf
  testthat::expect_equal(rt_m$table("summaryTable")$rows[[1L]]$bf, max(t_sum), tolerance = 1e-12)
  testthat::expect_equal(rt_m$table("summaryTable")$rows[[1L]]$priorMode, t1$BFF$omega[which.max(t_sum)], tolerance = 1e-12)

  # 4. Independent-samples T-test multi-study vs exact sum of single-study BFF::t_test_BFF()
  rit_m <- .bff_run_and_record(
    jaspBFFNg::bffIndependentSamplesTTest,
    options = list(
      tStatistic              = c(2.1, 2.8),
      sampleSizeGroup1        = c(25L, 30L),
      sampleSizeGroup2        = c(25L, 32L),
      alternativeHypothesis   = "greater",
      bayesFactorType         = "LogBF10",
      plotBayesFactorFunction = TRUE
    ),
    expect_legend = TRUE
  )
  it1 <- BFF::t_test_BFF(t_stat = 2.1, n1 = 25, n2 = 25, one_sample = FALSE, alternative = "greater")
  it2 <- BFF::t_test_BFF(t_stat = 2.8, n1 = 30, n2 = 32, one_sample = FALSE, alternative = "greater")
  it_sum <- it1$BFF$log_bf + it2$BFF$log_bf
  testthat::expect_equal(rit_m$table("summaryTable")$rows[[1L]]$bf, max(it_sum), tolerance = 1e-12)

  # 5. ANOVA multi-study vs exact sum of single-study BFF::f_test_BFF()
  rf_m <- .bff_run_and_record(
    jaspBFFNg::bffANOVA,
    options = list(
      fStatistic              = c(3.5, 4.5),
      sampleSize              = c(50L, 60L),
      degreesOfFreedom1       = c(2L, 2L),
      degreesOfFreedom2       = c(47L, 57L),
      bayesFactorType         = "LogBF10",
      plotBayesFactorFunction = TRUE
    ),
    expect_legend = TRUE
  )
  f1 <- BFF::f_test_BFF(f_stat = 3.5, n = 50, df1 = 2, df2 = 47)
  f2 <- BFF::f_test_BFF(f_stat = 4.5, n = 60, df1 = 2, df2 = 57)
  f_sum <- f1$BFF$log_bf + f2$BFF$log_bf
  testthat::expect_equal(rf_m$table("summaryTable")$rows[[1L]]$bf, max(f_sum), tolerance = 1e-12)

  # 6. Chi2 multi-study (scalar df recycled) vs exact sum of Johnson (2023) log-BF curves
  rc_m <- .bff_run_and_record(
    jaspBFFNg::bffChi2,
    options = list(
      chi2Statistic           = c(6.5, 8.5),
      sampleSize              = c(80L, 100L),
      degreesOfFreedom        = 2L,
      bayesFactorType         = "LogBF10",
      plotBayesFactorFunction = TRUE
    ),
    expect_legend = TRUE
  )
  om_grid <- c(0, seq(0.01, 3, by = 0.01))
  chi2_lbf_r1 <- function(h, n, df, om) {
    if (om == 0) return(0)
    t2 <- n * om^2 / df
    a <- t2 / (1 + t2)
    -(df / 2 + 1) * log1p(t2) + 0.5 * a * h + log1p(a * h / df)
  }
  c_sum <- vapply(om_grid, function(w) chi2_lbf_r1(6.5, 80, 2, w) + chi2_lbf_r1(8.5, 100, 2, w), numeric(1L))
  testthat::expect_equal(rc_m$table("summaryTable")$rows[[1L]]$bf, max(c_sum), tolerance = 1e-12)
  testthat::expect_equal(rc_m$table("summaryTable")$rows[[1L]]$priorMode, om_grid[which.max(c_sum)], tolerance = 1e-12)
})

testthat::test_that("Regression: Chi2 bypasses CRAN BFF 5.0.0 bugs (1 + tau2^2 and extra k) & matches Johnson (2023) + quadrature", {
  quad_chi2_bf10 <- function(h, df, tau2, r) {
    shape <- 0.5 * df + r
    scale <- 2.0 * tau2
    hi <- stats::qgamma(1 - 1e-13, shape = shape, scale = scale)
    num <- stats::integrate(
      function(lam) stats::dchisq(h, df = df, ncp = lam) * stats::dgamma(lam, shape = shape, scale = scale),
      lower = 0, upper = hi, rel.tol = 1e-11
    )$value
    num / stats::dchisq(h, df = df)
  }

  # 1. 3-way scenario `chi2_default_bf10_mode_plot`: chi2=10.5, n=80, df=3, r=1, omega=0.5
  # CRAN BFF 5.0.0 returned BF10(0.5) = 0.00075517 (3,161x wrong!) and max=8.1784 at w=0.09.
  r_s1 <- .bff_run_and_record(
    jaspBFFNg::bffChi2,
    options = list(
      chi2Statistic                 = 10.5,
      sampleSize                    = 80L,
      degreesOfFreedom              = 3L,
      priorDispersionR              = 1.0,
      bayesFactorType               = "BF10",
      bayesFactorWithPriorMode      = TRUE,
      bayesFactorWithPriorModeValue = 0.5,
      plotBayesFactorFunction       = TRUE
    ),
    expect_legend = TRUE
  )
  s1_sum <- r_s1$table("summaryTable")$rows[[1L]]
  s1_om  <- r_s1$table("omegaTable")$rows[[1L]]
  testthat::expect_equal(s1_sum$bf, 7.323828364421007, tolerance = 1e-10)
  testthat::expect_equal(s1_sum$priorMode, 0.24, tolerance = 1e-12)
  testthat::expect_equal(s1_om$bf, 2.3871921684417026, tolerance = 1e-10)
  testthat::expect_equal(s1_om$bf, quad_chi2_bf10(10.5, 3, 80 * 0.5^2 / 3, 1.0), tolerance = 1e-8)

  # 2. 3-way scenario `chi2_johnson2023_logbf10_r25`: chi2=12.646, n=707, df=6, r=2.5
  # CRAN BFF 5.0.0 returned log(max BF10) = 1.6528 at w=0.03 instead of 1.1534 at w=0.09.
  r_s2 <- .bff_run_and_record(
    jaspBFFNg::bffChi2,
    options = list(
      chi2Statistic                 = 12.646,
      sampleSize                    = 707L,
      degreesOfFreedom              = 6L,
      priorDispersionR              = 2.5,
      bayesFactorType               = "LogBF10",
      bayesFactorWithPriorMode      = TRUE,
      bayesFactorWithPriorModeValue = 0.15,
      plotBayesFactorFunction       = TRUE
    ),
    expect_legend = TRUE
  )
  s2_sum <- r_s2$table("summaryTable")$rows[[1L]]
  s2_om  <- r_s2$table("omegaTable")$rows[[1L]]
  testthat::expect_equal(s2_sum$bf, 1.153405611472198, tolerance = 1e-10)
  testthat::expect_equal(s2_sum$priorMode, 0.09, tolerance = 1e-12)
  testthat::expect_equal(exp(s2_sum$bf), quad_chi2_bf10(12.646, 6, 707 * 0.09^2 / (6 + 2 * 2.5 - 2), 2.5), tolerance = 1e-7)
  testthat::expect_equal(exp(s2_om$bf), quad_chi2_bf10(12.646, 6, 707 * 0.15^2 / (6 + 2 * 2.5 - 2), 2.5), tolerance = 1e-7)

  # 3. Published Johnson et al. (2023) PNAS Fig. 2/3 benchmark: chi2=12.6462, n=707, df=6, r=1
  # Published max BF10 = 3.07 at RMSES = 0.035 (Cohen's w = sqrt(6) * 0.035 = 0.0857).
  fit_j23 <- jaspBFFNg:::.bff_chi2_test_bff(
    chi2_stat = 12.6462, n = 707, df = 6, r = 1.0,
    omega_sequence = seq(0.01, 0.30, length.out = 291L)
  )
  testthat::expect_lt(abs(exp(fit_j23$log_bf_h1) - 3.07), 0.005)
  testthat::expect_lt(abs(fit_j23$omega_h1 / sqrt(6) - 0.035), 0.001)

  # 4. Quadrature parity across integer (r=1, 2, 3) & fractional (r=1.5, 3.25) and chi2=0 limit
  for (r_val in c(1.0, 1.5, 2.0, 3.0, 3.25)) {
    tau2_test <- 0.9
    lbf_got <- jaspBFFNg:::.bff_log_bf10_chi2_single(12.65, df = 6, tau2 = tau2_test, r = r_val)
    testthat::expect_equal(exp(lbf_got), quad_chi2_bf10(12.65, 6, tau2_test, r_val), tolerance = 1e-7)
    lbf_zero <- jaspBFFNg:::.bff_log_bf10_chi2_single(0.0, df = 4, tau2 = tau2_test, r = r_val)
    testthat::expect_equal(lbf_zero, -(2.0 + r_val) * log1p(tau2_test), tolerance = 1e-13)
  }

  # 5. Overflow-free log-space evaluation on extreme chi2=2000 (where linear 1F1 overflows Inf)
  r_ext <- .bff_run_and_record(
    jaspBFFNg::bffChi2,
    options = list(
      chi2Statistic           = 2000.0,
      sampleSize              = 5000L,
      degreesOfFreedom        = 5L,
      priorDispersionR        = 2.5,
      bayesFactorType         = "LogBF10",
      plotBayesFactorFunction = FALSE
    )
  )
  testthat::expect_true(is.finite(r_ext$table("summaryTable")$rows[[1L]]$bf))
  testthat::expect_gt(r_ext$table("summaryTable")$rows[[1L]]$bf, 500.0)

  # 6. Plot layout: Classic [0, 1] x-domain by default, clean ticks, right-margin non-colliding evidence labels
  p_s1 <- .bff_collect_plots(r_s1$document$nodes)[[1L]]$spec
  l_s1 <- Filter(function(ly) identical(ly$mark$type, "line"), p_s1$layer)[[1L]]
  t_s1 <- Filter(function(ly) identical(ly$mark$type, "text"), p_s1$layer)[[1L]]
  testthat::expect_equal(as.numeric(l_s1$encoding$x$scale$domain), c(0.0, 1.0), tolerance = 1e-12)
  testthat::expect_identical(l_s1$encoding$y$title, "BF\u2081\u2080")
  testthat::expect_false(is.null(l_s1$encoding$y$axis$labelExpr))
  testthat::expect_identical(t_s1$encoding$x$value, "width")
  testthat::expect_identical(t_s1$mark$align, "left")
  testthat::expect_gt(t_s1$mark$dx, 0)
  testthat::expect_null(t_s1$mark$clip)

  p_s2 <- .bff_collect_plots(r_s2$document$nodes)[[1L]]$spec
  l_s2 <- Filter(function(ly) identical(ly$mark$type, "line"), p_s2$layer)[[1L]]
  testthat::expect_equal(as.numeric(l_s2$encoding$x$scale$domain), c(0.0, 1.0), tolerance = 1e-12)
  testthat::expect_identical(l_s2$encoding$y$title, "log(BF\u2081\u2080)")
  ticks_s2 <- as.numeric(l_s2$encoding$y$axis$values)
  testthat::expect_true(all(abs(ticks_s2 - round(ticks_s2)) < 1e-9))
  testthat::expect_true(any(abs(ticks_s2) < 1e-9))

  # 7. User prior mode > 1.0 expands x-domain cleanly beyond 1.0
  r_wide <- .bff_run_and_record(
    jaspBFFNg::bffChi2,
    options = list(
      chi2Statistic                 = 10.5,
      sampleSize                    = 80L,
      degreesOfFreedom              = 3L,
      bayesFactorType               = "BF10",
      bayesFactorWithPriorMode      = TRUE,
      bayesFactorWithPriorModeValue = 1.8,
      plotBayesFactorFunction       = TRUE
    ),
    expect_legend = TRUE
  )
  p_w <- .bff_collect_plots(r_wide$document$nodes)[[1L]]$spec
  l_w <- Filter(function(ly) identical(ly$mark$type, "line"), p_w$layer)[[1L]]
  dom_w <- as.numeric(l_w$encoding$x$scale$domain)
  testthat::expect_equal(dom_w[1L], 0.0, tolerance = 1e-12)
  testthat::expect_gte(dom_w[2L], 1.8)
})

# =============================================================================
# LAYER 2: Step DAG & Local Disk CAS Granularity (Display Toggles + Multi-Study)
# =============================================================================

testthat::test_that("Layer 2: CAS hits on display/scale/plot toggles and per-study multi-study reuse", {
  cas_dir <- tempfile("bff-cas-")
  on.exit(unlink(cas_dir, recursive = TRUE, force = TRUE), add = TRUE)
  cas <- jaspNg::jasp_local_disk_cas(cas_dir)

  base_opts <- list(
    tStatistic                            = 2.5,
    sampleSize                            = 50L,
    alternativeHypothesis                 = "equal",
    priorDispersionR                      = 1.0,
    bayesFactorType                       = "BF10",
    bayesFactorWithPriorMode              = FALSE,
    plotBayesFactorFunction               = TRUE,
    plotBayesFactorFunctionAdditionalInfo = TRUE
  )

  # Cold run
  r_cold <- .bff_run_and_record(
    jaspBFFNg::bffOneSampleTTest,
    options = base_opts,
    cache = cas,
    cas_threshold_ms = 0,
    expect_legend = TRUE
  )
  testthat::expect_equal(r_cold$stats$hits, 0L)
  testthat::expect_gte(r_cold$stats$misses_persisted, 1L)

  # Toggle BF01 + additionalInfo OFF -> curve step hits CAS (0 misses)
  r_bf01 <- .bff_run_and_record(
    jaspBFFNg::bffOneSampleTTest,
    options = utils::modifyList(base_opts, list(
      bayesFactorType                       = "BF01",
      plotBayesFactorFunctionAdditionalInfo = FALSE
    )),
    cache = cas,
    cas_threshold_ms = 0,
    expect_legend = FALSE
  )
  testthat::expect_gte(r_bf01$stats$hits, 1L)
  testthat::expect_equal(r_bf01$stats$misses_persisted, 0L)

  # Toggle LogBF10 + plot OFF -> curve step still hits CAS (0 misses)
  r_log <- .bff_run_and_record(
    jaspBFFNg::bffOneSampleTTest,
    options = utils::modifyList(base_opts, list(
      bayesFactorType         = "LogBF10",
      plotBayesFactorFunction = FALSE
    )),
    cache = cas,
    cas_threshold_ms = 0
  )
  testthat::expect_gte(r_log$stats$hits, 1L)
  testthat::expect_equal(r_log$stats$misses_persisted, 0L)

  # Enable user prior mode (0.4) -> curve hits CAS (1 hit), omega step misses (1 miss)
  r_u1 <- .bff_run_and_record(
    jaspBFFNg::bffOneSampleTTest,
    options = utils::modifyList(base_opts, list(
      bayesFactorWithPriorMode      = TRUE,
      bayesFactorWithPriorModeValue = 0.4
    )),
    cache = cas,
    cas_threshold_ms = 0,
    expect_legend = TRUE
  )
  testthat::expect_equal(r_u1$stats$hits, 1L)
  testthat::expect_equal(r_u1$stats$misses_persisted, 1L)

  # Change user prior mode (0.8) -> curve still hits (1 hit), new omega misses (1 miss)
  r_u2 <- .bff_run_and_record(
    jaspBFFNg::bffOneSampleTTest,
    options = utils::modifyList(base_opts, list(
      bayesFactorWithPriorMode      = TRUE,
      bayesFactorWithPriorModeValue = 0.8
    )),
    cache = cas,
    cas_threshold_ms = 0,
    expect_legend = TRUE
  )
  testthat::expect_equal(r_u2$stats$hits, 1L)
  testthat::expect_equal(r_u2$stats$misses_persisted, 1L)

  # Re-run omega = 0.8 on BF01 -> BOTH curve and omega hit CAS (2 hits, 0 misses)
  r_u2_bf01 <- .bff_run_and_record(
    jaspBFFNg::bffOneSampleTTest,
    options = utils::modifyList(base_opts, list(
      bayesFactorType               = "BF01",
      bayesFactorWithPriorMode      = TRUE,
      bayesFactorWithPriorModeValue = 0.8
    )),
    cache = cas,
    cas_threshold_ms = 0,
    expect_legend = TRUE
  )
  testthat::expect_equal(r_u2_bf01$stats$hits, 2L)
  testthat::expect_equal(r_u2_bf01$stats$misses_persisted, 0L)

  # Loop-outside-step multi-study cache independence:
  # Run [A, B] -> reorder [B, A] (100% hits!) -> append C [A, B, C] (2 hits, 1 miss!)
  cas_m <- jaspNg::jasp_local_disk_cas(file.path(cas_dir, "multi"))
  m_ab <- .bff_run_and_record(
    jaspBFFNg::bffOneSampleZTest,
    options = list(zStatistic = c(1.9, 2.6), sampleSize = c(35L, 55L), plotBayesFactorFunction = FALSE),
    cache = cas_m,
    cas_threshold_ms = 0
  )
  testthat::expect_equal(m_ab$stats$hits, 0L)
  testthat::expect_equal(m_ab$stats$misses_persisted, 2L)

  m_ba <- .bff_run_and_record(
    jaspBFFNg::bffOneSampleZTest,
    options = list(zStatistic = c(2.6, 1.9), sampleSize = c(55L, 35L), plotBayesFactorFunction = FALSE),
    cache = cas_m,
    cas_threshold_ms = 0
  )
  testthat::expect_equal(m_ba$stats$hits, 2L)
  testthat::expect_equal(m_ba$stats$misses_persisted, 0L)

  m_abc <- .bff_run_and_record(
    jaspBFFNg::bffOneSampleZTest,
    options = list(zStatistic = c(1.9, 2.6, 3.1), sampleSize = c(35L, 55L, 42L), plotBayesFactorFunction = FALSE),
    cache = cas_m,
    cas_threshold_ms = 0
  )
  testthat::expect_equal(m_abc$stats$hits, 2L)
  testthat::expect_equal(m_abc$stats$misses_persisted, 1L)
})

# =============================================================================
# LAYER 3: Empty-Dataset, D11 `_end` Encoded Dataset, QML Envelopes & Edge Cases
# =============================================================================

testthat::test_that("Layer 3: Empty-dataset worker dispatch, open D11 dataset, and QML envelopes work cleanly", {
  # 3a. Orchestrator work envelope with empty dataset_ids (no view_refs / dataset_paths)
  work_empty <- list(
    work_id = "w-empty-bff",
    payload = list(
      module   = "jaspBFFNg",
      analysis = "bffOneSampleTTest",
      options  = list(
        tStatistic                            = 2.5,
        sampleSize                            = 50L,
        alternativeHypothesis                 = "equal",
        priorDispersionR                      = 1.0,
        bayesFactorType                       = "BF10",
        bayesFactorWithPriorMode              = TRUE,
        bayesFactorWithPriorModeValue         = 0.5,
        plotBayesFactorFunction               = TRUE,
        plotBayesFactorFunctionAdditionalInfo = TRUE
      )
    )
  )
  wk_res <- jaspNg::execute_work_item(
    work_empty,
    modules   = list(jaspBFFNg = jaspBFFNg::MODULE),
    use_cache = FALSE
  )
  testthat::expect_identical(wk_res$status, "complete")
  jaspNg::expect_valid_document(wk_res$results)
  jaspNg::expect_no_leaked_tokens(wk_res$results, check_ids = TRUE)

  # 3b. Open D11 `_end` encoded dataset with spaces, punctuation, and Unicode:
  #     (i) scalar options work seamlessly when an encoded dataset is open
  df_d11 <- data.frame(
    "Z Stat (\u03b1) [1]" = c(2.0, 2.5, 1.8),
    "Sample Size #1"      = c(40L, 50L, 45L),
    "Group Flag"          = factor(c("0", "1", "0")),
    check.names           = FALSE
  )
  r_scalar_open <- .bff_run_and_record(
    jaspBFFNg::bffOneSampleZTest,
    data    = df_d11,
    encoded = TRUE,
    options = list(zStatistic = 2.5, sampleSize = 50L, bayesFactorType = "BF10"),
    expect_legend = TRUE
  )
  testthat::expect_length(r_scalar_open$table("summaryTable")$rows, 1L)

  #     (ii) worker dispatch with a real D11 `_end` encoded `view_refs` manifest open
  d11_dir <- tempfile("bff-d11-")
  on.exit(unlink(d11_dir, recursive = TRUE, force = TRUE), add = TRUE)
  enc <- jaspNg::jasp_make_encoded_dataset(df_d11, d11_dir, dataset_id = "ds-d11")
  work_open_d11 <- list(
    work_id   = "w-open-d11-bff",
    view_refs = list(list(dataset_id = "ds-d11", path = enc$manifest_path)),
    payload   = list(
      module   = "jaspBFFNg",
      analysis = "bffOneSampleTTest",
      options  = list(
        tStatistic                            = 2.5,
        sampleSize                            = 50L,
        alternativeHypothesis                 = "equal",
        priorDispersionR                      = 1.0,
        bayesFactorType                       = "BF10",
        plotBayesFactorFunction               = TRUE,
        plotBayesFactorFunctionAdditionalInfo = TRUE
      )
    )
  )
  wk_open_res <- jaspNg::execute_work_item(
    work_open_d11,
    modules   = list(jaspBFFNg = jaspBFFNg::MODULE),
    use_cache = FALSE
  )
  testthat::expect_identical(wk_open_res$status, "complete")
  jaspNg::expect_valid_document(wk_open_res$results)
  jaspNg::expect_no_leaked_tokens(wk_open_res$results, check_ids = TRUE)

  # 3c. QML `{types, value, optionKey}` envelopes + safe formula strings + 1-element list wrappers
  r_env <- .bff_run_and_record(
    jaspBFFNg::bffOneSampleZTest,
    options = list(
      zStatistic                            = list(types = list("formula"), value = "5/2"),
      sampleSize                            = list(optionKey = "sampleSize", value = "50"),
      alternativeHypothesis                 = list("greater"),
      bayesFactorType                       = list(value = "BF10", optionKey = "bayesFactorType"),
      priorDispersionR                      = list(value = "sqrt(1)", types = list("double")),
      bayesFactorWithPriorMode              = list(value = TRUE, types = list("bool")),
      bayesFactorWithPriorModeValue         = "1/2",
      plotBayesFactorFunction               = TRUE,
      plotBayesFactorFunctionAdditionalInfo = TRUE,
      plotWidth                             = 460L,
      plotHeight                            = 360L
    ),
    expect_legend = TRUE
  )
  ref_env <- BFF::z_test_BFF(z_stat = 2.5, n = 50, one_sample = TRUE, alternative = "greater", r = 1)
  testthat::expect_equal(r_env$table("summaryTable")$rows[[1L]]$bf, exp(ref_env$log_bf_h1), tolerance = 1e-11)
  testthat::expect_equal(r_env$table("omegaTable")$rows[[1L]]$priorMode, 0.5, tolerance = 1e-12)

  # 3d. Comma-separated multi-study string input
  r_csv <- .bff_run_and_record(
    jaspBFFNg::bffOneSampleZTest,
    options = list(zStatistic = "2.0, 2.5", sampleSize = "40, 50", bayesFactorType = "LogBF10"),
    expect_legend = TRUE
  )
  ref_csv <- BFF::z_test_BFF(z_stat = c(2.0, 2.5), n = c(40, 50), one_sample = TRUE)
  testthat::expect_equal(r_csv$table("summaryTable")$rows[[1L]]$bf, ref_csv$log_bf_h1, tolerance = 1e-12)
})

testthat::test_that("Layer 3: Not-ready defaults, invalid inputs, and extreme statistics behave cleanly", {
  # Default sampleSize = 0 -> schema-matched empty tables across all 6 analyses
  all_fns <- list(
    jaspBFFNg::bffOneSampleZTest,
    jaspBFFNg::bffIndependentSamplesZTest,
    jaspBFFNg::bffOneSampleTTest,
    jaspBFFNg::bffIndependentSamplesTTest,
    jaspBFFNg::bffANOVA,
    jaspBFFNg::bffChi2
  )
  for (fn in all_fns) {
    r0 <- .bff_run_and_record(fn, options = list(bayesFactorWithPriorMode = TRUE))
    testthat::expect_length(r0$table("summaryTable")$rows, 0L)
    testthat::expect_length(r0$table("omegaTable")$rows, 0L)
  }

  # Invalid inputs produce clean warning callouts without unhandled exceptions
  bad_cases <- list(
    list(fn = jaspBFFNg::bffOneSampleZTest, opts = list(zStatistic = list("$jaspFloat" = "Inf"), sampleSize = 30L)),
    list(fn = jaspBFFNg::bffOneSampleZTest, opts = list(zStatistic = list("$jaspFloat" = "NaN"), sampleSize = 30L)),
    list(fn = jaspBFFNg::bffOneSampleZTest, opts = list(zStatistic = 2.0, sampleSize = 30L, priorDispersionR = 0.5)),
    list(fn = jaspBFFNg::bffOneSampleTTest, opts = list(tStatistic = 2.0, sampleSize = 2L)),
    list(fn = jaspBFFNg::bffIndependentSamplesTTest, opts = list(tStatistic = 2.0, sampleSizeGroup1 = 1L, sampleSizeGroup2 = 2L)),
    list(fn = jaspBFFNg::bffANOVA, opts = list(fStatistic = -1.5, sampleSize = 40L, degreesOfFreedom1 = 2L, degreesOfFreedom2 = 37L)),
    list(fn = jaspBFFNg::bffChi2, opts = list(chi2Statistic = -2.0, sampleSize = 40L, degreesOfFreedom = 2L)),
    list(fn = jaspBFFNg::bffOneSampleZTest, opts = list(zStatistic = c(1.5, 2.0), sampleSize = c(30L, 40L, 50L)))
  )
  for (bc in bad_cases) {
    rb <- .bff_run_and_record(bc$fn, options = bc$opts)
    node_types <- vapply(unclass(rb$document$nodes), function(n) n$type, character(1L))
    testthat::expect_true("callout" %in% node_types)
  }

  # Invalid user prior mode (<= 0) warns on omega while keeping valid summaryTable
  r_bad_u <- .bff_run_and_record(
    jaspBFFNg::bffOneSampleZTest,
    options = list(
      zStatistic                    = 2.0,
      sampleSize                    = 30L,
      bayesFactorWithPriorMode      = TRUE,
      bayesFactorWithPriorModeValue = 0.0
    ),
    expect_legend = TRUE
  )
  testthat::expect_length(r_bad_u$table("summaryTable")$rows, 1L)
  node_types_u <- vapply(unclass(r_bad_u$document$nodes), function(n) n$type, character(1L))
  testthat::expect_true("callout" %in% node_types_u)

  # Extreme statistics (including overflow-prone directional z = -10) remain finite & plottable with 0 warnings
  ext_cases <- list(
    list(fn = jaspBFFNg::bffOneSampleZTest, opts = list(zStatistic = 25.0, sampleSize = 100L, bayesFactorType = "LogBF10")),
    list(fn = jaspBFFNg::bffOneSampleZTest, opts = list(zStatistic = 0.0, sampleSize = 100L, bayesFactorType = "BF01")),
    list(fn = jaspBFFNg::bffOneSampleZTest, opts = list(zStatistic = -10.0, sampleSize = 50L, alternativeHypothesis = "greater", bayesFactorType = "LogBF10")),
    list(fn = jaspBFFNg::bffOneSampleTTest, opts = list(tStatistic = 20.0, sampleSize = 40L, bayesFactorType = "LogBF10")),
    list(fn = jaspBFFNg::bffANOVA, opts = list(fStatistic = 80.0, sampleSize = 120L, degreesOfFreedom1 = 3L, degreesOfFreedom2 = 116L, bayesFactorType = "LogBF10")),
    list(fn = jaspBFFNg::bffChi2, opts = list(chi2Statistic = 200.0, sampleSize = 500L, degreesOfFreedom = 5L, bayesFactorType = "LogBF10"))
  )
  for (ec in ext_cases) {
    re <- .bff_run_and_record(ec$fn, options = ec$opts, expect_legend = TRUE)
    testthat::expect_true(is.finite(re$table("summaryTable")$rows[[1L]]$bf))
  }
})

# =============================================================================
# LAYER 3 (FINAL): Strict Node vega-lite@6.5.0 + vega.parse() Gate + Zero Rplots.pdf
# =============================================================================

testthat::test_that("Layer 3: ALL emitted Vega-Lite v6 plots compile cleanly with 0 errors, 0 warnings, and legends intact", {
  items <- .bff_emitted_plots$items
  testthat::expect_gt(length(items), 10L)

  res <- .bff_compile_vl6_specs(items)
  message(sprintf(
    "[VL6] total=%d unique_checked=%d errs=%d warns=%d legendChecks=%d legendFails=%d",
    res$total, res$checked, res$errs, res$warns, res$legendChecks, res$legendFails
  ))
  testthat::expect_gt(res$checked, 10L)
  testthat::expect_equal(res$errs, 0L, info = paste(res$msgs, collapse = "\n"))
  testthat::expect_equal(res$warns, 0L, info = paste(res$msgs, collapse = "\n"))
  testthat::expect_gt(res$legendChecks, 5L)
  testthat::expect_equal(res$legendFails, 0L, info = paste(res$msgs, collapse = "\n"))

  # Ensure zero Rplots.pdf leaks anywhere
  testthat::expect_false(file.exists("Rplots.pdf"))
  testthat::expect_false(file.exists(file.path(getwd(), "Rplots.pdf")))
})
