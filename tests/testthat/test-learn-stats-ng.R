# 4-Layer Test Suite for `jaspLearnStatsNg` (NEO R NG SDK):
#   Layer 0: jasp_check() static QML/manifest/options/enum validation + forbidden deps/calls
#   Layer 1: Direct numerical parity against stats / extraDistr / HDInterval / metafor /
#            psych / igraph across all 10 analyses
#   Layer 2: jasp_local_disk_cas warm hits when toggling display/plot options
#   Layer 3: Empty-dataset + D11 `_end` encoded dataset + QML `{types, value}` envelopes
#            + expect_valid_document() + expect_no_leaked_tokens(check_ids = TRUE)
#            + strict Node vega-lite@6.5.0 + vega.parse() compile check on ALL emitted plots
#            (0 errors, 0 warnings, legends.length >= 1 on grouped/multi-series plots)

.lst_collect_plots <- function(nodes) {
  out <- list()
  for (n in unclass(nodes)) {
    if (identical(n$type, "plot") && identical(n$kind, "vega_lite")) {
      out[[length(out) + 1L]] <- n
    } else if (identical(n$type, "section") && is.list(n$children)) {
      out <- c(out, .lst_collect_plots(n$children))
    }
  }
  out
}

.lst_find_vl6_node_modules <- function() {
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

.lst_compile_vl6_specs <- function(plot_items) {
  nm_dir <- .lst_find_vl6_node_modules()
  testthat::skip_if(is.null(nm_dir), "Node vega-lite@6.x not found")
  node_bin <- Sys.which("node")
  testthat::skip_if(!nzchar(node_bin), "node binary not found")

  spec_file <- tempfile("lst_vl6_specs_", fileext = ".jsonl")
  on.exit(unlink(spec_file), add = TRUE)
  lines <- vapply(plot_items, function(p) {
    jaspNg::jasp_to_json(list(
      id            = p$id,
      title         = p$title,
      expect_legend = isTRUE(p$expect_legend),
      spec          = p$spec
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
  js_file <- tempfile("lst_vl6_check_", fileext = ".mjs")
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

# Accumulate all emitted plots across Layers 1-3 for strict Node VL6 compilation!
.lst_emitted_plots <- new.env(parent = emptyenv())
.lst_emitted_plots$items <- list()

.lst_spec_uses_color_encoding <- function(obj) {
  if (!is.list(obj)) return(FALSE)
  if (!is.null(obj$encoding) && is.list(obj$encoding) && !is.null(obj$encoding$color)) {
    c_enc <- obj$encoding$color
    # Exclude intentional axis-redundant color encodings that explicitly set legend = NULL (e.g., jg_raincloud)
    if (is.list(c_enc) && !is.null(c_enc$field) && !("legend" %in% names(c_enc) && is.null(c_enc$legend))) {
      return(TRUE)
    }
  }
  for (el in obj) {
    if (is.list(el) && .lst_spec_uses_color_encoding(el)) return(TRUE)
  }
  FALSE
}

.lst_run_and_record <- function(fn, data = NULL, options = list(), expect_legend_ids = character(0), ...) {
  res <- jaspNg::jasp_test_run(fn, data = data, options = options, ...)
  jaspNg::expect_valid_document(res$document)
  jaspNg::expect_no_leaked_tokens(res$document, check_ids = TRUE)
  ps <- .lst_collect_plots(res$document$nodes)
  if (length(ps) > 0L) {
    for (p in ps) {
      has_col <- .lst_spec_uses_color_encoding(p$spec)
      p$expect_legend <- (p$id %in% expect_legend_ids) || isTRUE(has_col)
      .lst_emitted_plots$items[[length(.lst_emitted_plots$items) + 1L]] <- p
    }
  }
  res
}

# =============================================================================
# LAYER 0: Static QML + Manifest + Options + Forbidden Hygiene Gate
# =============================================================================

testthat::test_that("Layer 0: jasp_check passes with 0 warnings, exact 10 analyses, zero forbidden deps", {
  warns <- jaspNg::jasp_check(jaspLearnStatsNg::MODULE, check_qml_options = TRUE)
  testthat::expect_identical(warns, character(0))

  expected_analyses <- c(
    "LSTnormDist",
    "LSTbinomDist",
    "LSTcentralLimitTheorem",
    "LSTstandardError",
    "LSTdescriptives",
    "LSTsampleVariability",
    "pValues",
    "LSTconfidenceIntervals",
    "LSeffectSizes",
    "LSTdecisionTree"
  )
  testthat::expect_setequal(names(jaspLearnStatsNg::MODULE$analyses), expected_analyses)

  # Verify input_mode contracts
  multi_analyses <- c("LSTnormDist", "LSTbinomDist", "LSTdescriptives")
  none_analyses  <- setdiff(expected_analyses, multi_analyses)
  for (nm in multi_analyses) {
    spec <- attr(jaspLearnStatsNg::MODULE$analyses[[nm]], "jasp_analysis")
    testthat::expect_identical(spec$input_mode, "multi", info = nm)
  }
  for (nm in none_analyses) {
    spec <- attr(jaspLearnStatsNg::MODULE$analyses[[nm]], "jasp_analysis")
    testthat::expect_identical(spec$input_mode, "none", info = nm)
  }

  pkg_root <- tryCatch(getNamespaceInfo("jaspLearnStatsNg", "path"), error = function(e) "")
  testthat::expect_true(nzchar(pkg_root) && dir.exists(pkg_root))

  desc_txt <- paste(readLines(file.path(pkg_root, "DESCRIPTION"), warn = FALSE), collapse = "\n")
  ns_txt   <- paste(readLines(file.path(pkg_root, "NAMESPACE"), warn = FALSE), collapse = "\n")
  r_files  <- list.files(file.path(pkg_root, "R"), pattern = "\\.R$", full.names = TRUE)
  r_txt    <- paste(unlist(lapply(r_files, readLines, warn = FALSE)), collapse = "\n")
  all_txt  <- paste(desc_txt, ns_txt, r_txt, sep = "\n")

  forbidden_all <- c(
    "jaspBase", "jaspGraphs\\b", "jaspDistributions", "jaspDescriptives",
    "jaspTTests", "ggforce", "svglite", "gridExtra",
    "jaspResults", "jaspbayes[-_]rs", paste0("\\bJ", "MP\\b"), "vl_t\\("
  )
  for (pat in forbidden_all) {
    testthat::expect_false(
      grepl(pat, all_txt, perl = TRUE),
      info = sprintf("Forbidden pattern '%s' found in package sources", pat)
    )
  }
  # Ensure ggplot2 is never imported or called (note: QML palette enum choice "ggplot2" is a string literal)
  testthat::expect_false(grepl("ggplot2", paste(desc_txt, ns_txt, sep = "\n"), fixed = TRUE))
  testthat::expect_false(grepl("ggplot2::|library\\s*\\(\\s*[\"']?ggplot2|requireNamespace\\s*\\(\\s*[\"']ggplot2", r_txt, perl = TRUE))
})

# =============================================================================
# LAYER 1: Direct Numerical Parity Across All 10 Analyses
# =============================================================================

testthat::test_that("Layer 1 (1/10): LSTnormDist theoretical + MLE + all 6 normality GOF tests + data export", {
  # 0-input theoretical mode across all 4 parametrizations + highlights + output_dataset
  for (param in c("sigma2", "sigma", "tau", "kappa")) {
    r0 <- .lst_run_and_record(
      jaspLearnStatsNg::LSTnormDist,
      data = list(),
      options = list(
        parametrization       = param,
        mu                    = 1.5,
        varValue              = 4.0,
        explanatoryText       = TRUE,
        parsSupportMoments    = TRUE,
        formulas              = TRUE,
        plotPDF               = TRUE,
        plotCDF               = TRUE,
        plotQF                = TRUE,
        min_x                 = -4.0,
        max_x                 = 7.0,
        highlightDensity      = TRUE,
        highlightProbability  = TRUE,
        highlightType         = if (param == "tau") "lower" else if (param == "kappa") "upper" else "minmax",
        min                   = 0.0,
        max                   = 3.0,
        lower_max             = 1.5,
        upper_min             = 2.0,
        newVariableName       = if (param == "sigma2") "sim_norm_out" else "",
        sampleSize            = 40L,
        seed                  = 42L
      )
    )
    testthat::expect_true("plots/pdf" %in% r0$node_ids)
    testthat::expect_true("plots/cdf" %in% r0$node_ids)
    testthat::expect_true("plots/qf"  %in% r0$node_ids)
    if (param == "sigma2") {
      out_df <- r0$output_dataset("simulated_normal_dataset")
      testthat::expect_equal(nrow(out_df), 40L)
      testthat::expect_true("sim_norm_out" %in% names(out_df))
    }
  }

  # Observed variable mode: direct parity against stats::shapiro.test, ks.test, MLE
  set.seed(101)
  x <- stats::rnorm(60, mean = 5.0, sd = 2.0)
  df <- data.frame(score = x)

  r_obs <- .lst_run_and_record(
    jaspLearnStatsNg::LSTnormDist,
    data = list(main = df),
    options = list(
      variable          = "score",
      parametrization   = "sigma2",
      summary           = TRUE,
      moments           = TRUE,
      momentsUpTo       = 3L,
      histogram         = TRUE,
      histogramBins     = 15L,
      ecdf              = TRUE,
      methodMLE         = TRUE,
      outputEstimates   = TRUE,
      biasCorrected     = FALSE,
      outputSE          = TRUE,
      ciInterval        = TRUE,
      ciIntervalInterval = 0.95,
      estPDF            = TRUE,
      qqplot            = TRUE,
      qqPlotCi          = TRUE,
      estCDF            = TRUE,
      ppplot            = TRUE,
      ppPlotCi          = TRUE,
      kolmogorovSmirnov = TRUE,
      cramerVonMisses   = TRUE,
      andersonDarling   = TRUE,
      lillienfors       = TRUE,
      shapiroWilk       = TRUE,
      shapiroFrancia    = TRUE,
      newVariableName   = "sim_col",
      sampleSize        = 60L,
      seed              = 7L
    )
  )

  # Descriptives parity
  desc_row <- r_obs$table("descriptives_summary")$rows[[1L]]
  testthat::expect_equal(desc_row$sampleSize, 60L)
  testthat::expect_equal(desc_row$mean, mean(x), tolerance = 1e-12)
  testthat::expect_equal(desc_row$var, stats::var(x), tolerance = 1e-12)
  testthat::expect_equal(desc_row$sd, stats::sd(x), tolerance = 1e-12)
  testthat::expect_equal(desc_row$median, stats::median(x), tolerance = 1e-12)

  # Moments parity
  m_rows <- r_obs$table("observed_moments")$rows
  testthat::expect_equal(length(m_rows), 3L)
  testthat::expect_equal(m_rows[[2L]]$raw, mean(x^2), tolerance = 1e-12)
  testthat::expect_equal(m_rows[[2L]]$central, mean((x - mean(x))^2), tolerance = 1e-12)

  # MLE parity (uncorrected sigma2 = var * (n-1)/n)
  mle_rows <- r_obs$table("estimated_parameters")$rows
  sigma2_mle <- stats::var(x) * 59 / 60
  testthat::expect_equal(mle_rows[[1L]]$estimate, mean(x), tolerance = 1e-12)
  testthat::expect_equal(mle_rows[[2L]]$estimate, sigma2_mle, tolerance = 1e-12)

  # Fit tests parity vs stats::shapiro.test & stats::ks.test
  fit_rows <- r_obs$table("fit_statistics")$rows
  by_test <- stats::setNames(fit_rows, vapply(fit_rows, function(r) r$test, character(1L)))
  sw_ref <- stats::shapiro.test(x)
  ks_ref <- suppressWarnings(stats::ks.test(x, "pnorm", mean = mean(x), sd = sqrt(sigma2_mle)))
  testthat::expect_equal(by_test[["Shapiro-Wilk"]]$statistic, unname(sw_ref$statistic), tolerance = 1e-10)
  testthat::expect_equal(by_test[["Shapiro-Wilk"]]$pvalue,    unname(sw_ref$p.value),   tolerance = 1e-10)
  testthat::expect_equal(by_test[["Kolmogorov-Smirnov"]]$statistic, unname(ks_ref$statistic), tolerance = 1e-10)
  testthat::expect_equal(by_test[["Kolmogorov-Smirnov"]]$pvalue,    unname(ks_ref$p.value),   tolerance = 1e-10)
  testthat::expect_true(is.finite(by_test[["Anderson-Darling"]]$pvalue))
  testthat::expect_true(is.finite(by_test[["Lilliefors"]]$pvalue))
  testthat::expect_true(is.finite(by_test[["Shapiro-Francia"]]$pvalue))

  # Output column into active dataset
  col_out <- r_obs$output_column("simulated_normal")
  testthat::expect_equal(length(col_out), 60L)

  # Bias-corrected MLE check
  r_bc <- .lst_run_and_record(
    jaspLearnStatsNg::LSTnormDist,
    data = list(main = df),
    options = list(variable = "score", methodMLE = TRUE, biasCorrected = TRUE, parametrization = "sigma2")
  )
  testthat::expect_equal(r_bc$table("estimated_parameters")$rows[[2L]]$estimate, stats::var(x), tolerance = 1e-12)
})

testthat::test_that("Layer 1 (2/10): LSTbinomDist theoretical + MLE + chi-square GOF + plots", {
  r0 <- .lst_run_and_record(
    jaspLearnStatsNg::LSTbinomDist,
    data = list(),
    options = list(
      prob                 = 0.35,
      size                 = 12L,
      explanatoryText      = TRUE,
      parsSupportMoments   = TRUE,
      formulas             = TRUE,
      plotPMF              = TRUE,
      plotCMF              = TRUE,
      min_x                = 0,
      max_x                = 12,
      highlightDensity     = TRUE,
      highlightProbability = TRUE,
      min                  = 2L,
      max                  = 6L,
      newVariableName      = "sim_binom",
      sampleSize           = 35L,
      seed                 = 11L
    )
  )
  testthat::expect_true(all(c("plots/pmf", "plots/cmf") %in% r0$node_ids))
  testthat::expect_equal(nrow(r0$output_dataset("simulated_binomial_dataset")), 35L)

  # Observed integer counts parity
  set.seed(202)
  k_obs <- stats::rbinom(80, size = 10L, prob = 0.4)
  df_b <- data.frame(successes = k_obs)
  r_b <- .lst_run_and_record(
    jaspLearnStatsNg::LSTbinomDist,
    data = list(main = df_b),
    options = list(
      size               = 10L,
      prob               = 0.5,
      variable           = "successes",
      summary            = TRUE,
      moments            = TRUE,
      histogram          = TRUE,
      ecdf               = TRUE,
      methodMLE          = TRUE,
      outputEstimates    = TRUE,
      outputSE           = TRUE,
      ciInterval         = TRUE,
      ciIntervalInterval = 0.95,
      estPMF             = TRUE,
      qqplot             = TRUE,
      estCDF             = TRUE,
      ppplot             = TRUE,
      chiSquare          = TRUE
    )
  )
  p_hat_ref <- sum(k_obs) / (80 * 10)
  se_ref <- sqrt(p_hat_ref * (1 - p_hat_ref) / (80 * 10))
  mle_r <- r_b$table("estimated_parameters")$rows[[1L]]
  testthat::expect_equal(mle_r$estimate, p_hat_ref, tolerance = 1e-12)
  testthat::expect_equal(mle_r$se, se_ref, tolerance = 1e-12)

  # Direct chi-square parity against stats::chisq.test
  tab <- table(k_obs)
  probs <- stats::dbinom(as.integer(names(tab)), size = 10L, prob = p_hat_ref)
  csq_ref <- suppressWarnings(stats::chisq.test(as.numeric(tab), p = probs / sum(probs)))
  fit_r <- r_b$table("fit_statistics")$rows[[1L]]
  testthat::expect_equal(fit_r$statistic, unname(csq_ref$statistic), tolerance = 1e-10)
  testthat::expect_equal(fit_r$pvalue,    unname(csq_ref$p.value),   tolerance = 1e-10)
})

testthat::test_that("Layer 1 (3/10 & 4/10): LSTcentralLimitTheorem & LSTstandardError parity across distributions", {
  for (dist in c("normal", "uniform", "skewed")) {
    r_clt <- .lst_run_and_record(
      jaspLearnStatsNg::LSTcentralLimitTheorem,
      options = list(
        cltParentDistribution  = dist,
        cltMean                = 10.0,
        cltStdDev              = 2.5,
        cltRange               = 6.0,
        cltSkewDirection       = "right",
        cltSkewIntensity       = "medium",
        cltSampleSize          = 25L,
        cltSampleAmount        = 60L,
        cltSampleSeed          = 9L,
        cltSampleShowType      = if (dist == "uniform") "last" else if (dist == "skewed") "range" else "first",
        cltFirstOrLastSamples  = 4L,
        cltFromSample          = 2L,
        cltToSample            = 5L,
        parentShow             = TRUE,
        parentExplain          = TRUE,
        samplesShow            = TRUE,
        samplesShowRugs        = TRUE,
        samplesExplain         = TRUE,
        samplingDistShow       = TRUE,
        samplingDistShowNormal = TRUE,
        samplingDistShowRugs   = TRUE,
        samplingDistExplain    = TRUE,
        cltColorPalette        = if (dist == "uniform") "colorblind3" else "colorblind",
        cltBinWidthType        = if (dist == "skewed") "fd" else "sturges"
      )
    )
    row <- r_clt$table("sampling_summary")$rows[[1L]]
    exp_sd <- if (dist == "uniform") 6.0 / sqrt(12.0) else 2.5
    testthat::expect_equal(row$parentSd, exp_sd, tolerance = 1e-12)
    testthat::expect_equal(row$theoreticalSe, exp_sd / sqrt(25), tolerance = 1e-12)
    testthat::expect_true(is.finite(row$meanOfMeans))
    testthat::expect_true(is.finite(row$observedSe) && row$observedSe > 0)
  }

  r_se <- .lst_run_and_record(
    jaspLearnStatsNg::LSTstandardError,
    options = list(
      cltParentDistribution  = "normal",
      cltMean                = 5.0,
      cltStdDev              = 3.0,
      cltSampleSize          = 36L,
      cltSampleAmount        = 80L,
      cltSampleSeed          = 4L,
      cltFirstOrLastSamples  = 4L,
      parentShow             = TRUE,
      samplesShow            = TRUE,
      samplingDistShow       = TRUE,
      samplingDistShowNormal = TRUE
    )
  )
  se_row <- r_se$table("sampling_summary")$rows[[1L]]
  testthat::expect_equal(se_row$theoreticalSe, 3.0 / 6.0, tolerance = 1e-12)
})

testthat::test_that("Layer 1 (5/10): LSTdescriptives sequence, random, and spread/CT modes", {
  seq_vals <- c(2, 4, 4, 4, 5, 5, 7, 9)
  for (st in c("none", "LSdescMean", "LSdescMedian", "LSdescMode", "LSdescMMM", "LSdescRange", "LSdescQR", "LSdescSD")) {
    r_d <- .lst_run_and_record(
      jaspLearnStatsNg::LSTdescriptives,
      data = list(),
      options = list(
        lstDescDataType          = "dataSequence",
        lstDescDataSequenceInput = paste(seq_vals, collapse = ", "),
        LSdescStatistics         = st,
        LSdescExplanation        = (st != "none"),
        LSdescHistBar            = TRUE,
        LSdescHistCountOrDens    = if (st == "LSdescSD") "LSdescHistDens" else "LSdescHistCount",
        LSdescDotPlot            = TRUE,
        descColorPalette         = "colorblind"
      )
    )
    row <- r_d$table("descriptives_summary")$rows[[1L]]
    qs2 <- unname(stats::quantile(seq_vals, probs = c(0.25, 0.75), type = 2))
    testthat::expect_equal(row$n, 8L)
    testthat::expect_equal(row$mean, mean(seq_vals), tolerance = 1e-12)
    testthat::expect_equal(row$median, stats::median(seq_vals), tolerance = 1e-12)
    testthat::expect_equal(row$sd, stats::sd(seq_vals), tolerance = 1e-12)
    testthat::expect_equal(row$q1, qs2[1L], tolerance = 1e-12)
    testthat::expect_equal(row$q3, qs2[2L], tolerance = 1e-12)
    testthat::expect_equal(row$iqr, qs2[2L] - qs2[1L], tolerance = 1e-12)
    testthat::expect_equal(row$range, max(seq_vals) - min(seq_vals), tolerance = 1e-12)
    testthat::expect_identical(row$mode, "4")
  }

  # Random distributions (discrete + continuous)
  r_rand <- .lst_run_and_record(
    jaspLearnStatsNg::LSTdescriptives,
    data = list(),
    options = list(
      lstDescDataType                = "dataRandom",
      lstDescSampleN                 = 80L,
      lstDescSampleSeed              = 77L,
      lstDescSampleDistType          = "lstSampleDistCont",
      LSdescContinuousDistributions  = "skewedNormal",
      LSdescStatistics               = "LSdescMMM",
      LSdescHistBar                  = TRUE,
      LSdescHistCountOrDens          = "LSdescHistDens",
      LSdescDotPlot                  = TRUE
    )
  )
  testthat::expect_equal(r_rand$table("descriptives_summary")$rows[[1L]]$n, 80L)

  # Zero-variance guard for LSdescSD
  r_zv <- .lst_run_and_record(
    jaspLearnStatsNg::LSTdescriptives,
    data = list(),
    options = list(
      lstDescDataType          = "dataSequence",
      lstDescDataSequenceInput = "5, 5, 5, 5",
      LSdescStatistics         = "LSdescSD",
      LSdescHistBar            = TRUE,
      LSdescDotPlot            = TRUE
    )
  )
  testthat::expect_true("zero_variance" %in% r_zv$node_ids)
})

testthat::test_that("Layer 1 (6/10): LSTsampleVariability infinite, finite, binomial, and guard", {
  # Infinite binomial
  r_inf <- .lst_run_and_record(
    jaspLearnStatsNg::LSTsampleVariability,
    options = list(
      svParentSizeType      = "svParentInfinite",
      cltParentDistribution = "binomial",
      binomProb             = 0.3,
      cltSampleSize         = 20L,
      cltSampleAmount       = 8L,
      svFirstOrLastSamples  = 4L,
      cltSampleSeed         = 3L
    )
  )
  testthat::expect_equal(r_inf$table("variability_summary")$rows[[1L]]$parentSd, sqrt(0.3 * 0.7), tolerance = 1e-12)

  # Finite normal + finite binomial
  for (dist in c("normal", "binomial")) {
    r_fin <- .lst_run_and_record(
      jaspLearnStatsNg::LSTsampleVariability,
      options = list(
        svParentSizeType      = "svParentFinite",
        svParentSize          = 60L,
        cltParentDistribution = dist,
        cltSampleSize         = 10L,
        cltSampleAmount       = 4L,
        svFirstOrLastSamples  = 4L,
        cltSampleSeed         = 5L
      )
    )
    testthat::expect_true(all(c("plots/parent_distribution", "plots/samples") %in% r_fin$node_ids))
  }

  # Population too small guard
  r_small <- .lst_run_and_record(
    jaspLearnStatsNg::LSTsampleVariability,
    options = list(
      svParentSizeType = "svParentFinite",
      svParentSize     = 20L,
      cltSampleSize    = 10L,
      cltSampleAmount  = 5L
    )
  )
  testthat::expect_true("population_too_small" %in% r_small$node_ids)
})

testthat::test_that("Layer 1 (7/10): pValues theoretical + null & alternative simulations match stats", {
  # Normal two-sided + PercentField alpha = 5 -> 0.05
  r_z <- .lst_run_and_record(
    jaspLearnStatsNg::pValues,
    options = list(
      distribution                                         = "normal",
      alpha                                                = 5,
      alternative                                          = "twoSided",
      plotTheoretical                                      = TRUE,
      plotTheoreticalCriticalRegion                        = TRUE,
      plotTheoreticalStatistic                             = TRUE,
      testStatisticSpecificationType                       = "testStatistic",
      plotTheoreticalTestStatistic                         = 2.1,
      nullHypothesisStudiesToSimulate                      = 200L,
      nullHypothesisPlotTestStatistics                     = TRUE,
      nullHypothesisPlotTestStatisticsOverlayTheoretical   = TRUE,
      nullHypothesisPlotPValues                            = TRUE,
      nullHypothesisPlotPValuesOverlayUniform              = TRUE,
      nullHypothesisPlotCriticalRegion                     = TRUE,
      nullHypothesisFrequencyTable                         = TRUE,
      normalMean                                           = 2.0,
      alternativeHypothesisStudiesToSimulate               = 200L,
      alternativeHypothesisPlotTestStatistics              = TRUE,
      alternativeHypothesisPlotTestStatisticsOverlayNull   = TRUE,
      alternativeHypothesisPlotTestStatisticsOverlayAlternative = TRUE,
      alternativeHypothesisPlotPValues                     = TRUE,
      alternativeHypothesisPlotCriticalRegion              = TRUE,
      alternativeHypothesisFrequencyTable                  = TRUE,
      introText                                            = TRUE,
      seed                                                 = 13L
    )
  )
  th <- r_z$table("theoretical_summary")$rows[[1L]]
  testthat::expect_equal(th$alpha, 0.05, tolerance = 1e-12)
  testthat::expect_equal(th$critLower, stats::qnorm(0.025), tolerance = 1e-12)
  testthat::expect_equal(th$critUpper, stats::qnorm(0.975), tolerance = 1e-12)
  testthat::expect_equal(th$pvalue, 2 * stats::pnorm(-2.1), tolerance = 1e-12)
  testthat::expect_identical(th$decision, "Reject H0")

  nf <- r_z$table("null_frequency_table")$rows
  testthat::expect_equal(nf[[1L]]$count + nf[[2L]]$count, 200L)
  testthat::expect_equal(nf[[3L]]$count, 200L)

  # t-distribution + pValue specification mode + greater alternative
  r_t <- .lst_run_and_record(
    jaspLearnStatsNg::pValues,
    options = list(
      distribution                   = "tDistribution",
      tDf                            = 15,
      alpha                          = 0.05,
      alternative                    = "greater",
      plotTheoretical                = TRUE,
      plotTheoreticalCriticalRegion  = TRUE,
      plotTheoreticalStatistic       = TRUE,
      testStatisticSpecificationType = "pValue",
      plotTheoreticalPValue          = 0.025
    )
  )
  th_t <- r_t$table("theoretical_summary")$rows[[1L]]
  testthat::expect_equal(th_t$statistic, stats::qt(0.025, df = 15, lower.tail = FALSE), tolerance = 1e-10)
  testthat::expect_equal(th_t$critUpper, stats::qt(0.05,  df = 15, lower.tail = FALSE), tolerance = 1e-10)
})

testthat::test_that("Layer 1 (8/10): LSTconfidenceIntervals matches stats::t.test + HDInterval::hdi", {
  r_ci <- .lst_run_and_record(
    jaspLearnStatsNg::LSTconfidenceIntervals,
    options = list(
      mu                         = 2.0,
      sigma                      = 1.5,
      n                          = 15L,
      confidenceIntervalInterval = 0.95,
      nReps                      = 40L,
      dataPlotShowN              = 10L,
      treePlot                   = TRUE,
      tableTreePlot              = TRUE,
      fixAxisTreePlot            = TRUE,
      fixAxisLower               = -1.0,
      fixAxisUpper               = 5.0,
      dataPlot                   = TRUE,
      ciSampleShowType           = "first",
      ciFirstOrLastSamples       = 4L,
      convergencePlot            = TRUE,
      convergenceZoomIn          = TRUE,
      convergenceZoomMargin      = 0.2,
      setSeed                    = TRUE,
      seed                       = 42L
    )
  )

  # Reproduce exact sample #1 with seed 42 and compare against stats::t.test
  x1 <- jaspNg::jasp_with_optional_seed(TRUE, 42L, stats::rnorm(15L, mean = 2.0, sd = 1.5))
  tt1 <- stats::t.test(x1, conf.level = 0.95)
  t_rows <- r_ci$table("tree_table")$rows
  testthat::expect_equal(length(t_rows), 10L)
  testthat::expect_equal(t_rows[[1L]]$mean, mean(x1), tolerance = 1e-12)
  testthat::expect_equal(t_rows[[1L]]$lower, tt1$conf.int[1L], tolerance = 1e-12)
  testthat::expect_equal(t_rows[[1L]]$upper, tt1$conf.int[2L], tolerance = 1e-12)

  # Verify HDInterval::hdi convergence band values in emitted plot spec
  conv_plot <- r_ci$plot("plots/convergence_plot")
  band_vals <- conv_plot$spec$layer[[1L]]$data$values
  res_row <- r_ci$table("results_table")$rows[[1L]]
  cov_tot <- res_row$coverage
  hdi_ref <- HDInterval::hdi(stats::qbeta, credMass = 0.95, shape1 = cov_tot + 1, shape2 = (40 - cov_tot) + 1)
  if (is.data.frame(band_vals)) {
    last_lo <- band_vals$hpd_lo[nrow(band_vals)]
    last_hi <- band_vals$hpd_hi[nrow(band_vals)]
  } else {
    last_pt <- band_vals[[length(band_vals)]]
    last_lo <- last_pt$hpd_lo
    last_hi <- last_pt$hpd_hi
  }
  testthat::expect_equal(last_lo, unname(hdi_ref[1L]), tolerance = 1e-10)
  testthat::expect_equal(last_hi, unname(hdi_ref[2L]), tolerance = 1e-10)
})

testthat::test_that("Layer 1 (9/10): LSeffectSizes delta/rho/phi parity vs psych, extraDistr, metafor", {
  # 1. Cohen's delta
  r_d <- .lst_run_and_record(
    jaspLearnStatsNg::LSeffectSizes,
    options = list(
      effectSize                    = "delta",
      effectSizeValueDelta          = 0.8,
      muC                           = 0.0,
      sigma                         = 1.0,
      simulateData                  = TRUE,
      simulateDataN                 = 50L,
      deltaCohensU3                 = TRUE,
      deltaOverlap                  = TRUE,
      deltaProbabilityOfSuperiority = TRUE,
      deltaNumberNeededToTreat      = TRUE,
      eventRate                     = 20,
      plotCombine                   = FALSE,
      plotDeltaRaincloud            = TRUE,
      explanatoryTexts              = TRUE,
      setSeed                       = TRUE,
      seed                          = 17L
    )
  )
  d_rows <- r_d$table("statistics_summary")$rows
  testthat::expect_equal(d_rows[[1L]]$population, 0.8, tolerance = 1e-12)
  testthat::expect_equal(d_rows[[2L]]$population, stats::pnorm(0.8), tolerance = 1e-12)
  testthat::expect_equal(d_rows[[3L]]$population, 2 * stats::pnorm(-0.4), tolerance = 1e-12)
  testthat::expect_equal(d_rows[[4L]]$population, stats::pnorm(0.8 / sqrt(2)), tolerance = 1e-12)
  testthat::expect_equal(d_rows[[5L]]$population, 1 / (stats::pnorm(0.8 + stats::qnorm(0.2)) - 0.2), tolerance = 1e-12)

  # Direct psych::t2d + psych::d.ci parity
  ref_d <- jaspNg::jasp_with_optional_seed(TRUE, 17L, {
    xc <- stats::rnorm(50, 0, 1)
    xe <- stats::rnorm(50, 0.8, 1)
    grp <- factor(c(rep("Control", 50), rep("Experimental", 50)))
    tt <- stats::t.test(c(xc, xe) ~ grp)
    d0 <- psych::t2d(unname(tt$statistic), n1 = 50, n2 = 50)
    suppressWarnings(psych::d.ci(-d0, n1 = 50, n2 = 50))
  })
  testthat::expect_equal(d_rows[[1L]]$simulation, unname(ref_d[1L, 2L]), tolerance = 1e-10)
  testthat::expect_equal(d_rows[[1L]]$lower,      unname(ref_d[1L, 1L]), tolerance = 1e-10)
  testthat::expect_equal(d_rows[[1L]]$upper,      unname(ref_d[1L, 3L]), tolerance = 1e-10)

  # Combined delta plot + inputPopulation reparameterization
  r_dc <- .lst_run_and_record(
    jaspLearnStatsNg::LSeffectSizes,
    options = list(
      effectSize      = "delta",
      inputPopulation = TRUE,
      muC             = 10.0,
      muE             = 12.0,
      sigma           = 4.0,
      simulateData    = TRUE,
      simulateDataN   = 40L,
      plotCombine     = TRUE,
      setSeed         = TRUE,
      seed            = 17L
    )
  )
  testthat::expect_equal(r_dc$table("statistics_summary")$rows[[1L]]$population, 0.5, tolerance = 1e-12)

  # 2. Pearson's rho (extraDistr::rbvnorm + stats::cor.test + plotCombine)
  r_rho <- .lst_run_and_record(
    jaspLearnStatsNg::LSeffectSizes,
    options = list(
      effectSize          = "rho",
      effectSizeValueRho  = 0.6,
      mu1                 = 1.0,
      mu2                 = -1.0,
      sigma1              = 2.0,
      sigma2              = 3.0,
      simulateData        = TRUE,
      simulateDataN       = 60L,
      rhoSharedVariance   = TRUE,
      plotRhoRegression   = TRUE,
      plotCombine         = TRUE,
      explanatoryTexts    = TRUE,
      setSeed             = TRUE,
      seed                = 23L
    )
  )
  ref_rho <- jaspNg::jasp_with_optional_seed(TRUE, 23L, {
    m <- extraDistr::rbvnorm(60L, mean1 = 1.0, mean2 = -1.0, sd1 = 2.0, sd2 = 3.0, cor = 0.6)
    stats::cor.test(m[, 1L], m[, 2L])
  })
  rho_rows <- r_rho$table("statistics_summary")$rows
  testthat::expect_equal(rho_rows[[1L]]$population, 0.6, tolerance = 1e-12)
  testthat::expect_equal(rho_rows[[1L]]$simulation, unname(ref_rho$estimate), tolerance = 1e-12)
  testthat::expect_equal(rho_rows[[1L]]$lower, ref_rho$conf.int[1L], tolerance = 1e-12)
  testthat::expect_equal(rho_rows[[2L]]$population, 0.36, tolerance = 1e-12)

  # 3. Contingency coefficient phi (psych::phi + metafor::escalc)
  r_phi <- .lst_run_and_record(
    jaspLearnStatsNg::LSeffectSizes,
    options = list(
      effectSize         = "phi",
      effectSizeValuePhi = 0.4,
      pX                 = 0.5,
      pY                 = 0.5,
      simulateData       = TRUE,
      simulateDataN      = 120L,
      phiOR              = TRUE,
      phiRR              = TRUE,
      phiRD              = TRUE,
      plotPhiMosaic      = TRUE,
      plotPhiProportions = TRUE,
      plotCombine        = FALSE,
      explanatoryTexts   = TRUE,
      setSeed            = TRUE,
      seed               = 31L
    )
  )
  # Reproduce exact simulated counts and verify metafor::escalc & psych::phi parity
  freqs_ref <- c(A = 0.35, B = 0.15, C = 0.15, D = 0.35)
  cnts_ref <- jaspNg::jasp_with_optional_seed(TRUE, 31L, {
    d <- sample(c("A", "B", "C", "D"), size = 120L, replace = TRUE, prob = freqs_ref)
    as.numeric(table(factor(d, levels = c("A", "B", "C", "D"))))
  })
  or_ref <- metafor::escalc(measure = "OR", ai = cnts_ref[1L], bi = cnts_ref[2L], ci = cnts_ref[3L], di = cnts_ref[4L])
  rr_ref <- metafor::escalc(measure = "RR", ai = cnts_ref[1L], bi = cnts_ref[2L], ci = cnts_ref[3L], di = cnts_ref[4L])
  rd_ref <- metafor::escalc(measure = "RD", ai = cnts_ref[1L], bi = cnts_ref[2L], ci = cnts_ref[3L], di = cnts_ref[4L])
  phi_ref <- psych::phi(rbind(cnts_ref[1:2], cnts_ref[3:4]), digits = 8L)

  phi_rows <- r_phi$table("statistics_summary")$rows
  by_var <- stats::setNames(phi_rows, vapply(phi_rows, function(r) r$variable, character(1L)))
  testthat::expect_equal(by_var[["Phi coefficient"]]$simulation, as.numeric(phi_ref), tolerance = 1e-10)
  testthat::expect_equal(by_var[["Odds ratio"]]$simulation,      exp(as.numeric(or_ref$yi[1L])), tolerance = 1e-10)
  testthat::expect_equal(by_var[["Risk ratio"]]$simulation,      exp(as.numeric(rr_ref$yi[1L])), tolerance = 1e-10)
  testthat::expect_equal(by_var[["Risk difference"]]$simulation, as.numeric(rd_ref$yi[1L]), tolerance = 1e-10)

  # Fourfold + combined plot + invalid phi guard
  r_phi_c <- .lst_run_and_record(
    jaspLearnStatsNg::LSeffectSizes,
    options = list(
      effectSize = "phi", effectSizeValuePhi = 0.4, pX = 0.5, pY = 0.5,
      simulateData = TRUE, simulateDataN = 80L, plotCombine = TRUE, plotPhiMosaic = FALSE,
      setSeed = TRUE, seed = 31L
    )
  )
  testthat::expect_true("plots/phi_combined" %in% r_phi_c$node_ids)

  r_phi_bad <- .lst_run_and_record(
    jaspLearnStatsNg::LSeffectSizes,
    options = list(effectSize = "phi", effectSizeValuePhi = 0.95, pX = 0.1, pY = 0.9)
  )
  testthat::expect_true("invalid_phi" %in% r_phi_bad$node_ids)
})

testthat::test_that("Layer 1 (10/10): LSTdecisionTree igraph path resolution across parametric & non-parametric paths", {
  # Default: 1 continuous outcome, 1 categorical predictor, 2 categories, different entities, parametric
  r_def <- .lst_run_and_record(
    jaspLearnStatsNg::LSTdecisionTree,
    options = list(displayFullTree = TRUE),
    expect_legend_ids = "plots/decision_tree"
  )
  testthat::expect_identical(
    r_def$table("decision_summary")$rows[[1L]]$recommended,
    "Independent t-test or Point-biserial correlation"
  )

  # Same path, non-parametric
  r_np <- .lst_run_and_record(
    jaspLearnStatsNg::LSTdecisionTree,
    options = list(parametricTest = "nonparametric", displayFullTree = FALSE)
  )
  testthat::expect_identical(
    r_np$table("decision_summary")$rows[[1L]]$recommended,
    "Bootstrapped t-test or Mann-Whitney Test"
  )

  # Dependent t-test via boolean RadioButton `repCatPredictor = TRUE`
  r_dep <- .lst_run_and_record(
    jaspLearnStatsNg::LSTdecisionTree,
    options = list(repCatPredictor = TRUE, displayFullTree = FALSE)
  )
  testthat::expect_identical(
    r_dep$table("decision_summary")$rows[[1L]]$recommended,
    "Dependent t-test"
  )

  # Spot-check multiple distinct igraph branches
  branch_cases <- list(
    list(
      opts = list(nOutcomeVariables = "nOutcomeOne", typeOutcomeVariables = "typeOutcomeCont",
                  nPredictor = "onePredictor", typePredictor = "typePredictorCont", parametricTest = "parametric"),
      exp  = "Pearson correlation or regression"
    ),
    list(
      opts = list(nOutcomeVariables = "nOutcomeOne", typeOutcomeVariables = "typeOutcomeCont",
                  nPredictor = "twoPlusPredictors", typePredictor = "typePredictorCat",
                  repCatPredictor = "mixedRepCatPredictor", parametricTest = "nonparametric"),
      exp  = "Robust factorial mixed ANOVA"
    ),
    list(
      opts = list(nOutcomeVariables = "nOutcomeOne", typeOutcomeVariables = "typeOutcomeCat",
                  nPredictor = "onePredictor", typePredictor = "typePredictorCat",
                  repCatPredictor = "noRepCatPredictor", parametricTest = "parametric"),
      exp  = "Pearson chi-square or likelihood ratio"
    ),
    list(
      opts = list(nOutcomeVariables = "nOutcomeMany", typeOutcomeVariables = "typeOutcomeCont",
                  nPredictor = "twoPlusPredictors", typePredictor = "typePredictorBoth",
                  parametricTest = "parametric"),
      exp  = "MANCOVA"
    )
  )
  for (bc in branch_cases) {
    rr <- .lst_run_and_record(
      jaspLearnStatsNg::LSTdecisionTree,
      options = c(bc$opts, list(displayFullTree = FALSE))
    )
    testthat::expect_identical(rr$table("decision_summary")$rows[[1L]]$recommended, bc$exp)
  }

  # Impossible combination guard (2+ outcomes + categorical outcome)
  r_bad <- .lst_run_and_record(
    jaspLearnStatsNg::LSTdecisionTree,
    options = list(nOutcomeVariables = "nOutcomeMany", typeOutcomeVariables = "typeOutcomeCat")
  )
  testthat::expect_true("no_match" %in% r_bad$node_ids)
})

# =============================================================================
# LAYER 2: Step DAG & Local Disk CAS Warm Hits on Display/Plot Toggles
# =============================================================================

testthat::test_that("Layer 2: jasp_local_disk_cas hits on display/plot toggles across analyses", {
  cas_dir <- tempfile("lst-cas-")
  on.exit(unlink(cas_dir, recursive = TRUE, force = TRUE), add = TRUE)
  cas <- jaspNg::jasp_local_disk_cas(cas_dir)

  # 1. LSTcentralLimitTheorem: toggling display/plot options reuses cached simulation step
  r1 <- jaspNg::jasp_test_run(
    jaspLearnStatsNg::LSTcentralLimitTheorem,
    options = list(cltSampleSize = 20L, cltSampleAmount = 50L, cltSampleSeed = 42L,
                   parentShow = TRUE, samplesShow = FALSE, samplingDistShow = TRUE),
    cache = cas, cas_threshold_ms = 0
  )
  r2 <- jaspNg::jasp_test_run(
    jaspLearnStatsNg::LSTcentralLimitTheorem,
    options = list(cltSampleSize = 20L, cltSampleAmount = 50L, cltSampleSeed = 42L,
                   parentShow = FALSE, samplesShow = TRUE, samplingDistShow = TRUE,
                   samplingDistShowNormal = FALSE, cltColorPalette = "viridis"),
    cache = cas, cas_threshold_ms = 0
  )
  testthat::expect_gte(r2$stats$hits, 1L)

  # 2. LSTconfidenceIntervals: toggling plot/table options reuses cached CI simulation
  c1 <- jaspNg::jasp_test_run(
    jaspLearnStatsNg::LSTconfidenceIntervals,
    options = list(n = 12L, nReps = 30L, setSeed = TRUE, seed = 7L,
                   treePlot = TRUE, tableTreePlot = FALSE, convergencePlot = FALSE),
    cache = cas, cas_threshold_ms = 0
  )
  c2 <- jaspNg::jasp_test_run(
    jaspLearnStatsNg::LSTconfidenceIntervals,
    options = list(n = 12L, nReps = 30L, setSeed = TRUE, seed = 7L,
                   treePlot = TRUE, tableTreePlot = TRUE, convergencePlot = TRUE, dataPlotShowN = 8L),
    cache = cas, cas_threshold_ms = 0
  )
  testthat::expect_gte(c2$stats$hits, 1L)

  # 3. LSeffectSizes: toggling additional statistics / plotCombine reuses cached delta simulation
  e1 <- jaspNg::jasp_test_run(
    jaspLearnStatsNg::LSeffectSizes,
    options = list(effectSize = "delta", effectSizeValueDelta = 0.6, simulateData = TRUE,
                   simulateDataN = 40L, setSeed = TRUE, seed = 9L, plotCombine = FALSE),
    cache = cas, cas_threshold_ms = 0
  )
  e2 <- jaspNg::jasp_test_run(
    jaspLearnStatsNg::LSeffectSizes,
    options = list(effectSize = "delta", effectSizeValueDelta = 0.6, simulateData = TRUE,
                   simulateDataN = 40L, setSeed = TRUE, seed = 9L, plotCombine = TRUE,
                   deltaCohensU3 = TRUE, deltaOverlap = TRUE),
    cache = cas, cas_threshold_ms = 0
  )
  testthat::expect_gte(e2$stats$hits, 1L)

  # 4. LSTdecisionTree: switching selected branch still hits cached igraph layout step
  d1 <- jaspNg::jasp_test_run(
    jaspLearnStatsNg::LSTdecisionTree,
    options = list(parametricTest = "parametric", displayFullTree = TRUE),
    cache = cas, cas_threshold_ms = 0
  )
  d2 <- jaspNg::jasp_test_run(
    jaspLearnStatsNg::LSTdecisionTree,
    options = list(parametricTest = "nonparametric", displayFullTree = FALSE),
    cache = cas, cas_threshold_ms = 0
  )
  testthat::expect_gte(d2$stats$hits, 1L)
})

# =============================================================================
# LAYER 3: Empty + D11 `_end` Encoded Datasets + QML Envelopes + Strict VL6 Gate
# =============================================================================

testthat::test_that("Layer 3: D11 `_end` encoded columns + QML {types, value} envelopes + zero leaked tokens", {
  set.seed(505)
  df_tricky <- data.frame(
    `Score (pre-test) [µ]` = stats::rnorm(45, mean = 12, sd = 3),
    `Trials / Successes #1` = stats::rbinom(45, size = 10L, prob = 0.6),
    `Unused Col (noise)`    = stats::rnorm(45),
    check.names = FALSE
  )

  # 1. LSTnormDist with D11 encoded column wrapped in QML {types, value} envelope
  r_n_enc <- .lst_run_and_record(
    jaspLearnStatsNg::LSTnormDist,
    data    = list(main = df_tricky),
    encoded = TRUE,
    options = list(
      variable          = list(types = list("scale"), value = "Score (pre-test) [µ]"),
      summary           = TRUE,
      moments           = TRUE,
      histogram         = TRUE,
      ecdf              = TRUE,
      methodMLE         = TRUE,
      estPDF            = TRUE,
      qqplot            = TRUE,
      estCDF            = TRUE,
      ppplot            = TRUE,
      shapiroWilk       = TRUE
    )
  )
  testthat::expect_identical(r_n_enc$table("descriptives_summary")$rows[[1L]]$variable, "Score (pre-test) [µ]")

  # 2. LSTbinomDist with D11 encoded column wrapped in QML {types, value} envelope
  r_b_enc <- .lst_run_and_record(
    jaspLearnStatsNg::LSTbinomDist,
    data    = list(main = df_tricky),
    encoded = TRUE,
    options = list(
      size      = 10L,
      variable  = list(types = list("scale"), value = "Trials / Successes #1"),
      summary   = TRUE,
      histogram = TRUE,
      methodMLE = TRUE,
      estPMF    = TRUE,
      chiSquare = TRUE
    )
  )
  testthat::expect_identical(r_b_enc$table("descriptives_summary")$rows[[1L]]$variable, "Trials / Successes #1")

  # 3. LSTdescriptives with D11 encoded column wrapped in QML {types, value} envelope
  r_d_enc <- .lst_run_and_record(
    jaspLearnStatsNg::LSTdescriptives,
    data    = list(main = df_tricky),
    encoded = TRUE,
    options = list(
      lstDescDataType  = "dataVariable",
      selectedVariable = list(types = list("scale"), value = "Score (pre-test) [µ]"),
      LSdescStatistics = "LSdescMMM",
      LSdescHistBar    = TRUE,
      LSdescDotPlot    = TRUE
    )
  )
  testthat::expect_true(grepl("Score \\(pre-test\\) \\[µ\\]", r_d_enc$table("descriptives_summary")$title))
  testthat::expect_equal(r_d_enc$table("descriptives_summary")$rows[[1L]]$n, 45L)
})

testthat::test_that("Batch 3A P0 visual-parity regressions: density+SD, boxed dtree, finite SV means+padding", {
  # 1. LSTdescriptives: LSdescHistDens + LSdescSD emits KDE density line + outer SD lines + padded y-domain
  r_sd <- .lst_run_and_record(
    jaspLearnStatsNg::LSTdescriptives,
    data = list(),
    options = list(
      lstDescDataType                = "dataRandom",
      lstDescSampleDistType          = "lstSampleDistCont",
      LSdescContinuousDistributions  = "skewedNormal",
      lstDescSampleN                 = 60L,
      lstDescSampleSeed              = 123L,
      skewedNormalDistributionLocation = 0.0,
      skewedNormalDistributionScale  = 2.0,
      skewedNormalDistributionShape  = 5.0,
      LSdescStatistics               = "LSdescSD",
      LSdescHistBar                  = TRUE,
      LSdescHistCountOrDens          = "LSdescHistDens",
      LSdescHistBarRugs              = TRUE,
      descBinWidthType               = "scott",
      LSdescDotPlot                  = TRUE,
      LSdescDotPlotRugs              = TRUE,
      descColorPalette               = "ggplot2"
    ),
    expect_legend_ids = c("plots/histogram", "plots/dotplot")
  )
  h_spec <- r_sd$plot("plots/histogram")$spec
  h_marks <- vapply(h_spec$layer, function(ly) if (is.list(ly$mark)) ly$mark$type else as.character(ly$mark), character(1L))
  testthat::expect_true(all(c("bar", "line", "rule", "text") %in% h_marks))
  rule_ly <- h_spec$layer[[which(h_marks == "rule")[1L]]]
  rule_tags <- as.character(rule_ly$data$values$tag)
  testthat::expect_true(all(c("-2 SD", "-1 SD", "Mean", "+1 SD", "+2 SD") %in% rule_tags))

  d_spec <- r_sd$plot("plots/dotplot")$spec
  d_marks <- vapply(d_spec$layer, function(ly) if (is.list(ly$mark)) ly$mark$type else as.character(ly$mark), character(1L))
  pts_ly <- d_spec$layer[[which(d_marks == "circle")[1L]]]
  max_stack <- max(pts_ly$data$values$y)
  y_dom <- as.numeric(pts_ly$encoding$y$scale$domain)
  testthat::expect_equal(y_dom[1L], 0.0)
  testthat::expect_gt(y_dom[2L], max_stack)

  # 2. LSTdecisionTree: boxed rects + box-clipped rule edges + untruncated wrapped text
  r_dt <- .lst_run_and_record(
    jaspLearnStatsNg::LSTdecisionTree,
    options = list(
      nOutcomeVariables    = "nOutcomeOne",
      typeOutcomeVariables = "typeOutcomeCont",
      nPredictor           = "onePredictor",
      typePredictor        = "typePredictorCat",
      nCatPredictor        = "nCatPredictorTwoPlus",
      repCatPredictor      = "repCatPredictor",
      parametricTest       = "nonparametric",
      displayFullTree      = TRUE
    ),
    expect_legend_ids = "plots/decision_tree"
  )
  dt_spec <- r_dt$plot("plots/decision_tree")$spec
  dt_marks <- vapply(dt_spec$layer, function(ly) if (is.list(ly$mark)) ly$mark$type else as.character(ly$mark), character(1L))
  testthat::expect_identical(dt_marks, c("rule", "rect", "text", "text"))
  edge_df <- dt_spec$layer[[1L]]$data$values
  box_df  <- dt_spec$layer[[2L]]$data$values
  testthat::expect_true(all(edge_df$x2p > edge_df$x1p))
  testthat::expect_true(all(round(edge_df$x1p, 4L) %in% round(box_df$x_hi, 4L)))
  testthat::expect_true(all(round(edge_df$x2p, 4L) %in% round(box_df$x_lo, 4L)))
  testthat::expect_false(any(grepl("\u2026|\\.\\.\\.", box_df$wrapped)))
  testthat::expect_identical(dt_spec$layer[[3L]]$mark$lineBreak, "\n")

  # 3. LSTsampleVariability finite normal: vertical mean rule across all 7 facets + padded y-domain
  r_sv <- .lst_run_and_record(
    jaspLearnStatsNg::LSTsampleVariability,
    options = list(
      svParentSizeType      = "svParentFinite",
      svParentSize          = 60L,
      cltParentDistribution = "normal",
      cltMean               = 10.0,
      cltStdDev             = 2.0,
      cltSampleSize         = 7L,
      cltSampleAmount       = 7L,
      cltSampleSeed         = 302L,
      svSampleShowType      = "all",
      parentShow            = TRUE,
      samplesShow           = TRUE
    ),
    expect_legend_ids = c("plots/parent_distribution", "plots/samples")
  )
  pop_spec <- r_sv$plot("plots/parent_distribution")$spec
  pop_pts <- pop_spec$layer[[1L]]
  pop_y_dom <- as.numeric(pop_pts$encoding$y$scale$domain)
  testthat::expect_equal(pop_y_dom[1L], 0.0)
  testthat::expect_gt(pop_y_dom[2L], max(pop_pts$data$values$y))

  samp_spec <- r_sv$plot("plots/samples")$spec
  testthat::expect_equal(length(unique(samp_spec$data$values$panel)), 7L)
  testthat::expect_equal(sum(samp_spec$data$values$is_mean), 7L)
  s_marks <- vapply(samp_spec$spec$layer, function(ly) if (is.list(ly$mark)) ly$mark$type else as.character(ly$mark), character(1L))
  testthat::expect_identical(s_marks, c("circle", "rule"))
  s_y_dom <- as.numeric(samp_spec$spec$layer[[1L]]$encoding$y$scale$domain)
  testthat::expect_equal(s_y_dom[1L], 0.0)
  testthat::expect_gt(s_y_dom[2L], max(samp_spec$data$values$y))
})

testthat::test_that("Layer 3: Strict Node vega-lite@6.5.0 + vega.parse() compile gate on ALL emitted plots", {
  items <- .lst_emitted_plots$items
  testthat::expect_gt(length(items), 30L)
  res <- .lst_compile_vl6_specs(items)
  message(sprintf(
    "[VL6 Gate] total=%d unique=%d errs=%d warns=%d legendChecks=%d legendFails=%d",
    res$total, res$checked, res$errs, res$warns, res$legendChecks, res$legendFails
  ))
  if (length(res$msgs) > 0L) {
    message(paste(res$msgs, collapse = "\n"))
  }
  testthat::expect_equal(res$errs, 0L, info = paste(res$msgs, collapse = "\n"))
  testthat::expect_equal(res$warns, 0L, info = paste(res$msgs, collapse = "\n"))
  testthat::expect_equal(res$legendFails, 0L, info = paste(res$msgs, collapse = "\n"))
  testthat::expect_gt(res$legendChecks, 10L)

  # Ensure zero Rplots.pdf leaks anywhere
  testthat::expect_false(file.exists("Rplots.pdf"))
  pkg_root <- tryCatch(getNamespaceInfo("jaspLearnStatsNg", "path"), error = function(e) "")
  if (nzchar(pkg_root)) {
    testthat::expect_false(file.exists(file.path(pkg_root, "Rplots.pdf")))
  }
})
