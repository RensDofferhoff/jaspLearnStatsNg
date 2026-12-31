# Normal and Binomial Distribution demonstrations (`LSTnormDist`, `LSTbinomDist`).
# Hybrid `input_mode = "multi"` so both 0-input (`datasets = list()`) and
# open D11-encoded datasets (`datasets = list(main = ds)`) work seamlessly.

# ── Option Schemas ───────────────────────────────────────────────────────────

.dist_common_options <- function() {
  list(
    explanatory_text      = jaspNg::opt_bool(default = FALSE),
    pars_support_moments  = jaspNg::opt_bool(default = FALSE),
    formulas              = jaspNg::opt_bool(default = FALSE),
    highlight_density     = jaspNg::opt_bool(default = FALSE),
    highlight_probability = jaspNg::opt_bool(default = FALSE),
    # LDGenerateDisplayData
    new_variable_name     = jaspNg::opt_string(default = ""),
    sample_size           = jaspNg::opt_int(default = 100L, min = 0L),
    simulate_now          = jaspNg::opt_bool(default = FALSE),
    simulate_now_button   = jaspNg::opt_any(default = NULL, alias = "simulateNowButton"),
    variable              = jaspNg::opt_var(default = NULL),
    summary               = jaspNg::opt_bool(default = TRUE),
    moments               = jaspNg::opt_bool(default = FALSE),
    moments_up_to         = jaspNg::opt_int(default = 2L, min = 1L),
    histogram             = jaspNg::opt_bool(default = FALSE),
    histogram_bins        = jaspNg::opt_int(default = 30L, min = 1L, max = 10000L),
    ecdf                  = jaspNg::opt_bool(default = FALSE),
    # LDEstimateParameters
    method_mle            = jaspNg::opt_bool(default = FALSE, alias = "methodMLE"),
    output_estimates      = jaspNg::opt_bool(default = TRUE),
    bias_corrected        = jaspNg::opt_bool(default = FALSE),
    output_se             = jaspNg::opt_bool(default = FALSE, alias = "outputSE"),
    ci_interval           = jaspNg::opt_bool(default = FALSE),
    ci_interval_interval  = jaspNg::opt_ci(default = 0.95),
    # LDAssessFit
    est_pdf               = jaspNg::opt_bool(default = FALSE, alias = "estPDF"),
    qqplot                = jaspNg::opt_bool(default = FALSE),
    qq_plot_ci            = jaspNg::opt_bool(default = FALSE, alias = "qqPlotCi"),
    qq_plot_ci_level      = jaspNg::opt_ci(default = 0.95, alias = "qqPlotCiLevel"),
    est_cdf               = jaspNg::opt_bool(default = FALSE, alias = "estCDF"),
    ppplot                = jaspNg::opt_bool(default = FALSE),
    pp_plot_ci            = jaspNg::opt_bool(default = FALSE, alias = "ppPlotCi"),
    pp_plot_ci_level      = jaspNg::opt_ci(default = 0.95, alias = "ppPlotCiLevel"),
    # Extras
    seed                  = jaspNg::opt_int(default = 1L),
    plot_width            = jaspNg::opt_int(default = 480L),
    plot_height           = jaspNg::opt_int(default = 320L)
  )
}

LSTNormDistOptions <- do.call(jaspNg::jasp_options, c(list(
  parametrization       = jaspNg::opt_enum(c("sigma2", "sigma", "tau", "kappa"), default = "sigma2"),
  mu                    = jaspNg::opt_number(default = 0.0),
  var_value             = jaspNg::opt_number(default = 1.0, alias = "varValue"),
  plot_pdf              = jaspNg::opt_bool(default = TRUE, alias = "plotPDF"),
  plot_cdf              = jaspNg::opt_bool(default = FALSE, alias = "plotCDF"),
  plot_qf               = jaspNg::opt_bool(default = FALSE, alias = "plotQF"),
  min_x                 = jaspNg::opt_number(default = -3.0, alias = "min_x"),
  max_x                 = jaspNg::opt_number(default = 3.0, alias = "max_x"),
  highlight_type        = jaspNg::opt_enum(c("minmax", "lower", "upper"), default = "minmax"),
  min                   = jaspNg::opt_number(default = 0.0),
  max                   = jaspNg::opt_number(default = 1.0),
  lower_max             = jaspNg::opt_number(default = 0.0, alias = "lower_max"),
  upper_min             = jaspNg::opt_number(default = 0.0, alias = "upper_min"),
  kolmogorov_smirnov    = jaspNg::opt_bool(default = FALSE),
  cramer_von_misses     = jaspNg::opt_bool(default = FALSE),
  anderson_darling      = jaspNg::opt_bool(default = FALSE),
  lillienfors           = jaspNg::opt_bool(default = FALSE),
  shapiro_wilk          = jaspNg::opt_bool(default = FALSE),
  shapiro_francia       = jaspNg::opt_bool(default = FALSE)
), .dist_common_options()))

LSTBinomDistOptions <- do.call(jaspNg::jasp_options, c(list(
  prob                  = jaspNg::opt_number(default = 0.5, min = 0.0, max = 1.0),
  size                  = jaspNg::opt_int(default = 10L, min = 0L),
  plot_pmf              = jaspNg::opt_bool(default = TRUE, alias = "plotPMF"),
  plot_cmf              = jaspNg::opt_bool(default = FALSE, alias = "plotCMF"),
  min_x                 = jaspNg::opt_number(default = 0.0, alias = "min_x"),
  max_x                 = jaspNg::opt_number(default = 10.0, alias = "max_x"),
  min                   = jaspNg::opt_int(default = 0L, min = 0L),
  max                   = jaspNg::opt_int(default = 10L, min = 0L),
  est_pmf               = jaspNg::opt_bool(default = FALSE, alias = "estPMF"),
  chi_square            = jaspNg::opt_bool(default = FALSE)
), .dist_common_options()))

# ── Cached Compute Steps ─────────────────────────────────────────────────────

.dist_normal_sd <- function(parametrization, var_value) {
  if (!is.finite(var_value) || var_value <= 0.0) return(NA_real_)
  switch(
    parametrization,
    sigma2 = sqrt(var_value),
    sigma  = var_value,
    tau    = sqrt(1.0 / var_value),
    kappa  = 1.0 / var_value,
    NA_real_
  )
}

.step_dist_sample_summary <- jaspNg::jasp_step(cache = "auto") %jasp% function(view, col, moments_up_to) {
  ext <- .lst_view_finite_numeric(view, col, include_row_id = TRUE)
  vals <- ext$values
  n <- length(vals)
  if (n == 0L) return(list(n = 0L, values = numeric(0), row_ids = integer(0)))
  ms <- jaspStatsNg::js_safe_mean_and_std(vals)
  v <- if (n > 1L) jaspStatsNg::js_safe_var(vals) else NaN
  s <- if (n > 1L) ms$sd else NaN
  qs <- unname(stats::quantile(vals, probs = c(0.25, 0.5, 0.75), type = 7, names = FALSE))
  centered <- vals - ms$mean
  moments_rows <- lapply(seq_len(max(1L, as.integer(moments_up_to))), function(k) {
    list(
      moment  = as.integer(k),
      raw     = as.numeric(suppressWarnings(mean(vals^k))),
      central = as.numeric(if (k == 1L) ms$mean else suppressWarnings(mean(centered^k)))
    )
  })
  list(
    n          = as.integer(n),
    values     = vals,
    row_ids    = ext$row_ids,
    mean       = as.numeric(ms$mean),
    var        = as.numeric(v),
    sd         = as.numeric(s),
    min        = as.numeric(min(vals)),
    quantile25 = as.numeric(qs[1L]),
    median     = as.numeric(qs[2L]),
    quantile75 = as.numeric(qs[3L]),
    max        = as.numeric(max(vals)),
    moments    = moments_rows
  )
}

.step_normal_mle <- jaspNg::jasp_step(cache = "auto") %jasp% function(view, col, parametrization,
                                                                      bias_corrected, ci_level) {
  vals <- .lst_view_finite_numeric(view, col)
  n <- length(vals)
  df_n <- n - 1L
  p_lo <- (1.0 - ci_level) / 2.0
  var_sample <- jaspStatsNg::js_safe_var(vals)
  chi_lo <- stats::qchisq(p_lo, df = df_n)
  chi_hi <- stats::qchisq(1.0 - p_lo, df = df_n)

  if (isTRUE(bias_corrected)) {
    sigma2 <- var_sample
    sigma2_ci <- c(sigma2 * df_n / chi_hi, sigma2 * df_n / chi_lo)
    se_scale <- as.numeric(df_n)
  } else {
    sigma2 <- var_sample * df_n / n
    sigma2_ci <- c(sigma2 * n / chi_hi, sigma2 * n / chi_lo)
    se_scale <- as.numeric(n)
  }

  mu_hat <- jaspStatsNg::js_safe_mean(vals)
  mu_se <- sqrt(sigma2) / sqrt(n)
  mu_ci <- jaspStatsNg::js_t_ci(mu_hat, mu_se, df = df_n, ci_level = ci_level)

  scale_row <- switch(
    parametrization,
    sigma2 = list(par = "sigma2", parName = "\u03C3\u00B2", estimate = sigma2,
                  se = sigma2 * sqrt(2.0 / se_scale), lower = sigma2_ci[1L], upper = sigma2_ci[2L]),
    sigma  = list(par = "sigma",  parName = "\u03C3",       estimate = sqrt(sigma2),
                  se = sqrt(sigma2 / (2.0 * se_scale)), lower = sqrt(sigma2_ci[1L]), upper = sqrt(sigma2_ci[2L])),
    tau    = list(par = "tau",    parName = "\u03C4",       estimate = 1.0 / sigma2,
                  se = sqrt(2.0 / se_scale) / sigma2, lower = 1.0 / sigma2_ci[2L], upper = 1.0 / sigma2_ci[1L]),
    list(par = "kappa", parName = "\u03BA", estimate = 1.0 / sqrt(sigma2),
         se = 1.0 / sqrt(2.0 * sigma2 * se_scale), lower = 1.0 / sqrt(sigma2_ci[2L]), upper = 1.0 / sqrt(sigma2_ci[1L]))
  )

  loc_row <- list(par = "mu", parName = "\u03BC", estimate = mu_hat, se = mu_se, lower = mu_ci[1L], upper = mu_ci[2L])
  list(mu = mu_hat, sd = sqrt(sigma2), rows = list(loc_row, scale_row))
}

.step_normal_fit_tests <- jaspNg::jasp_step(cache = "auto") %jasp% function(view, col, mu_hat, sd_hat) {
  vals <- .lst_view_finite_numeric(view, col)
  sw <- jaspStatsNg::js_shapiro_safe(vals)
  list(
    kolmogorovSmirnov = .lst_ks_norm_test(vals, mu_hat, sd_hat),
    cramerVonMisses   = .lst_cvm_norm_test(vals, mu_est = mu_hat, sd_est = sd_hat),
    andersonDarling   = .lst_ad_norm_test(vals, mu_est = mu_hat, sd_est = sd_hat),
    lillienfors       = .lst_lilliefors(vals),
    shapiroWilk       = c(statistic = as.numeric(sw$statistic), p.value = as.numeric(sw$p.value)),
    shapiroFrancia    = .lst_shapiro_francia(vals)
  )
}

.step_binomial_mle <- jaspNg::jasp_step(cache = "auto") %jasp% function(view, col, size, ci_level) {
  vals <- .lst_view_finite_numeric(view, col)
  total_trials <- length(vals) * as.numeric(size)
  p_hat <- max(0.0, min(1.0, sum(vals) / total_trials))
  se <- sqrt(max(0.0, p_hat * (1.0 - p_hat) / total_trials))
  ci <- jaspStatsNg::js_z_ci(p_hat, se, ci_level = ci_level)
  list(
    prob = p_hat,
    rows = list(list(par = "prob", parName = "p", estimate = p_hat, se = se, lower = ci[1L], upper = ci[2L]))
  )
}

.step_binomial_chi_square <- jaspNg::jasp_step(cache = "auto") %jasp% function(view, col, size, p_hat) {
  vals <- as.integer(round(.lst_view_finite_numeric(view, col)))
  tab <- table(vals)
  if (length(tab) < 2L) return(c(statistic = NaN, p.value = NaN))
  probs <- stats::dbinom(as.integer(names(tab)), size = as.integer(size), prob = p_hat)
  psum <- sum(probs)
  if (!is.finite(psum) || psum <= 0.0 || any(probs <= 0.0)) return(c(statistic = NaN, p.value = NaN))
  res <- suppressWarnings(tryCatch(
    stats::chisq.test(x = as.numeric(tab), p = probs / psum),
    error = function(e) NULL
  ))
  if (is.null(res)) return(c(statistic = NaN, p.value = NaN))
  c(statistic = unname(as.numeric(res$statistic)), p.value = unname(as.numeric(res$p.value)))
}

# ── Distribution Plot Helpers (delegated to jaspGraphsNg) ────────────────────

.dist_highlight_bounds <- function(opts, lo_x, hi_x) {
  if (identical(opts$highlight_type, "minmax")) {
    c(min(opts$min, opts$max), max(opts$min, opts$max))
  } else if (identical(opts$highlight_type, "lower")) {
    c(lo_x, opts$lower_max)
  } else {
    c(opts$upper_min, hi_x)
  }
}

.dist_highlight_points <- function(opts, bounds) {
  if (identical(opts$highlight_type, "minmax")) {
    if (bounds[1L] != bounds[2L]) bounds else bounds[1L]
  } else if (identical(opts$highlight_type, "lower")) {
    opts$lower_max
  } else {
    opts$upper_min
  }
}

.dist_build_normal_pdf <- function(mu, sd, opts) {
  lo_x <- min(opts$min_x, opts$max_x)
  hi_x <- max(opts$min_x, opts$max_x)
  if (hi_x == lo_x) hi_x <- lo_x + 1.0
  xs <- seq(lo_x, hi_x, length.out = 240L)
  bounds <- .dist_highlight_bounds(opts, lo_x, hi_x)

  hl_df <- NULL
  if (isTRUE(opts$highlight_probability)) {
    cdf_lo <- if (identical(opts$highlight_type, "lower")) -Inf else bounds[1L]
    cdf_hi <- if (identical(opts$highlight_type, "upper")) Inf else bounds[2L]
    prob_val <- stats::pnorm(cdf_hi, mean = mu, sd = sd) - stats::pnorm(cdf_lo, mean = mu, sd = sd)
    s_lo <- max(lo_x, min(hi_x, bounds[1L]))
    s_hi <- max(lo_x, min(hi_x, bounds[2L]))
    if (s_hi > s_lo) {
      sx <- seq(s_lo, s_hi, length.out = 140L)
      hl_df <- data.frame(
        x      = sx,
        y      = stats::dnorm(sx, mean = mu, sd = sd),
        region = rep(sprintf("P = %.3f", prob_val), length(sx)),
        stringsAsFactors = FALSE
      )
    }
  }

  sp_df <- NULL
  if (isTRUE(opts$highlight_density)) {
    px <- .dist_highlight_points(opts, bounds)
    py <- stats::dnorm(px, mean = mu, sd = sd)
    sp_df <- data.frame(x = as.numeric(px), y = as.numeric(py), label = sprintf("f(%.2f) = %.3f", px, py), stringsAsFactors = FALSE)
  }

  jaspGraphsNg::jg_distribution_plot(
    x            = xs,
    y            = stats::dnorm(xs, mean = mu, sd = sd),
    type         = "continuous",
    curve_label  = "Density",
    x_label      = "x",
    y_label      = "Density",
    highlight_df = hl_df,
    spike_df     = sp_df,
    x_domain     = c(lo_x, hi_x),
    width        = 520L,
    height       = 300L
  )
}

.dist_build_normal_cdf <- function(mu, sd, opts) {
  lo_x <- min(opts$min_x, opts$max_x)
  hi_x <- max(opts$min_x, opts$max_x)
  if (hi_x == lo_x) hi_x <- lo_x + 1.0
  xs <- seq(lo_x, hi_x, length.out = 240L)
  bounds <- .dist_highlight_bounds(opts, lo_x, hi_x)

  pts_df <- NULL
  vlines <- NULL
  hlines <- NULL
  if (isTRUE(opts$highlight_probability) || isTRUE(opts$highlight_density)) {
    px <- .dist_highlight_points(opts, bounds)
    pcdf <- stats::pnorm(px, mean = mu, sd = sd)
    ppdf <- stats::dnorm(px, mean = mu, sd = sd)
    lbls <- if (isTRUE(opts$highlight_density)) sprintf("F=%.3f (f=%.3f)", pcdf, ppdf) else sprintf("F=%.3f", pcdf)
    pts_df <- data.frame(x = as.numeric(px), y = as.numeric(pcdf), label = lbls, stringsAsFactors = FALSE)
    if (isTRUE(opts$highlight_probability)) {
      vlines <- as.numeric(px)
      hlines <- as.numeric(pcdf)
    }
  }

  jaspGraphsNg::jg_curve_with_bands(
    data.frame(x = xs, y = stats::pnorm(xs, mean = mu, sd = sd)),
    x         = "x",
    y         = "y",
    vlines    = vlines,
    hlines    = hlines,
    points_df = pts_df,
    x_label   = "x",
    y_label   = "Probability P(X <= x)",
    x_scale   = jaspGraphsNg::vl_scale(domain = c(lo_x, hi_x)),
    y_scale   = jaspGraphsNg::vl_scale(domain = c(0.0, 1.0)),
    width     = 520L,
    height    = 300L
  )
}

.dist_build_normal_qf <- function(mu, sd, opts) {
  lo_x <- min(opts$min_x, opts$max_x)
  hi_x <- max(opts$min_x, opts$max_x)
  if (hi_x == lo_x) hi_x <- lo_x + 1.0
  p_lo <- max(1e-6, min(1.0 - 1e-6, stats::pnorm(lo_x, mean = mu, sd = sd)))
  p_hi <- max(1e-6, min(1.0 - 1e-6, stats::pnorm(hi_x, mean = mu, sd = sd)))
  if (p_hi <= p_lo) { p_lo <- 0.001; p_hi <- 0.999 }
  ps <- seq(p_lo, p_hi, length.out = 200L)
  jaspGraphsNg::jg_curve_with_bands(
    data.frame(p = ps, q = stats::qnorm(ps, mean = mu, sd = sd)),
    x       = "p",
    y       = "q",
    x_label = "Probability P(X <= x)",
    y_label = "x",
    x_scale = jaspGraphsNg::vl_scale(domain = c(0.0, 1.0)),
    y_scale = jaspGraphsNg::vl_scale(domain = c(lo_x, hi_x)),
    width   = 520L,
    height  = 300L
  )
}

.dist_build_binomial_plot <- function(opts, cumulative = FALSE) {
  n_trials <- as.integer(opts$size)
  lo_k <- max(0L, as.integer(floor(min(opts$min_x, opts$max_x))))
  hi_k <- min(n_trials, as.integer(ceiling(max(opts$min_x, opts$max_x))))
  if (hi_k < lo_k) { lo_k <- 0L; hi_k <- n_trials }
  ks <- seq.int(lo_k, hi_k)
  ys <- if (isTRUE(cumulative)) stats::pbinom(ks, size = n_trials, prob = opts$prob) else stats::dbinom(ks, size = n_trials, prob = opts$prob)

  hl_lo <- min(as.integer(opts$min), as.integer(opts$max))
  hl_hi <- max(as.integer(opts$min), as.integer(opts$max))
  hl_df <- NULL
  if (isTRUE(cumulative)) {
    if (isTRUE(opts$highlight_probability) || isTRUE(opts$highlight_density)) {
      sel <- ks %in% unique(c(hl_lo, hl_hi))
      if (any(sel)) {
        hl_df <- data.frame(x = ks[sel], y = ys[sel], region = sprintf("F(%d) = %.3f", ks[sel], ys[sel]), stringsAsFactors = FALSE)
      }
    }
  } else {
    if (isTRUE(opts$highlight_probability)) {
      sel <- (ks >= hl_lo) & (ks <= hl_hi)
      if (any(sel)) {
        hl_df <- data.frame(x = ks[sel], y = ys[sel], region = rep(sprintf("P = %.3f", sum(ys[sel])), sum(sel)), stringsAsFactors = FALSE)
      }
    } else if (isTRUE(opts$highlight_density)) {
      sel <- ks %in% unique(c(hl_lo, hl_hi))
      if (any(sel)) {
        hl_df <- data.frame(x = ks[sel], y = ys[sel], region = sprintf("P(X=%d) = %.3f", ks[sel], ys[sel]), stringsAsFactors = FALSE)
      }
    }
  }

  y_title <- if (isTRUE(cumulative)) "Probability P(X <= x)" else "Probability P(X = x)"
  jaspGraphsNg::jg_distribution_plot(
    x            = as.numeric(ks),
    y            = as.numeric(ys),
    type         = "discrete",
    curve_label  = if (isTRUE(cumulative)) "CMF" else "PMF",
    x_label      = "x",
    y_label      = y_title,
    highlight_df = hl_df,
    x_domain     = c(lo_k - 0.5, hi_k + 0.5),
    y_domain     = if (isTRUE(cumulative)) c(0.0, 1.0) else NULL,
    width        = 520L,
    height       = 300L
  )
}

# ── Shared Output & Table Helpers ────────────────────────────────────────────

.dist_emit_simulated_sample <- function(report, data, opts, col_key, ds_key, dist_title, desc_str, draw_fn) {
  new_var <- trimws(as.character(opts$new_variable_name %||% ""))
  if (!nzchar(new_var)) return(invisible(NULL))
  eff_seed <- abs(as.integer(opts$seed)) + if (isTRUE(opts$simulate_now)) 1000L else 0L
  if (!is.null(data) && data$num_rows > 0L) {
    n_base <- as.integer(data$base_rows %||% data$num_rows)
    n_gen <- if (opts$sample_size > 0L) min(max(1L, as.integer(opts$sample_size)), n_base) else n_base
    draws <- jaspNg::jasp_with_optional_seed(TRUE, eff_seed, draw_fn(n_gen))
    rids <- if (n_gen != n_base) seq.int(0L, n_gen - 1L) else NULL
    jaspNg::jasp_emit_output_column(
      report      = report,
      target      = data,
      key         = col_key,
      name        = new_var,
      values      = draws,
      row_ids     = rids,
      column_type = "scale",
      description = desc_str
    )
  } else {
    n_gen <- if (opts$sample_size > 0L) max(1L, as.integer(opts$sample_size)) else 100L
    draws <- jaspNg::jasp_with_optional_seed(TRUE, eff_seed, draw_fn(n_gen))
    report$output_dataset(
      key          = ds_key,
      title        = sprintf("%s (%s)", dist_title, new_var),
      data         = stats::setNames(data.frame(draws), new_var),
      description  = sprintf("Simulated %d-row %s.", n_gen, desc_str),
      column_types = stats::setNames("scale", new_var),
      commit       = "manual"
    )
  }
  invisible(NULL)
}

.dist_emit_summary_and_moments <- function(report, summary_res, var_label, show_summary, show_moments) {
  if (isTRUE(show_summary)) {
    report$table(
      "descriptives_summary",
      sprintf("Descriptives \u2014 %s", var_label),
      columns = list(
        jaspNg::jasp_col("variable",   "Variable",       "string"),
        jaspNg::jasp_col("sampleSize", "n",              "int"),
        jaspNg::jasp_col("mean",       "Mean",           "number"),
        jaspNg::jasp_col("var",        "Variance",       "number"),
        jaspNg::jasp_col("sd",         "Std. deviation", "number"),
        jaspNg::jasp_col("min",        "Minimum",        "number"),
        jaspNg::jasp_col("quantile25", "25% Quantile",   "number"),
        jaspNg::jasp_col("median",     "Median",         "number"),
        jaspNg::jasp_col("quantile75", "75% Quantile",   "number"),
        jaspNg::jasp_col("max",        "Maximum",        "number")
      ),
      rows = list(list(
        variable   = var_label,
        sampleSize = summary_res$n,
        mean       = summary_res$mean,
        var        = summary_res$var,
        sd         = summary_res$sd,
        min        = summary_res$min,
        quantile25 = summary_res$quantile25,
        median     = summary_res$median,
        quantile75 = summary_res$quantile75,
        max        = summary_res$max
      ))
    )
  }
  if (isTRUE(show_moments)) {
    report$table(
      "observed_moments",
      sprintf("Observed Moments \u2014 %s", var_label),
      columns = list(
        jaspNg::jasp_col("moment",  "Moment",  "int"),
        jaspNg::jasp_col("raw",     "Raw",     "number"),
        jaspNg::jasp_col("central", "Central", "number")
      ),
      rows = summary_res$moments
    )
  }
}

.dist_emit_mle_table <- function(report, mle_rows, opts, footnotes = list()) {
  if (!isTRUE(opts$output_estimates)) return(invisible(NULL))
  cols <- list(
    jaspNg::jasp_col("parName",  "Parameter", "string"),
    jaspNg::jasp_col("estimate", "Estimate",  "number")
  )
  if (isTRUE(opts$output_se)) {
    cols[[length(cols) + 1L]] <- jaspNg::jasp_col("se", "SE", "number")
  }
  if (isTRUE(opts$ci_interval)) {
    pct <- sprintf("%g%% CI", opts$ci_interval_interval * 100.0)
    cols[[length(cols) + 1L]] <- jaspNg::jasp_col("lower", "Lower", "number", overtitle = pct)
    cols[[length(cols) + 1L]] <- jaspNg::jasp_col("upper", "Upper", "number", overtitle = pct)
  }
  keep_keys <- vapply(cols, function(c) c$key, character(1L))
  rows <- lapply(mle_rows, function(r) r[intersect(names(r), keep_keys)])
  report$table(
    "estimated_parameters",
    "Estimated Parameters",
    columns   = cols,
    rows      = rows,
    footnotes = if (length(footnotes) > 0L) footnotes else NULL
  )
}

.dist_resolve_variable <- function(report, data, opts) {
  if (.lst_null_or_empty(opts$variable)) return(NULL)
  col <- as.character(opts$variable)[1L]
  if (is.null(data) || !(col %in% data$columns)) {
    report$callout(
      "missing_var",
      sprintf("Selected variable '%s' was not found in the active dataset.", jaspNg::jasp_decode(col)),
      level = "warning",
      title = "Missing Variable"
    )
    return(list(stop = TRUE))
  }
  view <- data$select(col)
  list(
    stop      = FALSE,
    col       = col,
    view      = view,
    var_label = view$display_name(col),
    summary   = .step_dist_sample_summary(view, col, opts$moments_up_to)
  )
}

# ── Analysis 1: LSTnormDist ──────────────────────────────────────────────────

#' Normal Distribution Demonstration (NEO R NG).
#' @export
LSTnormDist <- jaspNg::jasp_analysis(
  "LSTnormDist",
  options    = LSTNormDistOptions,
  input_mode = "multi"
) %jasp% function(datasets, opts) {
  report <- jaspNg::jasp_report()
  data <- jaspNg::jasp_resolve_dataset(datasets)

  if (!is.finite(opts$var_value) || opts$var_value <= 0.0) {
    report$callout("invalid_params", "Scale/variance/precision parameter must be strictly positive.",
                   level = "warning", title = "Invalid Parameter")
    return(report)
  }
  sd_val <- .dist_normal_sd(opts$parametrization, opts$var_value)

  if (isTRUE(opts$explanatory_text)) {
    report$text(
      "intro_text",
      paste0(
        "### Demonstration of the Normal Distribution\n\n",
        "Explore the theoretical Normal (Gaussian) probability density function (PDF), ",
        "cumulative distribution function (CDF), and quantile function (QF), generate random samples, ",
        "and assess parameter estimates and goodness-of-fit on observed variables."
      ),
      title = "Demonstration of the Normal Distribution"
    )
  }

  if (isTRUE(opts$pars_support_moments)) {
    p_info <- switch(
      opts$parametrization,
      sigma2 = c("variance: \u03C3\u00B2 \u2208 \u211D\u207A", "\u03C3\u00B2"),
      sigma  = c("standard deviation: \u03C3 \u2208 \u211D\u207A", "\u03C3\u00B2"),
      tau    = c("precision: \u03C4 \u2208 \u211D\u207A", "1 / \u03C4"),
      kappa  = c("square root of precision: \u03BA \u2208 \u211D\u207A", "1 / \u03BA\u00B2")
    )
    report$text(
      "pars_support_moments",
      sprintf(
        "**Parameters**\n- mean: \u03BC \u2208 \u211D (\u03BC = %.4g)\n- %s (value = %.4g, \u03C3 = %.4g)\n\n**Support**\n- x \u2208 \u211D\n\n**Moments**\n- E(X) = \u03BC = %.4g\n- Var(X) = %s = %.4g",
        opts$mu, p_info[1L], opts$var_value, sd_val, opts$mu, p_info[2L], sd_val^2
      ),
      title = "Parameters, Support, and Moments"
    )
  }

  if (isTRUE(opts$plot_pdf)) {
    report$plot("plots/pdf", "Density Plot (PDF)", .dist_build_normal_pdf(opts$mu, sd_val, opts), width = 520L, height = 300L)
  }
  if (isTRUE(opts$plot_cdf)) {
    report$plot("plots/cdf", "Cumulative Probability Plot (CDF)", .dist_build_normal_cdf(opts$mu, sd_val, opts), width = 520L, height = 300L)
  }
  if (isTRUE(opts$plot_qf)) {
    report$plot("plots/qf", "Quantile Plot (QF)", .dist_build_normal_qf(opts$mu, sd_val, opts), width = 520L, height = 300L)
  }
  if (isTRUE(opts$formulas) && (isTRUE(opts$plot_pdf) || isTRUE(opts$plot_cdf) || isTRUE(opts$plot_qf))) {
    report$text(
      "formulas_text",
      sprintf("**Normal Distribution Formula**\n\nf(x; \u03BC=%.4g, \u03C3=%.4g) = (2\u03C0\u03C3\u00B2)\u207B\u00BD exp(-(x - \u03BC)\u00B2 / (2\u03C3\u00B2))", opts$mu, sd_val),
      title = "Formula"
    )
  }

  .dist_emit_simulated_sample(
    report, data, opts,
    col_key    = "simulated_normal",
    ds_key     = "simulated_normal_dataset",
    dist_title = "Normal Distribution",
    desc_str   = sprintf("Normal(mu=%.4g, sd=%.4g) sample", opts$mu, sd_val),
    draw_fn    = function(n_gen) stats::rnorm(n_gen, mean = opts$mu, sd = sd_val)
  )

  vinfo <- .dist_resolve_variable(report, data, opts)
  if (is.null(vinfo) || isTRUE(vinfo$stop)) return(report)
  summary_res <- vinfo$summary
  vals <- summary_res$values; rids <- summary_res$row_ids; n <- summary_res$n
  var_label <- vinfo$var_label

  if (n < 2L || diff(range(vals)) == 0.0) {
    report$callout("insufficient_data",
                   sprintf("Variable '%s' needs at least 2 finite observations with non-zero variance.", var_label),
                   level = "warning", title = "Insufficient Data")
    return(report)
  }

  .dist_emit_summary_and_moments(report, summary_res, var_label, opts$summary, opts$moments)

  if (isTRUE(opts$histogram)) {
    h_spec <- .lst_vl_histogram(
      vals,
      x_label        = var_label,
      y_label        = sprintf("Rel. Freq (%s in bin)", var_label),
      bin_width_type = "manual",
      manual_bins    = opts$histogram_bins,
      use_pretty     = FALSE,
      y_mode         = "rel_freq",
      width          = 500L,
      height         = 300L
    )
    report$plot("plots/empirical_histogram", "Histogram", h_spec, width = 500L, height = 300L)
  }

  if (isTRUE(opts$ecdf)) {
    report$plot("plots/empirical_ecdf", "Empirical Cumulative Distribution",
                .lst_vl_ecdf(vals, var_label), width = 500L, height = 300L)
  }

  any_fit <- any(
    isTRUE(opts$est_pdf), isTRUE(opts$qqplot), isTRUE(opts$est_cdf), isTRUE(opts$ppplot),
    isTRUE(opts$kolmogorov_smirnov), isTRUE(opts$cramer_von_misses), isTRUE(opts$anderson_darling),
    isTRUE(opts$lillienfors), isTRUE(opts$shapiro_wilk), isTRUE(opts$shapiro_francia)
  )
  if (isTRUE(opts$method_mle) || any_fit) {
    mle <- .step_normal_mle(vinfo$view, vinfo$col, opts$parametrization, opts$bias_corrected, opts$ci_interval_interval)
    fns <- if (isTRUE(opts$bias_corrected)) {
      list(jaspNg::jasp_footnote("bessel", "Unbiased with Bessel's correction.", row = 2L, col = "estimate"))
    } else {
      list()
    }
    .dist_emit_mle_table(report, mle$rows, opts, footnotes = fns)

    mu_hat <- mle$mu
    sd_hat <- mle$sd
    test_defs <- list(
      list(key = "kolmogorovSmirnov", label = "Kolmogorov-Smirnov", flag = isTRUE(opts$kolmogorov_smirnov)),
      list(key = "cramerVonMisses",   label = "Cram\u00E9r-von Mises", flag = isTRUE(opts$cramer_von_misses)),
      list(key = "andersonDarling",   label = "Anderson-Darling",   flag = isTRUE(opts$anderson_darling)),
      list(key = "lillienfors",       label = "Lilliefors",         flag = isTRUE(opts$lillienfors)),
      list(key = "shapiroWilk",       label = "Shapiro-Wilk",       flag = isTRUE(opts$shapiro_wilk)),
      list(key = "shapiroFrancia",    label = "Shapiro-Francia",    flag = isTRUE(opts$shapiro_francia))
    )
    active_tests <- Filter(function(d) d$flag, test_defs)
    if (length(active_tests) > 0L) {
      tres <- .step_normal_fit_tests(vinfo$view, vinfo$col, mu_hat, sd_hat)
      fit_rows <- vector("list", length(active_tests))
      fit_fns <- list()
      for (i in seq_along(active_tests)) {
        td <- active_tests[[i]]
        tv <- tres[[td$key]]
        fit_rows[[i]] <- list(
          test      = td$label,
          statistic = unname(as.numeric(tv[["statistic"]])),
          pvalue    = unname(as.numeric(tv[["p.value"]]))
        )
        if (td$key %in% c("cramerVonMisses", "andersonDarling") && n <= 7L) {
          fit_fns[[length(fit_fns) + 1L]] <- jaspNg::jasp_footnote(
            paste0("small_sample_", td$key),
            "Using Braun (1980) small-sample approximation (n <= 7), which tends to be inaccurate for very small sample sizes.",
            row = i, col = "statistic"
          )
        } else if (td$key %in% c("shapiroWilk", "shapiroFrancia")) {
          min_n <- if (identical(td$key, "shapiroWilk")) 3L else 5L
          if (n > 5000L || n < min_n) {
            msg <- if (n > 5000L) {
              sprintf("Test not computed: the variable has more than 5000 observations (n = %d).", n)
            } else {
              sprintf("Test not computed: the variable has too few observations (n = %d).", n)
            }
            fit_fns[[length(fit_fns) + 1L]] <- jaspNg::jasp_footnote(paste0("skip_", td$key), msg, row = i, col = "statistic")
          }
        }
      }
      report$table(
        "fit_statistics",
        "Fit Statistics",
        columns = list(
          jaspNg::jasp_col("test",      "Test",      "string"),
          jaspNg::jasp_col("statistic", "Statistic", "number"),
          jaspNg::jasp_col("pvalue",    "p",         "pvalue")
        ),
        rows      = fit_rows,
        footnotes = if (length(fit_fns) > 0L) fit_fns else NULL
      )
    }

    if (isTRUE(opts$est_pdf)) {
      gx <- seq(min(vals), max(vals), length.out = 200L)
      epdf <- jaspGraphsNg::jg_distribution_plot(
        x              = gx,
        y              = stats::dnorm(gx, mean = mu_hat, sd = sd_hat),
        type           = "continuous",
        curve_label    = "Theoretical PDF",
        x_label        = var_label,
        y_label        = "Density",
        empirical_df   = data.frame(x = vals),
        empirical_type = "histogram",
        width          = 500L,
        height         = 300L
      )
      report$plot("plots/fit_pdf", "Histogram vs. Theoretical PDF", epdf, width = 500L, height = 300L)
    }

    if (isTRUE(opts$qqplot)) {
      qq_spec <- .lst_vl_qq(
        vals, rids,
        theo_q_fn = function(p) stats::qnorm(p, mean = mu_hat, sd = sd_hat),
        pdf_fn    = function(q) stats::dnorm(q, mean = mu_hat, sd = sd_hat),
        ci_level  = if (isTRUE(opts$qq_plot_ci)) opts$qq_plot_ci_level else NULL
      )
      report$plot("plots/fit_qq", "Q-Q Plot", qq_spec, width = 460L, height = 320L)
    }

    if (isTRUE(opts$est_cdf)) {
      gx <- seq(min(vals), max(vals), length.out = 200L)
      report$plot("plots/fit_cdf", "Empirical vs. Theoretical CDF",
                  .lst_vl_ecdf(vals, var_label, fitted_x = gx, fitted_y = stats::pnorm(gx, mean = mu_hat, sd = sd_hat)),
                  width = 500L, height = 300L)
    }

    if (isTRUE(opts$ppplot)) {
      pp_spec <- .lst_vl_pp(
        vals, rids,
        cdf_fn   = function(q) stats::pnorm(q, mean = mu_hat, sd = sd_hat),
        ci_level = if (isTRUE(opts$pp_plot_ci)) opts$pp_plot_ci_level else NULL
      )
      report$plot("plots/fit_pp", "P-P Plot", pp_spec, width = 460L, height = 320L)
    }
  }

  report
}

# ── Analysis 2: LSTbinomDist ─────────────────────────────────────────────────

#' Binomial Distribution Demonstration (NEO R NG).
#' @export
LSTbinomDist <- jaspNg::jasp_analysis(
  "LSTbinomDist",
  options    = LSTBinomDistOptions,
  input_mode = "multi"
) %jasp% function(datasets, opts) {
  report <- jaspNg::jasp_report()
  data <- jaspNg::jasp_resolve_dataset(datasets)
  n_trials <- as.integer(opts$size)

  if (isTRUE(opts$explanatory_text)) {
    report$text(
      "intro_text",
      paste0(
        "### Demonstration of the Binomial Distribution\n\n",
        "Explore the discrete Binomial probability mass function (PMF) and cumulative distribution function (CMF) ",
        "for n trials with success probability p, generate samples, or fit p to observed integer count data."
      ),
      title = "Demonstration of the Binomial Distribution"
    )
  }

  if (isTRUE(opts$pars_support_moments)) {
    report$text(
      "pars_support_moments",
      sprintf(
        "**Parameters**\n- probability of success: p \u2208 [0, 1] (p = %.4g)\n- number of trials: n \u2208 \u2124\u22650 (n = %d)\n\n**Support**\n- x \u2208 {0, 1, ..., %d}\n\n**Moments**\n- E(X) = np = %.4g\n- Var(X) = np(1 - p) = %.4g",
        opts$prob, n_trials, n_trials, n_trials * opts$prob, n_trials * opts$prob * (1.0 - opts$prob)
      ),
      title = "Parameters, Support, and Moments"
    )
  }

  if (isTRUE(opts$plot_pmf)) {
    report$plot("plots/pmf", "Probability Mass Plot (PMF)", .dist_build_binomial_plot(opts, cumulative = FALSE), width = 520L, height = 300L)
  }
  if (isTRUE(opts$plot_cmf)) {
    report$plot("plots/cmf", "Cumulative Probability Plot (CMF)", .dist_build_binomial_plot(opts, cumulative = TRUE), width = 520L, height = 300L)
  }
  if (isTRUE(opts$formulas) && (isTRUE(opts$plot_pmf) || isTRUE(opts$plot_cmf))) {
    report$text(
      "formulas_text",
      sprintf("**Binomial PMF Formula**\n\nf(x; n=%d, p=%.4g) = C(n, x) p\u02E3 (1 - p)\u207F\u207B\u02E3", n_trials, opts$prob),
      title = "Formula"
    )
  }

  .dist_emit_simulated_sample(
    report, data, opts,
    col_key    = "simulated_binomial",
    ds_key     = "simulated_binomial_dataset",
    dist_title = "Binomial Distribution",
    desc_str   = sprintf("Binomial(n=%d, p=%.4g) sample", n_trials, opts$prob),
    draw_fn    = function(n_gen) as.numeric(stats::rbinom(n_gen, size = n_trials, prob = opts$prob))
  )

  vinfo <- .dist_resolve_variable(report, data, opts)
  if (is.null(vinfo) || isTRUE(vinfo$stop)) return(report)
  summary_res <- vinfo$summary
  vals <- summary_res$values; rids <- summary_res$row_ids; n <- summary_res$n
  var_label <- vinfo$var_label

  if (n < 1L) {
    report$callout("insufficient_data", sprintf("Variable '%s' has no finite observations.", var_label),
                   level = "warning", title = "Insufficient Data")
    return(report)
  }
  if (any(vals != floor(vals)) || any(vals < 0.0) || any(vals > n_trials)) {
    report$callout("invalid_discrete", sprintf("Variable '%s' must contain integer counts in [0, %d].", var_label, n_trials),
                   level = "warning", title = "Invalid Binomial Data")
    return(report)
  }
  if (n < 2L || diff(range(vals)) == 0.0) {
    report$callout("insufficient_data",
                   sprintf("Variable '%s' needs at least 2 finite observations with non-zero variance.", var_label),
                   level = "warning", title = "Insufficient Data")
    return(report)
  }

  .dist_emit_summary_and_moments(report, summary_res, var_label, opts$summary, opts$moments)

  if (isTRUE(opts$histogram)) {
    ks <- seq.int(as.integer(min(vals)), as.integer(max(vals)))
    cnts <- vapply(ks, function(k) sum(vals == k), integer(1L))
    b_spec <- jaspGraphsNg::jg_frequency_bar(
      categories     = as.character(ks),
      counts         = cnts / n,
      category_order = as.character(ks),
      category_label = var_label,
      y_label        = sprintf("Rel. Freq (%s)", var_label),
      width          = 500L,
      height         = 300L
    )
    report$plot("plots/empirical_barplot", "Bar Plot", b_spec, width = 500L, height = 300L)
  }

  if (isTRUE(opts$ecdf)) {
    report$plot("plots/empirical_ecdf", "Empirical Cumulative Distribution",
                .lst_vl_ecdf(vals, var_label), width = 500L, height = 300L)
  }

  any_fit <- any(
    isTRUE(opts$est_pmf), isTRUE(opts$est_pdf), isTRUE(opts$qqplot),
    isTRUE(opts$est_cdf), isTRUE(opts$ppplot), isTRUE(opts$chi_square)
  )
  if ((isTRUE(opts$method_mle) || any_fit) && n_trials > 0L) {
    mle <- .step_binomial_mle(vinfo$view, vinfo$col, n_trials, opts$ci_interval_interval)
    p_hat <- mle$prob
    .dist_emit_mle_table(
      report, mle$rows, opts,
      footnotes = list(
        jaspNg::jasp_footnote("fixed_n", sprintf("Parameter n was fixed at value %d.", n_trials)),
        jaspNg::jasp_footnote("delta_method", "Standard errors and confidence intervals were calculated using the delta method.")
      )
    )

    if (isTRUE(opts$chi_square)) {
      csq <- .step_binomial_chi_square(vinfo$view, vinfo$col, n_trials, p_hat)
      report$table(
        "fit_statistics",
        "Fit Statistics",
        columns = list(
          jaspNg::jasp_col("test",      "Test",      "string"),
          jaspNg::jasp_col("statistic", "Statistic", "number"),
          jaspNg::jasp_col("pvalue",    "p",         "pvalue")
        ),
        rows = list(list(
          test      = "Chi-square",
          statistic = unname(as.numeric(csq[["statistic"]])),
          pvalue    = unname(as.numeric(csq[["p.value"]]))
        ))
      )
    }

    if (isTRUE(opts$est_pmf) || isTRUE(opts$est_pdf)) {
      ks <- seq.int(as.integer(min(vals)), as.integer(max(vals)))
      emp_p <- vapply(ks, function(k) sum(vals == k) / n, numeric(1L))
      pmf_fit <- jaspGraphsNg::jg_distribution_plot(
        x              = as.numeric(ks),
        y              = stats::dbinom(ks, size = n_trials, prob = p_hat),
        type           = "discrete",
        curve_label    = "Theoretical PMF",
        x_label        = var_label,
        y_label        = "Probability Mass",
        empirical_df   = data.frame(x = as.numeric(ks), y = emp_p),
        empirical_type = "bar",
        x_domain       = c(min(ks) - 0.5, max(ks) + 0.5),
        width          = 500L,
        height         = 300L
      )
      report$plot("plots/fit_pmf", "Histogram vs. Theoretical PMF", pmf_fit, width = 500L, height = 300L)
    }

    if (isTRUE(opts$qqplot)) {
      qq_spec <- .lst_vl_qq(vals, rids, theo_q_fn = function(p) stats::qbinom(p, size = n_trials, prob = p_hat))
      report$plot("plots/fit_qq", "Q-Q Plot", qq_spec, width = 460L, height = 320L)
    }

    if (isTRUE(opts$est_cdf)) {
      ks_cdf <- seq.int(0L, n_trials)
      report$plot("plots/fit_cdf", "Empirical vs. Theoretical CDF",
                  .lst_vl_ecdf(vals, var_label, fitted_x = as.numeric(ks_cdf),
                               fitted_y = stats::pbinom(ks_cdf, size = n_trials, prob = p_hat)),
                  width = 500L, height = 300L)
    }

    if (isTRUE(opts$ppplot)) {
      pp_spec <- .lst_vl_pp(vals, rids, cdf_fn = function(q) stats::pbinom(q, size = n_trials, prob = p_hat))
      report$plot("plots/fit_pp", "P-P Plot", pp_spec, width = 460L, height = 320L)
    }
  }

  report
}
