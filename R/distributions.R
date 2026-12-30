# Normal and Binomial Distribution demonstrations (`LSTnormDist`, `LSTbinomDist`).
# Hybrid `input_mode = "multi"` so both 0-input (`datasets = list()`) and
# open D11-encoded datasets (`datasets = list(main = ds)`) work seamlessly.

# ── Option Schemas ───────────────────────────────────────────────────────────

LSTNormDistOptions <- jaspNg::jasp_options(
  parametrization       = jaspNg::opt_enum(c("sigma2", "sigma", "tau", "kappa"), default = "sigma2"),
  mu                    = jaspNg::opt_number(default = 0.0),
  var_value             = jaspNg::opt_number(default = 1.0, alias = "varValue"),
  explanatory_text      = jaspNg::opt_bool(default = FALSE),
  pars_support_moments  = jaspNg::opt_bool(default = FALSE),
  formulas              = jaspNg::opt_bool(default = FALSE),
  plot_pdf              = jaspNg::opt_bool(default = TRUE, alias = "plotPDF"),
  plot_cdf              = jaspNg::opt_bool(default = FALSE, alias = "plotCDF"),
  plot_qf               = jaspNg::opt_bool(default = FALSE, alias = "plotQF"),
  # LDOptions
  min_x                 = jaspNg::opt_number(default = -3.0, alias = "min_x"),
  max_x                 = jaspNg::opt_number(default = 3.0, alias = "max_x"),
  highlight_density     = jaspNg::opt_bool(default = FALSE),
  highlight_probability = jaspNg::opt_bool(default = FALSE),
  highlight_type        = jaspNg::opt_enum(c("minmax", "lower", "upper"), default = "minmax"),
  min                   = jaspNg::opt_number(default = 0.0),
  max                   = jaspNg::opt_number(default = 1.0),
  lower_max             = jaspNg::opt_number(default = 0.0, alias = "lower_max"),
  upper_min             = jaspNg::opt_number(default = 0.0, alias = "upper_min"),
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
  kolmogorov_smirnov    = jaspNg::opt_bool(default = FALSE),
  cramer_von_misses     = jaspNg::opt_bool(default = FALSE),
  anderson_darling      = jaspNg::opt_bool(default = FALSE),
  lillienfors           = jaspNg::opt_bool(default = FALSE),
  shapiro_wilk          = jaspNg::opt_bool(default = FALSE),
  shapiro_francia       = jaspNg::opt_bool(default = FALSE),
  # Extras
  seed                  = jaspNg::opt_int(default = 1L),
  plot_width            = jaspNg::opt_int(default = 480L),
  plot_height           = jaspNg::opt_int(default = 320L)
)

LSTBinomDistOptions <- jaspNg::jasp_options(
  prob                  = jaspNg::opt_number(default = 0.5, min = 0.0, max = 1.0),
  size                  = jaspNg::opt_int(default = 10L, min = 0L),
  explanatory_text      = jaspNg::opt_bool(default = FALSE),
  pars_support_moments  = jaspNg::opt_bool(default = FALSE),
  formulas              = jaspNg::opt_bool(default = FALSE),
  plot_pmf              = jaspNg::opt_bool(default = TRUE, alias = "plotPMF"),
  plot_cmf              = jaspNg::opt_bool(default = FALSE, alias = "plotCMF"),
  min_x                 = jaspNg::opt_number(default = 0.0, alias = "min_x"),
  max_x                 = jaspNg::opt_number(default = 10.0, alias = "max_x"),
  highlight_density     = jaspNg::opt_bool(default = FALSE),
  highlight_probability = jaspNg::opt_bool(default = FALSE),
  min                   = jaspNg::opt_int(default = 0L, min = 0L),
  max                   = jaspNg::opt_int(default = 10L, min = 0L),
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
  est_pmf               = jaspNg::opt_bool(default = FALSE, alias = "estPMF"),
  est_pdf               = jaspNg::opt_bool(default = FALSE, alias = "estPDF"),
  qqplot                = jaspNg::opt_bool(default = FALSE),
  qq_plot_ci            = jaspNg::opt_bool(default = FALSE, alias = "qqPlotCi"),
  qq_plot_ci_level      = jaspNg::opt_ci(default = 0.95, alias = "qqPlotCiLevel"),
  est_cdf               = jaspNg::opt_bool(default = FALSE, alias = "estCDF"),
  ppplot                = jaspNg::opt_bool(default = FALSE),
  pp_plot_ci            = jaspNg::opt_bool(default = FALSE, alias = "ppPlotCi"),
  pp_plot_ci_level      = jaspNg::opt_ci(default = 0.95, alias = "ppPlotCiLevel"),
  chi_square            = jaspNg::opt_bool(default = FALSE),
  # Extras
  seed                  = jaspNg::opt_int(default = 1L),
  plot_width            = jaspNg::opt_int(default = 480L),
  plot_height           = jaspNg::opt_int(default = 320L)
)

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
  df <- view$to_data_frame(include_row_id = TRUE)
  vals <- jaspNg::jasp_to_numeric(df[[col]])
  rids <- as.integer(df[["__row_id"]])
  keep <- is.finite(vals)
  vals <- as.numeric(vals[keep])
  rids <- rids[keep]
  n <- length(vals)
  if (n == 0L) {
    return(list(n = 0L, values = numeric(0), row_ids = integer(0)))
  }
  mu <- jaspStatsNg::js_safe_mean(vals)
  v <- if (n > 1L) jaspStatsNg::js_safe_var(vals) else NaN
  s <- if (n > 1L) jaspStatsNg::js_safe_std(vals) else NaN
  qs <- unname(stats::quantile(vals, probs = c(0.25, 0.5, 0.75), type = 7, names = FALSE))
  centered <- vals - mu
  m_max <- max(1L, as.integer(moments_up_to))
  moments_rows <- lapply(seq_len(m_max), function(k) {
    raw_m <- suppressWarnings(mean(vals^k))
    cen_m <- if (k == 1L) mu else suppressWarnings(mean(centered^k))
    list(moment = as.integer(k), raw = as.numeric(raw_m), central = as.numeric(cen_m))
  })
  list(
    n          = as.integer(n),
    values     = vals,
    row_ids    = rids,
    mean       = as.numeric(mu),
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
  df <- view$to_data_frame()
  vals <- jaspNg::jasp_to_numeric(df[[col]])
  vals <- as.numeric(vals[is.finite(vals)])
  n <- length(vals)
  df_n <- n - 1L
  p_lo <- (1.0 - ci_level) / 2.0
  p_hi <- 1.0 - p_lo

  var_sample <- jaspStatsNg::js_safe_var(vals)
  chi_lo <- stats::qchisq(p_lo, df = df_n)
  chi_hi <- stats::qchisq(p_hi, df = df_n)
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
  t_crit <- stats::qt(p_hi, df = df_n)
  mu_ci <- c(mu_hat - t_crit * mu_se, mu_hat + t_crit * mu_se)

  scale_row <- if (identical(parametrization, "sigma2")) {
    list(
      par      = "sigma2",
      parName  = "\u03C3\u00B2",
      estimate = sigma2,
      se       = sigma2 * sqrt(2.0 / se_scale),
      lower    = sigma2_ci[1L],
      upper    = sigma2_ci[2L]
    )
  } else if (identical(parametrization, "sigma")) {
    list(
      par      = "sigma",
      parName  = "\u03C3",
      estimate = sqrt(sigma2),
      se       = sqrt(sigma2 / (2.0 * se_scale)),
      lower    = sqrt(sigma2_ci[1L]),
      upper    = sqrt(sigma2_ci[2L])
    )
  } else if (identical(parametrization, "tau")) {
    list(
      par      = "tau",
      parName  = "\u03C4",
      estimate = 1.0 / sigma2,
      se       = sqrt(2.0 / se_scale) / sigma2,
      lower    = 1.0 / sigma2_ci[2L],
      upper    = 1.0 / sigma2_ci[1L]
    )
  } else {
    list(
      par      = "kappa",
      parName  = "\u03BA",
      estimate = 1.0 / sqrt(sigma2),
      se       = 1.0 / sqrt(2.0 * sigma2 * se_scale),
      lower    = 1.0 / sqrt(sigma2_ci[2L]),
      upper    = 1.0 / sqrt(sigma2_ci[1L])
    )
  }

  loc_row <- list(
    par      = "mu",
    parName  = "\u03BC",
    estimate = mu_hat,
    se       = mu_se,
    lower    = mu_ci[1L],
    upper    = mu_ci[2L]
  )
  list(mu = mu_hat, sd = sqrt(sigma2), rows = list(loc_row, scale_row))
}

.step_normal_fit_tests <- jaspNg::jasp_step(cache = "auto") %jasp% function(view, col, mu_hat, sd_hat) {
  df <- view$to_data_frame()
  vals <- jaspNg::jasp_to_numeric(df[[col]])
  vals <- as.numeric(vals[is.finite(vals)])
  list(
    kolmogorovSmirnov = .lst_ks_norm_test(vals, mu_hat, sd_hat),
    cramerVonMisses   = .lst_cvm_norm_test(vals, mu_est = mu_hat, sd_est = sd_hat),
    andersonDarling   = .lst_ad_norm_test(vals, mu_est = mu_hat, sd_est = sd_hat),
    lillienfors       = .lst_lilliefors(vals),
    shapiroWilk       = .lst_shapiro_wilk(vals),
    shapiroFrancia    = .lst_shapiro_francia(vals)
  )
}

.step_binomial_mle <- jaspNg::jasp_step(cache = "auto") %jasp% function(view, col, size, ci_level) {
  df <- view$to_data_frame()
  vals <- jaspNg::jasp_to_numeric(df[[col]])
  vals <- as.numeric(vals[is.finite(vals)])
  n_obs <- length(vals)
  total_trials <- n_obs * as.numeric(size)
  p_hat <- max(0.0, min(1.0, sum(vals) / total_trials))
  se <- sqrt(max(0.0, p_hat * (1.0 - p_hat) / total_trials))
  z <- stats::qnorm(1.0 - (1.0 - ci_level) / 2.0)
  list(
    prob = p_hat,
    rows = list(list(
      par      = "prob",
      parName  = "p",
      estimate = p_hat,
      se       = se,
      lower    = p_hat - z * se,
      upper    = p_hat + z * se
    ))
  )
}

.step_binomial_chi_square <- jaspNg::jasp_step(cache = "auto") %jasp% function(view, col, size, p_hat) {
  df <- view$to_data_frame()
  vals <- as.integer(round(jaspNg::jasp_to_numeric(df[[col]])))
  vals <- vals[is.finite(vals)]
  tab <- table(vals)
  if (length(tab) < 2L) return(c(statistic = NaN, p.value = NaN))
  ks <- as.integer(names(tab))
  obs <- as.numeric(tab)
  probs <- stats::dbinom(ks, size = as.integer(size), prob = p_hat)
  psum <- sum(probs)
  if (!is.finite(psum) || psum <= 0.0) return(c(statistic = NaN, p.value = NaN))
  probs <- probs / psum
  if (any(probs <= 0.0)) return(c(statistic = NaN, p.value = NaN))
  res <- suppressWarnings(tryCatch(
    stats::chisq.test(x = obs, p = probs),
    error = function(e) NULL
  ))
  if (is.null(res)) return(c(statistic = NaN, p.value = NaN))
  c(statistic = unname(as.numeric(res$statistic)), p.value = unname(as.numeric(res$p.value)))
}

# ── Distribution Plot Helpers (Vega-Lite v6 via jaspGraphsNg) ────────────────

.dist_highlight_bounds <- function(highlight_type, lo_x, hi_x, hl_min, hl_max, lower_max, upper_min) {
  if (identical(highlight_type, "minmax")) {
    c(min(hl_min, hl_max), max(hl_min, hl_max))
  } else if (identical(highlight_type, "lower")) {
    c(lo_x, lower_max)
  } else {
    c(upper_min, hi_x)
  }
}

.dist_build_normal_pdf <- function(mu, sd, opts) {
  lo_x <- min(opts$min_x, opts$max_x)
  hi_x <- max(opts$min_x, opts$max_x)
  if (hi_x == lo_x) hi_x <- lo_x + 1.0
  xs <- seq(lo_x, hi_x, length.out = 240L)
  ys <- stats::dnorm(xs, mean = mu, sd = sd)
  x_title <- "x"
  y_title <- "Density"
  x_dom <- jaspGraphsNg::vl_scale(domain = as.list(c(lo_x, hi_x)))

  curve_df <- data.frame(x = xs, y = ys)
  curve <- jaspGraphsNg::vl_chart(curve_df) |>
    jaspGraphsNg::vl_mark_line(strokeWidth = 2.0, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x       = jaspGraphsNg::vl_q("x", title = x_title, scale = x_dom),
      y       = jaspGraphsNg::vl_q("y", title = y_title, scale = jaspGraphsNg::vl_scale(zero = TRUE)),
      tooltip = list(
        jaspGraphsNg::vl_tooltip("x:Q", format = ".3f", title = "x"),
        jaspGraphsNg::vl_tooltip("y:Q", format = ".4f", title = y_title)
      )
    )

  layers <- list()
  bounds <- .dist_highlight_bounds(
    opts$highlight_type, lo_x, hi_x, opts$min, opts$max, opts$lower_max, opts$upper_min
  )
  hl_lo <- bounds[1L]
  hl_hi <- bounds[2L]

  if (isTRUE(opts$highlight_probability)) {
    cdf_lo <- if (identical(opts$highlight_type, "lower")) -Inf else hl_lo
    cdf_hi <- if (identical(opts$highlight_type, "upper")) Inf else hl_hi
    prob_val <- stats::pnorm(cdf_hi, mean = mu, sd = sd) - stats::pnorm(cdf_lo, mean = mu, sd = sd)
    s_lo <- max(lo_x, min(hi_x, hl_lo))
    s_hi <- max(lo_x, min(hi_x, hl_hi))
    if (s_hi > s_lo) {
      sx <- seq(s_lo, s_hi, length.out = 140L)
      sy <- stats::dnorm(sx, mean = mu, sd = sd)
      layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(data.frame(x = sx, y = sy)) |>
        jaspGraphsNg::vl_mark_area(opacity = 0.35, clip = TRUE) |>
        jaspGraphsNg::vl_encode(
          x = jaspGraphsNg::vl_q("x", title = x_title, scale = x_dom),
          y = jaspGraphsNg::vl_q("y", title = y_title)
        )
      w_sum <- sum(sy)
      x_mid <- if (w_sum > 0.0) sum(sx * sy) / w_sum else 0.5 * (s_lo + s_hi)
      y_mid <- max(stats::dnorm(x_mid, mean = mu, sd = sd) * 0.4, 0.05 * max(ys))
      lbl_df <- data.frame(x = x_mid, y = y_mid, label = sprintf("P = %.3f", prob_val))
      layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(lbl_df) |>
        jaspGraphsNg::vl_mark_text(fontSize = 12, fontWeight = "bold", clip = TRUE) |>
        jaspGraphsNg::vl_encode(
          x    = jaspGraphsNg::vl_q("x", title = x_title, scale = x_dom),
          y    = jaspGraphsNg::vl_q("y", title = y_title),
          text = jaspGraphsNg::vl_text("label")
        )
    }
  }

  layers[[length(layers) + 1L]] <- curve

  if (isTRUE(opts$highlight_density)) {
    pts_x <- if (identical(opts$highlight_type, "minmax")) {
      if (hl_lo != hl_hi) c(hl_lo, hl_hi) else hl_lo
    } else if (identical(opts$highlight_type, "lower")) {
      opts$lower_max
    } else {
      opts$upper_min
    }
    pts_y <- stats::dnorm(pts_x, mean = mu, sd = sd)
    pts_df <- data.frame(
      x     = as.numeric(pts_x),
      y     = as.numeric(pts_y),
      y0    = rep(0.0, length(pts_x)),
      label = sprintf("f(%.2f) = %.3f", pts_x, pts_y)
    )
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(pts_df) |>
      jaspGraphsNg::vl_mark_rule(strokeDash = c(4, 3), strokeWidth = 1.4, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x  = jaspGraphsNg::vl_q("x", title = x_title, scale = x_dom),
        y  = jaspGraphsNg::vl_q("y0", title = y_title),
        y2 = jaspGraphsNg::vl_field("y")
      )
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(pts_df) |>
      jaspGraphsNg::vl_mark_point(filled = TRUE, size = 80, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x       = jaspGraphsNg::vl_q("x", title = x_title, scale = x_dom),
        y       = jaspGraphsNg::vl_q("y", title = y_title),
        tooltip = list(
          jaspGraphsNg::vl_tooltip("x:Q", format = ".3f", title = "x"),
          jaspGraphsNg::vl_tooltip("y:Q", format = ".4f", title = "Density")
        )
      )
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(pts_df) |>
      jaspGraphsNg::vl_mark_text(dy = -10, fontSize = 11, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x    = jaspGraphsNg::vl_q("x", title = x_title, scale = x_dom),
        y    = jaspGraphsNg::vl_q("y", title = y_title),
        text = jaspGraphsNg::vl_text("label")
      )
  }

  if (length(layers) == 1L) {
    return(curve |> jaspGraphsNg::vl_properties(width = 520L, height = 300L))
  }
  do.call(jaspGraphsNg::vl_layer, layers) |>
    jaspGraphsNg::vl_properties(width = 520L, height = 300L)
}

.dist_build_normal_cdf <- function(mu, sd, opts) {
  lo_x <- min(opts$min_x, opts$max_x)
  hi_x <- max(opts$min_x, opts$max_x)
  if (hi_x == lo_x) hi_x <- lo_x + 1.0
  xs <- seq(lo_x, hi_x, length.out = 240L)
  ys <- stats::pnorm(xs, mean = mu, sd = sd)
  x_title <- "x"
  y_title <- "Probability P(X <= x)"
  x_dom <- jaspGraphsNg::vl_scale(domain = as.list(c(lo_x, hi_x)))
  y_dom <- jaspGraphsNg::vl_scale(domain = as.list(c(0.0, 1.0)))

  curve <- jaspGraphsNg::vl_chart(data.frame(x = xs, y = ys)) |>
    jaspGraphsNg::vl_mark_line(strokeWidth = 2.0, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x       = jaspGraphsNg::vl_q("x", title = x_title, scale = x_dom),
      y       = jaspGraphsNg::vl_q("y", title = y_title, scale = y_dom),
      tooltip = list(
        jaspGraphsNg::vl_tooltip("x:Q", format = ".3f", title = "x"),
        jaspGraphsNg::vl_tooltip("y:Q", format = ".4f", title = y_title)
      )
    )

  layers <- list(curve)
  bounds <- .dist_highlight_bounds(
    opts$highlight_type, lo_x, hi_x, opts$min, opts$max, opts$lower_max, opts$upper_min
  )
  pts_x <- if (identical(opts$highlight_type, "minmax")) {
    if (bounds[1L] != bounds[2L]) bounds else bounds[1L]
  } else if (identical(opts$highlight_type, "lower")) {
    opts$lower_max
  } else {
    opts$upper_min
  }

  if (isTRUE(opts$highlight_probability) || isTRUE(opts$highlight_density)) {
    pts_cdf <- stats::pnorm(pts_x, mean = mu, sd = sd)
    pts_pdf <- stats::dnorm(pts_x, mean = mu, sd = sd)
    lbls <- if (isTRUE(opts$highlight_density)) {
      sprintf("F=%.3f (f=%.3f)", pts_cdf, pts_pdf)
    } else {
      sprintf("F=%.3f", pts_cdf)
    }
    pts_df <- data.frame(
      x     = as.numeric(pts_x),
      y     = as.numeric(pts_cdf),
      y0    = rep(0.0, length(pts_x)),
      x0    = rep(lo_x, length(pts_x)),
      label = lbls
    )
    if (isTRUE(opts$highlight_probability)) {
      layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(pts_df) |>
        jaspGraphsNg::vl_mark_rule(strokeDash = c(4, 3), strokeWidth = 1.2, clip = TRUE) |>
        jaspGraphsNg::vl_encode(
          x  = jaspGraphsNg::vl_q("x", title = x_title, scale = x_dom),
          y  = jaspGraphsNg::vl_q("y0", title = y_title, scale = y_dom),
          y2 = jaspGraphsNg::vl_field("y")
        )
      layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(pts_df) |>
        jaspGraphsNg::vl_mark_rule(strokeDash = c(4, 3), strokeWidth = 1.2, clip = TRUE) |>
        jaspGraphsNg::vl_encode(
          x  = jaspGraphsNg::vl_q("x0", title = x_title, scale = x_dom),
          x2 = jaspGraphsNg::vl_field("x"),
          y  = jaspGraphsNg::vl_q("y", title = y_title, scale = y_dom)
        )
    }
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(pts_df) |>
      jaspGraphsNg::vl_mark_point(filled = TRUE, size = 80, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x       = jaspGraphsNg::vl_q("x", title = x_title, scale = x_dom),
        y       = jaspGraphsNg::vl_q("y", title = y_title, scale = y_dom),
        tooltip = list(
          jaspGraphsNg::vl_tooltip("x:Q", format = ".3f", title = "x"),
          jaspGraphsNg::vl_tooltip("y:Q", format = ".4f", title = y_title)
        )
      )
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(pts_df) |>
      jaspGraphsNg::vl_mark_text(dx = 6, dy = -8, align = "left", fontSize = 11, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x    = jaspGraphsNg::vl_q("x", title = x_title, scale = x_dom),
        y    = jaspGraphsNg::vl_q("y", title = y_title, scale = y_dom),
        text = jaspGraphsNg::vl_text("label")
      )
  }

  if (length(layers) == 1L) {
    return(curve |> jaspGraphsNg::vl_properties(width = 520L, height = 300L))
  }
  do.call(jaspGraphsNg::vl_layer, layers) |>
    jaspGraphsNg::vl_properties(width = 520L, height = 300L)
}

.dist_build_normal_qf <- function(mu, sd, opts) {
  lo_x <- min(opts$min_x, opts$max_x)
  hi_x <- max(opts$min_x, opts$max_x)
  if (hi_x == lo_x) hi_x <- lo_x + 1.0
  p_lo <- max(1e-6, min(1.0 - 1e-6, stats::pnorm(lo_x, mean = mu, sd = sd)))
  p_hi <- max(1e-6, min(1.0 - 1e-6, stats::pnorm(hi_x, mean = mu, sd = sd)))
  if (p_hi <= p_lo) {
    p_lo <- 0.001
    p_hi <- 0.999
  }
  ps <- seq(p_lo, p_hi, length.out = 200L)
  qs <- stats::qnorm(ps, mean = mu, sd = sd)
  jaspGraphsNg::vl_chart(data.frame(p = ps, q = qs)) |>
    jaspGraphsNg::vl_mark_line(strokeWidth = 2.0, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x       = jaspGraphsNg::vl_q("p", title = "Probability P(X <= x)",
                                   scale = jaspGraphsNg::vl_scale(domain = as.list(c(0.0, 1.0)))),
      y       = jaspGraphsNg::vl_q("q", title = "x",
                                   scale = jaspGraphsNg::vl_scale(domain = as.list(c(lo_x, hi_x)))),
      tooltip = list(
        jaspGraphsNg::vl_tooltip("p:Q", format = ".3f", title = "p"),
        jaspGraphsNg::vl_tooltip("q:Q", format = ".3f", title = "Quantile x")
      )
    ) |>
    jaspGraphsNg::vl_properties(width = 520L, height = 300L)
}

.dist_build_binomial_pmf <- function(opts) {
  n_trials <- as.integer(opts$size)
  lo_k <- max(0L, as.integer(floor(min(opts$min_x, opts$max_x))))
  hi_k <- min(n_trials, as.integer(ceiling(max(opts$min_x, opts$max_x))))
  if (hi_k < lo_k) {
    lo_k <- 0L
    hi_k <- n_trials
  }
  ks <- seq.int(lo_k, hi_k)
  pmf <- stats::dbinom(ks, size = n_trials, prob = opts$prob)
  hl_lo <- min(as.integer(opts$min), as.integer(opts$max))
  hl_hi <- max(as.integer(opts$min), as.integer(opts$max))

  status <- vapply(ks, function(k) {
    if (isTRUE(opts$highlight_probability) && k >= hl_lo && k <= hl_hi) {
      "Highlighted Interval"
    } else if (isTRUE(opts$highlight_density) && (k == hl_lo || k == hl_hi)) {
      "Selected Point"
    } else {
      "Mass"
    }
  }, character(1L))

  df <- data.frame(k = as.integer(ks), pmf = as.numeric(pmf), status = status)
  has_hl <- any(status != "Mass")
  x_title <- "x"
  y_title <- "Probability P(X = x)"

  bars <- if (has_hl) {
    col_sc <- .lst_vl_color_scale(unique(status))
    jaspGraphsNg::vl_chart(df) |>
      jaspGraphsNg::vl_mark_bar(opacity = 0.85, strokeWidth = 0.8, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x       = jaspGraphsNg::vl_o("k", title = x_title),
        y       = jaspGraphsNg::vl_q("pmf", title = y_title, scale = jaspGraphsNg::vl_scale(zero = TRUE)),
        color   = jaspGraphsNg::vl_n("status", title = "Region",
                                     legend = jaspGraphsNg::vl_legend(title = "Region"),
                                     scale = col_sc),
        tooltip = list(
          jaspGraphsNg::vl_tooltip("k:O", title = "x"),
          jaspGraphsNg::vl_tooltip("pmf:Q", format = ".4f", title = "P(X = x)")
        )
      )
  } else {
    jaspGraphsNg::vl_chart(df) |>
      jaspGraphsNg::vl_mark_bar(opacity = 0.85, strokeWidth = 0.8, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x       = jaspGraphsNg::vl_o("k", title = x_title),
        y       = jaspGraphsNg::vl_q("pmf", title = y_title, scale = jaspGraphsNg::vl_scale(zero = TRUE)),
        tooltip = list(
          jaspGraphsNg::vl_tooltip("k:O", title = "x"),
          jaspGraphsNg::vl_tooltip("pmf:Q", format = ".4f", title = "P(X = x)")
        )
      )
  }

  layers <- list(bars)
  if (isTRUE(opts$highlight_probability)) {
    in_r <- ks[ks >= hl_lo & ks <= hl_hi]
    if (length(in_r) > 0L) {
      in_p <- stats::dbinom(in_r, size = n_trials, prob = opts$prob)
      k_lbl <- in_r[which.max(in_p)]
      y_lbl <- max(in_p) + 0.04 * max(max(pmf), 1e-3)
      lbl_df <- data.frame(k = as.integer(k_lbl), y = y_lbl, label = sprintf("P = %.3f", sum(in_p)))
      layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(lbl_df) |>
        jaspGraphsNg::vl_mark_text(dy = -8, fontSize = 11, fontWeight = "bold", clip = TRUE) |>
        jaspGraphsNg::vl_encode(
          x    = jaspGraphsNg::vl_o("k", title = x_title),
          y    = jaspGraphsNg::vl_q("y", title = y_title),
          text = jaspGraphsNg::vl_text("label")
        )
    }
  }
  if (isTRUE(opts$highlight_density)) {
    pts_k <- sort(unique(c(hl_lo, hl_hi)))
    pts_k <- pts_k[pts_k >= lo_k & pts_k <= hi_k]
    if (length(pts_k) > 0L) {
      pts_y <- stats::dbinom(pts_k, size = n_trials, prob = opts$prob)
      pts_df <- data.frame(k = as.integer(pts_k), y = pts_y, label = sprintf("%.3f", pts_y))
      layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(pts_df) |>
        jaspGraphsNg::vl_mark_text(dy = -10, fontSize = 10, clip = TRUE) |>
        jaspGraphsNg::vl_encode(
          x    = jaspGraphsNg::vl_o("k", title = x_title),
          y    = jaspGraphsNg::vl_q("y", title = y_title),
          text = jaspGraphsNg::vl_text("label")
        )
    }
  }

  if (length(layers) == 1L) {
    return(bars |> jaspGraphsNg::vl_properties(width = 520L, height = 300L))
  }
  spec <- do.call(jaspGraphsNg::vl_layer, layers) |>
    jaspGraphsNg::vl_properties(width = 520L, height = 300L)
  if (has_hl) {
    spec <- spec |>
      jaspGraphsNg::vl_resolve_scale(color = "shared") |>
      jaspGraphsNg::vl_resolve_legend(color = "shared")
  }
  spec
}

.dist_build_binomial_cmf <- function(opts) {
  n_trials <- as.integer(opts$size)
  lo_k <- max(0L, as.integer(floor(min(opts$min_x, opts$max_x))))
  hi_k <- min(n_trials, as.integer(ceiling(max(opts$min_x, opts$max_x))))
  if (hi_k < lo_k) {
    lo_k <- 0L
    hi_k <- n_trials
  }
  ks <- seq.int(lo_k, hi_k)
  cmf <- stats::pbinom(ks, size = n_trials, prob = opts$prob)
  hl_lo <- min(as.integer(opts$min), as.integer(opts$max))
  hl_hi <- max(as.integer(opts$min), as.integer(opts$max))
  has_hl <- isTRUE(opts$highlight_probability) || isTRUE(opts$highlight_density)
  hl_keys <- if (has_hl) unique(c(hl_lo, hl_hi)) else integer(0)
  status <- ifelse(ks %in% hl_keys, "Selected", "CDF")

  df <- data.frame(k = as.integer(ks), cmf = as.numeric(cmf), status = status)
  x_title <- "x"
  y_title <- "Probability P(X <= x)"
  y_dom <- jaspGraphsNg::vl_scale(domain = as.list(c(0.0, 1.0)))

  bars <- if (has_hl) {
    col_sc <- .lst_vl_color_scale(unique(status))
    jaspGraphsNg::vl_chart(df) |>
      jaspGraphsNg::vl_mark_bar(opacity = 0.85, strokeWidth = 0.8, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x       = jaspGraphsNg::vl_o("k", title = x_title),
        y       = jaspGraphsNg::vl_q("cmf", title = y_title, scale = y_dom),
        color   = jaspGraphsNg::vl_n("status", title = "Region",
                                     legend = jaspGraphsNg::vl_legend(title = "Region"),
                                     scale = col_sc),
        tooltip = list(
          jaspGraphsNg::vl_tooltip("k:O", title = "x"),
          jaspGraphsNg::vl_tooltip("cmf:Q", format = ".4f", title = "P(X <= x)")
        )
      )
  } else {
    jaspGraphsNg::vl_chart(df) |>
      jaspGraphsNg::vl_mark_bar(opacity = 0.85, strokeWidth = 0.8, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x       = jaspGraphsNg::vl_o("k", title = x_title),
        y       = jaspGraphsNg::vl_q("cmf", title = y_title, scale = y_dom),
        tooltip = list(
          jaspGraphsNg::vl_tooltip("k:O", title = "x"),
          jaspGraphsNg::vl_tooltip("cmf:Q", format = ".4f", title = "P(X <= x)")
        )
      )
  }

  layers <- list(bars)
  if (isTRUE(opts$highlight_probability)) {
    pts_k <- sort(hl_keys[hl_keys >= lo_k & hl_keys <= hi_k])
    if (length(pts_k) > 0L) {
      pts_y <- stats::pbinom(pts_k, size = n_trials, prob = opts$prob)
      lbl_df <- data.frame(k = as.integer(pts_k), y = pts_y, label = sprintf("%.2f", pts_y))
      layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(lbl_df) |>
        jaspGraphsNg::vl_mark_text(dy = -8, fontSize = 10, clip = TRUE) |>
        jaspGraphsNg::vl_encode(
          x    = jaspGraphsNg::vl_o("k", title = x_title),
          y    = jaspGraphsNg::vl_q("y", title = y_title, scale = y_dom),
          text = jaspGraphsNg::vl_text("label")
        )
    }
  }

  if (length(layers) == 1L) {
    return(bars |> jaspGraphsNg::vl_properties(width = 520L, height = 300L))
  }
  spec <- do.call(jaspGraphsNg::vl_layer, layers) |>
    jaspGraphsNg::vl_properties(width = 520L, height = 300L)
  if (has_hl) {
    spec <- spec |>
      jaspGraphsNg::vl_resolve_scale(color = "shared") |>
      jaspGraphsNg::vl_resolve_legend(color = "shared")
  }
  spec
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

# ── Analysis 1: LSTnormDist ──────────────────────────────────────────────────

#' Normal Distribution Demonstration (NEO R NG).
#' @export
LSTnormDist <- jaspNg::jasp_analysis(
  "LSTnormDist",
  options    = LSTNormDistOptions,
  input_mode = "multi"
) %jasp% function(datasets, opts) {
  report <- jaspNg::jasp_report()
  data <- .lst_first_dataset(datasets)

  if (!is.finite(opts$var_value) || opts$var_value <= 0.0) {
    report$callout(
      "invalid_params",
      "Scale/variance/precision parameter must be strictly positive.",
      level = "warning",
      title = "Invalid Parameter"
    )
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
    report$plot("plots/pdf", "Density Plot (PDF)", .dist_build_normal_pdf(opts$mu, sd_val, opts),
                width = 520L, height = 300L)
  }
  if (isTRUE(opts$plot_cdf)) {
    report$plot("plots/cdf", "Cumulative Probability Plot (CDF)", .dist_build_normal_cdf(opts$mu, sd_val, opts),
                width = 520L, height = 300L)
  }
  if (isTRUE(opts$plot_qf)) {
    report$plot("plots/qf", "Quantile Plot (QF)", .dist_build_normal_qf(opts$mu, sd_val, opts),
                width = 520L, height = 300L)
  }
  if (isTRUE(opts$formulas) && (isTRUE(opts$plot_pdf) || isTRUE(opts$plot_cdf) || isTRUE(opts$plot_qf))) {
    report$text(
      "formulas_text",
      sprintf(
        "**Normal Distribution Formula**\n\nf(x; \u03BC=%.4g, \u03C3=%.4g) = (2\u03C0\u03C3\u00B2)\u207B\u00BD exp(-(x - \u03BC)\u00B2 / (2\u03C3\u00B2))",
        opts$mu, sd_val
      ),
      title = "Formula"
    )
  }

  # Optional random sample export (output_column into active dataset or output_dataset when 0-input)
  new_var <- trimws(as.character(opts$new_variable_name %||% ""))
  if (nzchar(new_var)) {
    eff_seed <- abs(as.integer(opts$seed)) + if (isTRUE(opts$simulate_now)) 1000L else 0L
    if (!is.null(data) && data$num_rows > 0L) {
      n_base <- as.integer(data$base_rows %||% data$num_rows)
      n_gen <- if (opts$sample_size > 0L) min(max(1L, as.integer(opts$sample_size)), n_base) else n_base
      draws <- jaspNg::jasp_with_optional_seed(TRUE, eff_seed, stats::rnorm(n_gen, mean = opts$mu, sd = sd_val))
      rids <- if (n_gen != n_base) seq.int(0L, n_gen - 1L) else NULL
      report$output_column(
        key         = "simulated_normal",
        name        = new_var,
        values      = draws,
        target      = data,
        column_type = "scale",
        row_ids     = rids,
        description = sprintf("Simulated Normal(mu=%.4g, sd=%.4g) sample", opts$mu, sd_val)
      )
    } else {
      n_gen <- if (opts$sample_size > 0L) max(1L, as.integer(opts$sample_size)) else 100L
      draws <- jaspNg::jasp_with_optional_seed(TRUE, eff_seed, stats::rnorm(n_gen, mean = opts$mu, sd = sd_val))
      df_out <- stats::setNames(data.frame(draws), new_var)
      report$output_dataset(
        key          = "simulated_normal_dataset",
        title        = sprintf("Normal Distribution (%s)", new_var),
        data         = df_out,
        description  = sprintf("Simulated %d-row Normal(mu=%.4g, sd=%.4g) sample.", n_gen, opts$mu, sd_val),
        column_types = stats::setNames("scale", new_var),
        commit       = "manual"
      )
    }
  }

  # Optional dataset variable analysis
  if (!.lst_null_or_empty(opts$variable)) {
    col <- as.character(opts$variable)[1L]
    if (is.null(data) || !(col %in% data$columns)) {
      report$callout(
        "missing_var",
        sprintf("Selected variable '%s' was not found in the active dataset.", jaspNg::jasp_decode(col)),
        level = "warning",
        title = "Missing Variable"
      )
      return(report)
    }

    view <- data$select(col)
    var_label <- view$display_name(col)
    summary_res <- .step_dist_sample_summary(view, col, opts$moments_up_to)
    vals <- summary_res$values
    rids <- summary_res$row_ids
    n <- summary_res$n

    if (n < 2L || diff(range(vals)) == 0.0) {
      report$callout(
        "insufficient_data",
        sprintf("Variable '%s' needs at least 2 finite observations with non-zero variance.", var_label),
        level = "warning",
        title = "Insufficient Data"
      )
      return(report)
    }

    .dist_emit_summary_and_moments(report, summary_res, var_label, opts$summary, opts$moments)

    if (isTRUE(opts$histogram)) {
      edges <- .lst_histogram_edges(vals, bin_width_type = "manual", manual_bins = opts$histogram_bins, use_pretty = FALSE)
      h <- .lst_with_null_device(graphics::hist(vals, breaks = edges, plot = FALSE, right = FALSE))
      hist_df <- data.frame(
        bin_start = as.numeric(h$breaks[-length(h$breaks)]),
        bin_end   = as.numeric(h$breaks[-1L]),
        rel_freq  = as.numeric(h$counts) / n,
        count     = as.integer(h$counts)
      )
      h_spec <- jaspGraphsNg::vl_chart(hist_df) |>
        jaspGraphsNg::vl_mark_bar(opacity = 0.82, strokeWidth = 0.6, clip = TRUE) |>
        jaspGraphsNg::vl_encode(
          x       = jaspGraphsNg::vl_q("bin_start", bin = list(binned = TRUE), title = var_label),
          x2      = jaspGraphsNg::vl_field("bin_end"),
          y       = jaspGraphsNg::vl_q("rel_freq", title = sprintf("Rel. Freq (%s in bin)", var_label),
                                       scale = jaspGraphsNg::vl_scale(zero = TRUE)),
          tooltip = list(
            jaspGraphsNg::vl_tooltip("bin_start:Q", format = ".3f", title = "Bin Start"),
            jaspGraphsNg::vl_tooltip("bin_end:Q", format = ".3f", title = "Bin End"),
            jaspGraphsNg::vl_tooltip("count:Q", title = "Count"),
            jaspGraphsNg::vl_tooltip("rel_freq:Q", format = ".4f", title = "Rel. Freq")
          )
        ) |>
        jaspGraphsNg::vl_properties(width = 500L, height = 300L)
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
      mle <- .step_normal_mle(view, col, opts$parametrization, opts$bias_corrected, opts$ci_interval_interval)
      fns <- list()
      if (isTRUE(opts$bias_corrected)) {
        fns[[1L]] <- jaspNg::jasp_footnote("bessel", "Unbiased with Bessel's correction.", row = 2L, col = "estimate")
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
        tres <- .step_normal_fit_tests(view, col, mu_hat, sd_hat)
        fit_rows <- list()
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
            if (n > 5000L) {
              fit_fns[[length(fit_fns) + 1L]] <- jaspNg::jasp_footnote(
                paste0("skip_", td$key),
                sprintf("Test not computed: the variable has more than 5000 observations (n = %d).", n),
                row = i, col = "statistic"
              )
            } else if (n < min_n) {
              fit_fns[[length(fit_fns) + 1L]] <- jaspNg::jasp_footnote(
                paste0("skip_", td$key),
                sprintf("Test not computed: the variable has too few observations (n = %d).", n),
                row = i, col = "statistic"
              )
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
        fit_ov <- data.frame(
          x      = gx,
          y      = stats::dnorm(gx, mean = mu_hat, sd = sd_hat),
          series = rep("Theoretical PDF", length(gx))
        )
        epdf <- .lst_vl_histogram(
          vals,
          x_label        = var_label,
          bin_width_type = "manual",
          manual_bins    = 30L,
          density        = TRUE,
          show_rugs      = TRUE,
          normal_overlay = fit_ov,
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
        gy <- stats::pnorm(gx, mean = mu_hat, sd = sd_hat)
        report$plot("plots/fit_cdf", "Empirical vs. Theoretical CDF",
                    .lst_vl_ecdf(vals, var_label, fitted_x = gx, fitted_y = gy),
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
  data <- .lst_first_dataset(datasets)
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
    mean_th <- n_trials * opts$prob
    var_th <- n_trials * opts$prob * (1.0 - opts$prob)
    report$text(
      "pars_support_moments",
      sprintf(
        "**Parameters**\n- probability of success: p \u2208 [0, 1] (p = %.4g)\n- number of trials: n \u2208 \u2124\u22650 (n = %d)\n\n**Support**\n- x \u2208 {0, 1, ..., %d}\n\n**Moments**\n- E(X) = np = %.4g\n- Var(X) = np(1 - p) = %.4g",
        opts$prob, n_trials, n_trials, mean_th, var_th
      ),
      title = "Parameters, Support, and Moments"
    )
  }

  if (isTRUE(opts$plot_pmf)) {
    report$plot("plots/pmf", "Probability Mass Plot (PMF)", .dist_build_binomial_pmf(opts),
                width = 520L, height = 300L)
  }
  if (isTRUE(opts$plot_cmf)) {
    report$plot("plots/cmf", "Cumulative Probability Plot (CMF)", .dist_build_binomial_cmf(opts),
                width = 520L, height = 300L)
  }
  if (isTRUE(opts$formulas) && (isTRUE(opts$plot_pmf) || isTRUE(opts$plot_cmf))) {
    report$text(
      "formulas_text",
      sprintf("**Binomial PMF Formula**\n\nf(x; n=%d, p=%.4g) = C(n, x) p\u02E3 (1 - p)\u207F\u207B\u02E3", n_trials, opts$prob),
      title = "Formula"
    )
  }

  # Optional random sample export
  new_var <- trimws(as.character(opts$new_variable_name %||% ""))
  if (nzchar(new_var)) {
    eff_seed <- abs(as.integer(opts$seed)) + if (isTRUE(opts$simulate_now)) 1000L else 0L
    if (!is.null(data) && data$num_rows > 0L) {
      n_base <- as.integer(data$base_rows %||% data$num_rows)
      n_gen <- if (opts$sample_size > 0L) min(max(1L, as.integer(opts$sample_size)), n_base) else n_base
      draws <- jaspNg::jasp_with_optional_seed(TRUE, eff_seed, as.numeric(stats::rbinom(n_gen, size = n_trials, prob = opts$prob)))
      rids <- if (n_gen != n_base) seq.int(0L, n_gen - 1L) else NULL
      report$output_column(
        key         = "simulated_binomial",
        name        = new_var,
        values      = draws,
        target      = data,
        column_type = "scale",
        row_ids     = rids,
        description = sprintf("Simulated Binomial(n=%d, p=%.4g) sample", n_trials, opts$prob)
      )
    } else {
      n_gen <- if (opts$sample_size > 0L) max(1L, as.integer(opts$sample_size)) else 100L
      draws <- jaspNg::jasp_with_optional_seed(TRUE, eff_seed, as.numeric(stats::rbinom(n_gen, size = n_trials, prob = opts$prob)))
      df_out <- stats::setNames(data.frame(draws), new_var)
      report$output_dataset(
        key          = "simulated_binomial_dataset",
        title        = sprintf("Binomial Distribution (%s)", new_var),
        data         = df_out,
        description  = sprintf("Simulated %d-row Binomial(n=%d, p=%.4g) sample.", n_gen, n_trials, opts$prob),
        column_types = stats::setNames("scale", new_var),
        commit       = "manual"
      )
    }
  }

  # Optional dataset variable analysis
  if (!.lst_null_or_empty(opts$variable)) {
    col <- as.character(opts$variable)[1L]
    if (is.null(data) || !(col %in% data$columns)) {
      report$callout(
        "missing_var",
        sprintf("Selected variable '%s' was not found in the active dataset.", jaspNg::jasp_decode(col)),
        level = "warning",
        title = "Missing Variable"
      )
      return(report)
    }

    view <- data$select(col)
    var_label <- view$display_name(col)
    summary_res <- .step_dist_sample_summary(view, col, opts$moments_up_to)
    vals <- summary_res$values
    rids <- summary_res$row_ids
    n <- summary_res$n

    if (n < 1L) {
      report$callout(
        "insufficient_data",
        sprintf("Variable '%s' has no finite observations.", var_label),
        level = "warning",
        title = "Insufficient Data"
      )
      return(report)
    }
    if (any(vals != floor(vals)) || any(vals < 0.0) || any(vals > n_trials)) {
      report$callout(
        "invalid_discrete",
        sprintf("Variable '%s' must contain integer counts in [0, %d].", var_label, n_trials),
        level = "warning",
        title = "Invalid Binomial Data"
      )
      return(report)
    }
    if (n < 2L || diff(range(vals)) == 0.0) {
      report$callout(
        "insufficient_data",
        sprintf("Variable '%s' needs at least 2 finite observations with non-zero variance.", var_label),
        level = "warning",
        title = "Insufficient Data"
      )
      return(report)
    }

    .dist_emit_summary_and_moments(report, summary_res, var_label, opts$summary, opts$moments)

    if (isTRUE(opts$histogram)) {
      ks <- seq.int(as.integer(min(vals)), as.integer(max(vals)))
      cnts <- vapply(ks, function(k) sum(vals == k), integer(1L))
      bar_df <- data.frame(k = ks, count = cnts, rel_freq = cnts / n)
      b_spec <- jaspGraphsNg::vl_chart(bar_df) |>
        jaspGraphsNg::vl_mark_bar(opacity = 0.82, strokeWidth = 0.6, clip = TRUE) |>
        jaspGraphsNg::vl_encode(
          x       = jaspGraphsNg::vl_o("k", title = var_label),
          y       = jaspGraphsNg::vl_q("rel_freq", title = sprintf("Rel. Freq (%s)", var_label),
                                       scale = jaspGraphsNg::vl_scale(zero = TRUE)),
          tooltip = list(
            jaspGraphsNg::vl_tooltip("k:O", title = var_label),
            jaspGraphsNg::vl_tooltip("count:Q", title = "Count"),
            jaspGraphsNg::vl_tooltip("rel_freq:Q", format = ".4f", title = "Rel. Freq")
          )
        ) |>
        jaspGraphsNg::vl_properties(width = 500L, height = 300L)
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
      mle <- .step_binomial_mle(view, col, n_trials, opts$ci_interval_interval)
      p_hat <- mle$prob
      .dist_emit_mle_table(
        report,
        mle$rows,
        opts,
        footnotes = list(
          jaspNg::jasp_footnote("fixed_n", sprintf("Parameter n was fixed at value %d.", n_trials)),
          jaspNg::jasp_footnote("delta_method", "Standard errors and confidence intervals were calculated using the delta method.")
        )
      )

      if (isTRUE(opts$chi_square)) {
        csq <- .step_binomial_chi_square(view, col, n_trials, p_hat)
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
        theo_p <- stats::dbinom(ks, size = n_trials, prob = p_hat)
        col_sc <- .lst_vl_color_scale(c("Empirical", "Theoretical PMF"))
        emp_df <- data.frame(k = ks, prob = emp_p, series = rep("Empirical", length(ks)))
        theo_df <- data.frame(k = ks, prob = theo_p, series = rep("Theoretical PMF", length(ks)))

        l_bar <- jaspGraphsNg::vl_chart(emp_df) |>
          jaspGraphsNg::vl_mark_bar(opacity = 0.72, strokeWidth = 0.6, clip = TRUE) |>
          jaspGraphsNg::vl_encode(
            x       = jaspGraphsNg::vl_o("k", title = var_label),
            y       = jaspGraphsNg::vl_q("prob", title = "Probability Mass", scale = jaspGraphsNg::vl_scale(zero = TRUE)),
            color   = jaspGraphsNg::vl_n("series", title = "Source",
                                         legend = jaspGraphsNg::vl_legend(title = "Source"),
                                         scale = col_sc),
            tooltip = list(
              jaspGraphsNg::vl_tooltip("k:O", title = var_label),
              jaspGraphsNg::vl_tooltip("series:N", title = "Source"),
              jaspGraphsNg::vl_tooltip("prob:Q", format = ".4f", title = "Probability Mass")
            )
          )
        l_pts <- jaspGraphsNg::vl_chart(theo_df) |>
          jaspGraphsNg::vl_mark_point(filled = TRUE, size = 90, clip = TRUE) |>
          jaspGraphsNg::vl_encode(
            x       = jaspGraphsNg::vl_o("k", title = var_label),
            y       = jaspGraphsNg::vl_q("prob", title = "Probability Mass", scale = jaspGraphsNg::vl_scale(zero = TRUE)),
            color   = jaspGraphsNg::vl_n("series", title = "Source",
                                         legend = jaspGraphsNg::vl_legend(title = "Source"),
                                         scale = col_sc),
            tooltip = list(
              jaspGraphsNg::vl_tooltip("k:O", title = var_label),
              jaspGraphsNg::vl_tooltip("series:N", title = "Source"),
              jaspGraphsNg::vl_tooltip("prob:Q", format = ".4f", title = "Probability Mass")
            )
          )
        pmf_fit <- jaspGraphsNg::vl_layer(l_bar, l_pts) |>
          jaspGraphsNg::vl_resolve_scale(color = "shared") |>
          jaspGraphsNg::vl_resolve_legend(color = "shared") |>
          jaspGraphsNg::vl_properties(width = 500L, height = 300L)
        report$plot("plots/fit_pmf", "Histogram vs. Theoretical PMF", pmf_fit, width = 500L, height = 300L)
      }

      if (isTRUE(opts$qqplot)) {
        qq_spec <- .lst_vl_qq(
          vals, rids,
          theo_q_fn = function(p) stats::qbinom(p, size = n_trials, prob = p_hat)
        )
        report$plot("plots/fit_qq", "Q-Q Plot", qq_spec, width = 460L, height = 320L)
      }

      if (isTRUE(opts$est_cdf)) {
        ks_cdf <- seq.int(0L, n_trials)
        theo_cdf <- stats::pbinom(ks_cdf, size = n_trials, prob = p_hat)
        report$plot("plots/fit_cdf", "Empirical vs. Theoretical CDF",
                    .lst_vl_ecdf(vals, var_label, fitted_x = as.numeric(ks_cdf), fitted_y = theo_cdf),
                    width = 500L, height = 300L)
      }

      if (isTRUE(opts$ppplot)) {
        pp_spec <- .lst_vl_pp(
          vals, rids,
          cdf_fn = function(q) stats::pbinom(q, size = n_trials, prob = p_hat)
        )
        report$plot("plots/fit_pp", "P-P Plot", pp_spec, width = 460L, height = 320L)
      }
    }
  }

  report
}
