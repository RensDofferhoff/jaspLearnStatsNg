# P Values and Confidence Intervals demonstrations (`pValues`, `LSTconfidenceIntervals`).
# Both are pure 0-input simulations (`input_mode = "none"`).

# ── Option Schemas ───────────────────────────────────────────────────────────

PValuesOptions <- jaspNg::jasp_options(
  distribution                      = jaspNg::opt_enum(c("normal", "tDistribution"), default = "normal"),
  t_df                              = jaspNg::opt_number(default = 30.0, min = 1e-6),
  alpha                             = jaspNg::opt_proportion(default = 0.05),
  alternative                       = jaspNg::opt_enum(c("twoSided", "greater", "less"), default = "twoSided"),
  plot_theoretical                  = jaspNg::opt_bool(default = TRUE),
  plot_theoretical_critical_region  = jaspNg::opt_bool(default = FALSE),
  plot_theoretical_statistic        = jaspNg::opt_bool(default = FALSE),
  test_statistic_specification_type = jaspNg::opt_enum(c("testStatistic", "pValue"), default = "testStatistic"),
  opt_test_statistic                = jaspNg::opt_bool(default = FALSE, alias = "testStatistic"),
  opt_p_value                       = jaspNg::opt_bool(default = FALSE, alias = "pValue"),
  plot_theoretical_test_statistic   = jaspNg::opt_number(default = 1.0),
  plot_theoretical_p_value          = jaspNg::opt_number(default = 0.3, min = 1e-6, max = 1.0),
  # Null hypothesis simulation
  null_studies                      = jaspNg::opt_int(default = 1L, min = 1L, max = 1000000L, alias = "nullHypothesisStudiesToSimulate"),
  null_simulate                     = jaspNg::opt_bool(default = FALSE, alias = "nullHypothesisSimulate"),
  null_reset                        = jaspNg::opt_bool(default = FALSE, alias = "nullHypothesisReset"),
  null_plot_stats                   = jaspNg::opt_bool(default = FALSE, alias = "nullHypothesisPlotTestStatistics"),
  null_plot_stats_overlay           = jaspNg::opt_bool(default = FALSE, alias = "nullHypothesisPlotTestStatisticsOverlayTheoretical"),
  null_plot_pvalues                 = jaspNg::opt_bool(default = FALSE, alias = "nullHypothesisPlotPValues"),
  null_plot_pvalues_uniform         = jaspNg::opt_bool(default = FALSE, alias = "nullHypothesisPlotPValuesOverlayUniform"),
  null_plot_critical                = jaspNg::opt_bool(default = FALSE, alias = "nullHypothesisPlotCriticalRegion"),
  null_freq_table                   = jaspNg::opt_bool(default = FALSE, alias = "nullHypothesisFrequencyTable"),
  # Alternative hypothesis simulation
  normal_mean                       = jaspNg::opt_number(default = 0.0),
  t_ncp                             = jaspNg::opt_number(default = 0.0),
  alt_studies                       = jaspNg::opt_int(default = 1L, min = 1L, max = 1000000L, alias = "alternativeHypothesisStudiesToSimulate"),
  alt_simulate                      = jaspNg::opt_bool(default = FALSE, alias = "alternativeHypothesisSimulate"),
  alt_reset                         = jaspNg::opt_bool(default = FALSE, alias = "alternativeHypothesisReset"),
  alt_plot_stats                    = jaspNg::opt_bool(default = FALSE, alias = "alternativeHypothesisPlotTestStatistics"),
  alt_plot_stats_overlay_null       = jaspNg::opt_bool(default = FALSE, alias = "alternativeHypothesisPlotTestStatisticsOverlayNull"),
  alt_plot_stats_overlay_alt        = jaspNg::opt_bool(default = FALSE, alias = "alternativeHypothesisPlotTestStatisticsOverlayAlternative"),
  alt_plot_pvalues                  = jaspNg::opt_bool(default = FALSE, alias = "alternativeHypothesisPlotPValues"),
  alt_plot_critical                 = jaspNg::opt_bool(default = FALSE, alias = "alternativeHypothesisPlotCriticalRegion"),
  alt_freq_table                    = jaspNg::opt_bool(default = FALSE, alias = "alternativeHypothesisFrequencyTable"),
  intro_text                        = jaspNg::opt_bool(default = FALSE),
  seed                              = jaspNg::opt_int(default = 1L)
)

LSTConfidenceIntervalsOptions <- jaspNg::jasp_options(
  mu                           = jaspNg::opt_number(default = 0.0),
  sigma                        = jaspNg::opt_number(default = 1.0, min = 0.0),
  n                            = jaspNg::opt_int(default = 10L, min = 2L, max = 100000L),
  confidence_interval_interval = jaspNg::opt_ci(default = 0.95),
  n_reps                       = jaspNg::opt_int(default = 100L, min = 1L, max = 20000L),
  data_plot_show_n             = jaspNg::opt_int(default = 3L, min = 1L),
  tree_plot                    = jaspNg::opt_bool(default = TRUE),
  table_tree_plot              = jaspNg::opt_bool(default = FALSE),
  fix_axis_tree_plot           = jaspNg::opt_bool(default = FALSE),
  fix_axis_lower               = jaspNg::opt_number(default = -2.0),
  fix_axis_upper               = jaspNg::opt_number(default = 2.0),
  data_plot                    = jaspNg::opt_bool(default = FALSE),
  ci_sample_show_type          = jaspNg::opt_enum(c("first", "last", "range", "all"), default = "first"),
  ci_first_or_last_samples     = jaspNg::opt_int(default = 7L, min = 1L),
  ci_from_sample               = jaspNg::opt_int(default = 1L, min = 1L),
  ci_to_sample                 = jaspNg::opt_int(default = 7L, min = 1L),
  convergence_plot             = jaspNg::opt_bool(default = FALSE),
  convergence_zoom_in          = jaspNg::opt_bool(default = FALSE),
  convergence_zoom_margin      = jaspNg::opt_number(default = 0.2, min = 0.01, max = 0.4),
  set_seed                     = jaspNg::opt_bool(default = FALSE),
  seed                         = jaspNg::opt_int(default = 1L)
)

# ── pValues Distribution Helpers & Cached Steps ──────────────────────────────

.pv_make_dist <- function(distribution, t_df = 30.0, loc = 0.0) {
  if (identical(distribution, "tDistribution")) {
    list(
      pdf    = function(x) suppressWarnings(stats::dt(x, df = t_df, ncp = loc)),
      cdf    = function(q, lower.tail = TRUE) suppressWarnings(stats::pt(q, df = t_df, ncp = loc, lower.tail = lower.tail)),
      qf     = function(p, lower.tail = TRUE) suppressWarnings(stats::qt(p, df = t_df, ncp = loc, lower.tail = lower.tail)),
      rng    = function(n) suppressWarnings(stats::rt(n, df = t_df, ncp = loc)),
      limits = c(lower = loc - 5.0, upper = loc + 5.0),
      symbol = "t"
    )
  } else {
    list(
      pdf    = function(x) stats::dnorm(x, mean = loc, sd = 1.0),
      cdf    = function(q, lower.tail = TRUE) stats::pnorm(q, mean = loc, sd = 1.0, lower.tail = lower.tail),
      qf     = function(p, lower.tail = TRUE) stats::qnorm(p, mean = loc, sd = 1.0, lower.tail = lower.tail),
      rng    = function(n) stats::rnorm(n, mean = loc, sd = 1.0),
      limits = c(lower = loc - 5.0, upper = loc + 5.0),
      symbol = "z"
    )
  }
}

.pv_get_pvalue <- function(dist, alternative, stat_val) {
  switch(
    alternative,
    twoSided = 2.0 * dist$cdf(-abs(stat_val), lower.tail = TRUE),
    greater  = dist$cdf(stat_val, lower.tail = FALSE),
    less     = dist$cdf(stat_val, lower.tail = TRUE)
  )
}

.pv_get_stat_from_p <- function(dist, alternative, pval) {
  p_c <- max(1e-12, min(1.0 - 1e-12, pval))
  switch(
    alternative,
    twoSided = dist$qf(p_c / 2.0, lower.tail = FALSE),
    greater  = dist$qf(p_c, lower.tail = FALSE),
    less     = dist$qf(p_c, lower.tail = TRUE)
  )
}

.pv_crit_regions <- function(dist, alternative, alpha) {
  lo <- dist$limits[["lower"]]
  hi <- dist$limits[["upper"]]
  if (alpha >= 1.0) return(list(lower = c(lo, hi), upper = NULL))
  if (alpha <= 0.0) return(list(lower = NULL, upper = NULL))
  if (identical(alternative, "twoSided")) {
    c_lo <- max(lo, dist$qf(alpha / 2.0, lower.tail = TRUE))
    c_hi <- min(hi, dist$qf(alpha / 2.0, lower.tail = FALSE))
    list(
      lower = if (c_lo > lo) c(lo, c_lo) else NULL,
      upper = if (c_hi < hi) c(c_hi, hi) else NULL
    )
  } else if (identical(alternative, "greater")) {
    c_hi <- min(hi, dist$qf(alpha, lower.tail = FALSE))
    list(lower = NULL, upper = if (c_hi < hi) c(c_hi, hi) else NULL)
  } else {
    c_lo <- max(lo, dist$qf(alpha, lower.tail = TRUE))
    list(lower = if (c_lo > lo) c(lo, c_lo) else NULL, upper = NULL)
  }
}

.step_pv_simulate <- jaspNg::jasp_step(cache = "auto") %jasp% function(distribution, t_df, loc, n_studies,
                                                                       alternative, alpha, seed_eff) {
  dist_sim <- .pv_make_dist(distribution, t_df = t_df, loc = loc)
  dist_null <- .pv_make_dist(distribution, t_df = t_df, loc = 0.0)
  n_st <- max(1L, as.integer(n_studies))
  stats_vec <- jaspNg::jasp_with_optional_seed(TRUE, abs(as.integer(seed_eff)), dist_sim$rng(n_st))
  pvals <- .pv_get_pvalue(dist_null, alternative, stats_vec)
  sig <- pvals <= alpha
  list(
    stats       = as.numeric(stats_vec),
    pvalues     = as.numeric(pvals),
    significant = as.logical(sig),
    n_sig       = as.integer(sum(sig)),
    n_nonsig    = as.integer(sum(!sig)),
    n_total     = as.integer(n_st)
  )
}

# ── pValues VL6 Plot Builders ────────────────────────────────────────────────

.pv_build_theoretical_plot <- function(dist, opts, spec_type, stat_val, p_val) {
  lo <- dist$limits[["lower"]]
  hi <- dist$limits[["upper"]]
  if (isTRUE(opts$plot_theoretical_statistic) && is.finite(stat_val)) {
    lo <- min(lo, stat_val - 1.0)
    hi <- max(hi, stat_val + 1.0)
  }
  xs <- seq(lo, hi, length.out = 260L)
  ys <- dist$pdf(xs)
  x_title <- sprintf("Test statistic (%s)", dist$symbol)
  y_title <- "Density"
  x_dom <- jaspGraphsNg::vl_scale(domain = as.list(c(lo, hi)))
  y_dom <- jaspGraphsNg::vl_scale(domain = as.list(c(0.0, max(ys, na.rm = TRUE) * 1.15)))

  # Build color-coded region layers with a shared legend whenever regions are shown
  region_dfs <- list()
  if (isTRUE(opts$plot_theoretical_critical_region)) {
    regs <- .pv_crit_regions(dist, opts$alternative, opts$alpha)
    for (r in regs) {
      if (is.null(r) || r[2L] <= r[1L]) next
      rx <- seq(r[1L], r[2L], length.out = 100L)
      region_dfs[[length(region_dfs) + 1L]] <- data.frame(
        x      = rx,
        y      = dist$pdf(rx),
        region = rep(sprintf("Critical Region (\u03B1 = %.3g)", opts$alpha), length(rx)),
        grp    = rep(paste0("crit_", length(region_dfs) + 1L), length(rx))
      )
    }
  }
  if (isTRUE(opts$plot_theoretical_statistic)) {
    pregs <- .pv_crit_regions(dist, opts$alternative, min(1.0, max(0.0, p_val)))
    for (r in pregs) {
      if (is.null(r) || r[2L] <= r[1L]) next
      rx <- seq(r[1L], r[2L], length.out = 100L)
      region_dfs[[length(region_dfs) + 1L]] <- data.frame(
        x      = rx,
        y      = dist$pdf(rx),
        region = rep(sprintf("p-value Region (p = %.4f)", p_val), length(rx)),
        grp    = rep(paste0("pval_", length(region_dfs) + 1L), length(rx))
      )
    }
  }

  has_reg <- length(region_dfs) > 0L
  layers <- list()
  if (has_reg) {
    all_reg <- do.call(rbind, region_dfs)
    reg_dom <- unique(as.character(all_reg$region))
    col_sc <- .lst_vl_color_scale(reg_dom, c("#E69F00", "#0072B2")[seq_along(reg_dom)])
    for (g_id in unique(all_reg$grp)) {
      sub_r <- all_reg[all_reg$grp == g_id, , drop = FALSE]
      layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(sub_r) |>
        jaspGraphsNg::vl_mark_area(opacity = 0.42, clip = TRUE) |>
        jaspGraphsNg::vl_encode(
          x     = jaspGraphsNg::vl_q("x", title = x_title, scale = x_dom),
          y     = jaspGraphsNg::vl_q("y", title = y_title, scale = y_dom),
          color = jaspGraphsNg::vl_n("region", title = "Region",
                                     legend = jaspGraphsNg::vl_legend(title = "Region"),
                                     scale = col_sc)
        )
    }
  }

  # Main PDF curve
  layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(data.frame(x = xs, y = ys)) |>
    jaspGraphsNg::vl_mark_line(strokeWidth = 2.0, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x       = jaspGraphsNg::vl_q("x", title = x_title, scale = x_dom),
      y       = jaspGraphsNg::vl_q("y", title = y_title, scale = y_dom),
      tooltip = list(
        jaspGraphsNg::vl_tooltip("x:Q", format = ".3f", title = dist$symbol),
        jaspGraphsNg::vl_tooltip("y:Q", format = ".4f", title = "Density")
      )
    )

  if (isTRUE(opts$plot_theoretical_statistic) && is.finite(stat_val)) {
    rule_df <- data.frame(x = stat_val, label = sprintf("%s = %.3f (p = %.4f)", dist$symbol, stat_val, p_val))
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(rule_df) |>
      jaspGraphsNg::vl_mark_rule(strokeWidth = 2.0, strokeDash = c(5, 3), clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x       = jaspGraphsNg::vl_q("x", title = x_title, scale = x_dom),
        tooltip = list(jaspGraphsNg::vl_tooltip("label:N", title = "Observed"))
      )
  }

  spec <- do.call(jaspGraphsNg::vl_layer, layers) |>
    jaspGraphsNg::vl_properties(width = 520L, height = 320L)
  if (has_reg) {
    spec <- spec |>
      jaspGraphsNg::vl_resolve_scale(color = "shared") |>
      jaspGraphsNg::vl_resolve_legend(color = "shared")
  }
  spec
}

.pv_build_sim_stats_plot <- function(stats_vec, null_dist, alt_dist = NULL,
                                     plot_null = FALSE, plot_alt = FALSE) {
  lo <- min(c(stats_vec, null_dist$limits[["lower"]], if (!is.null(alt_dist)) alt_dist$limits[["lower"]]))
  hi <- max(c(stats_vec, null_dist$limits[["upper"]], if (!is.null(alt_dist)) alt_dist$limits[["upper"]]))
  ov_list <- list()
  gx <- seq(lo, hi, length.out = 220L)
  if (isTRUE(plot_null)) {
    ov_list[[length(ov_list) + 1L]] <- data.frame(x = gx, y = null_dist$pdf(gx), series = rep("Null Distribution", length(gx)))
  }
  if (isTRUE(plot_alt) && !is.null(alt_dist)) {
    ov_list[[length(ov_list) + 1L]] <- data.frame(x = gx, y = alt_dist$pdf(gx), series = rep("Alternative Distribution", length(gx)))
  }
  ov_df <- if (length(ov_list) > 0L) do.call(rbind, ov_list) else NULL

  .lst_vl_histogram(
    stats_vec,
    x_label        = sprintf("Test statistic (%s)", null_dist$symbol),
    bin_width_type = "sturges",
    density        = TRUE,
    show_rugs      = TRUE,
    normal_overlay = ov_df,
    x_domain       = c(lo, hi),
    width          = 500L,
    height         = 300L
  )
}

.pv_build_sim_pvalues_plot <- function(pvals, alpha, plot_uniform = FALSE, plot_alpha = FALSE) {
  breaks <- seq(0.0, 1.0, by = 0.05)
  h <- .lst_with_null_device(graphics::hist(pmax(0.0, pmin(1.0, pvals)), breaks = breaks, plot = FALSE, include.lowest = TRUE))
  n <- length(pvals)
  dens <- h$counts / (n * 0.05)
  hist_df <- data.frame(
    bin_start = as.numeric(h$breaks[-length(h$breaks)]),
    bin_end   = as.numeric(h$breaks[-1L]),
    density   = as.numeric(dens),
    count     = as.integer(h$counts)
  )
  x_dom <- jaspGraphsNg::vl_scale(domain = as.list(c(0.0, 1.0)))

  bars <- jaspGraphsNg::vl_chart(hist_df) |>
    jaspGraphsNg::vl_mark_bar(opacity = 0.72, strokeWidth = 0.6, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x       = jaspGraphsNg::vl_q("bin_start", bin = list(binned = TRUE), title = "p-value", scale = x_dom),
      x2      = jaspGraphsNg::vl_field("bin_end"),
      y       = jaspGraphsNg::vl_q("density", title = "Density", scale = jaspGraphsNg::vl_scale(zero = TRUE)),
      tooltip = list(
        jaspGraphsNg::vl_tooltip("bin_start:Q", format = ".2f", title = "From"),
        jaspGraphsNg::vl_tooltip("bin_end:Q", format = ".2f", title = "To"),
        jaspGraphsNg::vl_tooltip("count:Q", title = "Count")
      )
    )

  # Colored significance rugs
  r_n <- min(n, 2000L)
  rug_p <- pvals[seq_len(r_n)]
  rug_status <- ifelse(rug_p <= alpha, "Significant", "Not significant")
  rug_df <- data.frame(x = rug_p, y = rep(0.0, r_n), status = rug_status)
  col_dom <- c("Significant", "Not significant")
  col_sc <- .lst_vl_color_scale(col_dom, c("#E69F00", "#0072B2"))

  rugs <- jaspGraphsNg::vl_chart(rug_df) |>
    jaspGraphsNg::vl_mark_tick(thickness = 1.4, size = 8, opacity = 0.85, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x     = jaspGraphsNg::vl_q("x", title = "p-value", scale = x_dom),
      y     = jaspGraphsNg::vl_q("y", title = "Density"),
      color = jaspGraphsNg::vl_n("status", title = "Decision",
                                 legend = jaspGraphsNg::vl_legend(title = "Decision"),
                                 scale = col_sc)
    )

  layers <- list(bars, rugs)
  if (isTRUE(plot_uniform)) {
    u_df <- data.frame(x = c(0.0, 1.0), y = c(1.0, 1.0))
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(u_df) |>
      jaspGraphsNg::vl_mark_line(strokeWidth = 2.0, strokeDash = c(5, 3), clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x = jaspGraphsNg::vl_q("x", title = "p-value", scale = x_dom),
        y = jaspGraphsNg::vl_q("y", title = "Density")
      )
  }
  if (isTRUE(plot_alpha)) {
    a_df <- data.frame(x = alpha)
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(a_df) |>
      jaspGraphsNg::vl_mark_rule(strokeWidth = 2.0, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x       = jaspGraphsNg::vl_q("x", title = "p-value", scale = x_dom),
        tooltip = list(jaspGraphsNg::vl_tooltip("x:Q", format = ".3f", title = "Alpha"))
      )
  }

  do.call(jaspGraphsNg::vl_layer, layers) |>
    jaspGraphsNg::vl_resolve_scale(color = "shared") |>
    jaspGraphsNg::vl_resolve_legend(color = "shared") |>
    jaspGraphsNg::vl_properties(width = 500L, height = 300L)
}

.pv_emit_freq_table <- function(report, id, title, sim_res) {
  tot <- sim_res$n_total
  pct_sig <- if (tot == 0L) NaN else 100.0 * sim_res$n_sig / tot
  pct_non <- if (tot == 0L) NaN else 100.0 * sim_res$n_nonsig / tot
  report$table(
    id, title,
    columns = list(
      jaspNg::jasp_col("label",   "",        "string"),
      jaspNg::jasp_col("count",   "Count",   "int"),
      jaspNg::jasp_col("percent", "Percent", "number")
    ),
    rows = list(
      list(label = "Significant",     count = sim_res$n_sig,    percent = pct_sig),
      list(label = "Not significant", count = sim_res$n_nonsig, percent = pct_non),
      list(label = "Total",           count = tot,              percent = if (tot == 0L) NaN else 100.0)
    )
  )
}

# ── Analysis 7: pValues ──────────────────────────────────────────────────────

#' P Values Demonstration and Simulation (NEO R NG).
#' @export
pValues <- jaspNg::jasp_analysis(
  "pValues",
  options    = PValuesOptions,
  input_mode = "none"
) %jasp% function(opts) {
  report <- jaspNg::jasp_report()

  spec_type <- .lst_resolve_radio(
    opts$test_statistic_specification_type,
    c("testStatistic", "pValue"),
    flag_values = list(testStatistic = opts$opt_test_statistic, pValue = opts$opt_p_value),
    default = "testStatistic"
  )

  null_dist <- .pv_make_dist(opts$distribution, t_df = opts$t_df, loc = 0.0)
  alt_loc <- if (identical(opts$distribution, "tDistribution")) opts$t_ncp else opts$normal_mean
  alt_dist <- .pv_make_dist(opts$distribution, t_df = opts$t_df, loc = alt_loc)

  if (isTRUE(opts$intro_text)) {
    report$text(
      "intro_text",
      paste0(
        "### P Values Demonstration\n\n",
        "Inspect the theoretical sampling distribution under H0, critical rejection regions for Type-I error rate \u03B1, ",
        "and simulate studies under the null and alternative hypotheses."
      ),
      title = "Introduction"
    )
  }

  # Theoretical summary quantities
  if (identical(spec_type, "testStatistic")) {
    stat_val <- opts$plot_theoretical_test_statistic
    p_val <- .pv_get_pvalue(null_dist, opts$alternative, stat_val)
  } else {
    p_val <- opts$plot_theoretical_p_value
    stat_val <- .pv_get_stat_from_p(null_dist, opts$alternative, p_val)
  }

  crit_lo <- if (opts$alternative %in% c("twoSided", "less")) {
    p_cut <- if (identical(opts$alternative, "twoSided")) opts$alpha / 2.0 else opts$alpha
    null_dist$qf(p_cut, lower.tail = TRUE)
  } else {
    NA_real_
  }
  crit_hi <- if (opts$alternative %in% c("twoSided", "greater")) {
    p_cut <- if (identical(opts$alternative, "twoSided")) opts$alpha / 2.0 else opts$alpha
    null_dist$qf(p_cut, lower.tail = FALSE)
  } else {
    NA_real_
  }

  report$table(
    "theoretical_summary",
    "Theoretical Distribution Summary",
    columns = list(
      jaspNg::jasp_col("distribution", "Distribution",      "string"),
      jaspNg::jasp_col("alternative",  "Alternative",       "string"),
      jaspNg::jasp_col("alpha",        "\u03B1",            "number"),
      jaspNg::jasp_col("critLower",    "Lower Critical",    "number"),
      jaspNg::jasp_col("critUpper",    "Upper Critical",    "number"),
      jaspNg::jasp_col("statistic",    "Test Statistic",    "number"),
      jaspNg::jasp_col("pvalue",       "p-value",           "pvalue"),
      jaspNg::jasp_col("decision",     "Decision",          "string")
    ),
    rows = list(list(
      distribution = if (identical(opts$distribution, "tDistribution")) sprintf("t(df = %.4g)", opts$t_df) else "Normal(0, 1)",
      alternative  = opts$alternative,
      alpha        = opts$alpha,
      critLower    = if (is.na(crit_lo)) NULL else crit_lo,
      critUpper    = if (is.na(crit_hi)) NULL else crit_hi,
      statistic    = stat_val,
      pvalue       = p_val,
      decision     = if (p_val <= opts$alpha) "Reject H0" else "Fail to reject H0"
    ))
  )

  if (isTRUE(opts$plot_theoretical)) {
    th_spec <- .pv_build_theoretical_plot(null_dist, opts, spec_type, stat_val, p_val)
    report$plot("plots/theoretical", "Theoretical Distribution under H0", th_spec, width = 520L, height = 320L)
  }

  # Null hypothesis simulation
  need_null <- isTRUE(opts$null_plot_stats) || isTRUE(opts$null_plot_pvalues) || isTRUE(opts$null_freq_table)
  if (need_null) {
    null_seed <- abs(as.integer(opts$seed)) + if (isTRUE(opts$null_simulate)) 101L else 0L
    sim_null <- .step_pv_simulate(
      distribution = opts$distribution,
      t_df         = opts$t_df,
      loc          = 0.0,
      n_studies    = opts$null_studies,
      alternative  = opts$alternative,
      alpha        = opts$alpha,
      seed_eff     = null_seed
    )
    if (isTRUE(opts$null_plot_stats)) {
      report$plot(
        "plots/null_stats",
        "Simulated Test Statistics under H0",
        .pv_build_sim_stats_plot(sim_null$stats, null_dist, plot_null = isTRUE(opts$null_plot_stats_overlay)),
        width = 500L, height = 300L
      )
    }
    if (isTRUE(opts$null_plot_pvalues)) {
      report$plot(
        "plots/null_pvalues",
        "Simulated p-values under H0",
        .pv_build_sim_pvalues_plot(
          sim_null$pvalues, opts$alpha,
          plot_uniform = isTRUE(opts$null_plot_pvalues_uniform),
          plot_alpha   = isTRUE(opts$null_plot_critical)
        ),
        width = 500L, height = 300L
      )
    }
    if (isTRUE(opts$null_freq_table)) {
      .pv_emit_freq_table(report, "null_frequency_table", "Frequency Table (H0)", sim_null)
    }
  }

  # Alternative hypothesis simulation
  need_alt <- isTRUE(opts$alt_plot_stats) || isTRUE(opts$alt_plot_pvalues) || isTRUE(opts$alt_freq_table)
  if (need_alt) {
    alt_seed <- abs(as.integer(opts$seed)) + 5000L + if (isTRUE(opts$alt_simulate)) 202L else 0L
    sim_alt <- .step_pv_simulate(
      distribution = opts$distribution,
      t_df         = opts$t_df,
      loc          = alt_loc,
      n_studies    = opts$alt_studies,
      alternative  = opts$alternative,
      alpha        = opts$alpha,
      seed_eff     = alt_seed
    )
    if (isTRUE(opts$alt_plot_stats)) {
      report$plot(
        "plots/alt_stats",
        "Simulated Test Statistics under Ha",
        .pv_build_sim_stats_plot(
          sim_alt$stats, null_dist, alt_dist = alt_dist,
          plot_null = isTRUE(opts$alt_plot_stats_overlay_null),
          plot_alt  = isTRUE(opts$alt_plot_stats_overlay_alt)
        ),
        width = 500L, height = 300L
      )
    }
    if (isTRUE(opts$alt_plot_pvalues)) {
      report$plot(
        "plots/alt_pvalues",
        "Simulated p-values under Ha",
        .pv_build_sim_pvalues_plot(
          sim_alt$pvalues, opts$alpha,
          plot_uniform = FALSE,
          plot_alpha   = isTRUE(opts$alt_plot_critical)
        ),
        width = 500L, height = 300L
      )
    }
    if (isTRUE(opts$alt_freq_table)) {
      .pv_emit_freq_table(report, "alt_frequency_table", "Frequency Table (Ha)", sim_alt)
    }
  }

  report
}

# ── Confidence Intervals Cached Compute Step & VL6 Plots ─────────────────────

.step_ci_simulate <- jaspNg::jasp_step(cache = "auto") %jasp% function(mu, sigma, n, conf_level,
                                                                       n_reps, set_seed, seed) {
  n <- as.integer(n)
  n_reps <- as.integer(n_reps)
  eff_seed <- if (isTRUE(set_seed)) abs(as.integer(seed)) else 1L

  jaspNg::jasp_with_optional_seed(TRUE, eff_seed, {
    samples <- vector("list", n_reps)
    means <- numeric(n_reps)
    sds <- numeric(n_reps)
    lowers <- numeric(n_reps)
    uppers <- numeric(n_reps)
    t_crit <- stats::qt(1.0 - (1.0 - conf_level) / 2.0, df = n - 1L)

    for (i in seq_len(n_reps)) {
      if ((i %% 500L) == 0L) jaspNg::jasp_check_cancelled()
      x <- stats::rnorm(n, mean = mu, sd = sigma)
      samples[[i]] <- x
      m <- jaspStatsNg::js_safe_mean(x)
      s <- jaspStatsNg::js_safe_std(x)
      se <- s / sqrt(n)
      means[i] <- m
      sds[i] <- s
      lowers[i] <- m - t_crit * se
      uppers[i] <- m + t_crit * se
    }
    success <- (lowers < mu) & (mu < uppers)
    cum_cov <- cumsum(success) / seq_len(n_reps)

    # Exact Bayesian Beta(s_i + 1, i - s_i + 1) 95% HPD credible band via HDInterval::hdi()
    hpd_lo <- numeric(n_reps)
    hpd_hi <- numeric(n_reps)
    s_cum <- cumsum(as.integer(success))
    for (i in seq_len(n_reps)) {
      a <- s_cum[i] + 1.0
      b <- (i - s_cum[i]) + 1.0
      iv <- tryCatch(
        HDInterval::hdi(stats::qbeta, credMass = 0.95, shape1 = a, shape2 = b),
        error = function(e) stats::qbeta(c(0.025, 0.975), shape1 = a, shape2 = b)
      )
      hpd_lo[i] <- as.numeric(iv[1L])
      hpd_hi[i] <- as.numeric(iv[2L])
    }

    list(
      samples = samples,
      df = data.frame(
        repetition = seq_len(n_reps),
        mean       = means,
        sd         = sds,
        n          = rep(n, n_reps),
        lower      = lowers,
        upper      = uppers,
        success    = success,
        cum_cov    = cum_cov,
        hpd_lo     = hpd_lo,
        hpd_hi     = hpd_hi
      ),
      coverage_count = as.integer(sum(success)),
      coverage_prop  = mean(success)
    )
  })
}

.ci_build_tree_plot <- function(df, mu, conf_level, show_n, fix_axis, fix_lo, fix_hi) {
  k_show <- max(1L, min(nrow(df), as.integer(show_n)))
  sub_df <- df[seq_len(k_show), , drop = FALSE]
  sub_df$status <- ifelse(sub_df$success, "Contains \u03BC", "Misses \u03BC")

  x_title <- sprintf("Observed mean and %g%% CI", conf_level * 100.0)
  y_title <- "Repetition"
  x_scale <- if (isTRUE(fix_axis) && fix_lo < fix_hi) {
    jaspGraphsNg::vl_scale(domain = as.list(c(fix_lo, fix_hi)))
  } else {
    jaspGraphsNg::vl_scale(zero = FALSE)
  }

  dom <- unique(sub_df$status)
  pal_map <- c("Contains \u03BC" = "#1F77B4", "Misses \u03BC" = "#D62728")
  col_sc <- .lst_vl_color_scale(dom, unname(pal_map[dom]))
  col_enc <- jaspGraphsNg::vl_n("status", title = "Coverage",
                                legend = jaspGraphsNg::vl_legend(title = "Coverage"),
                                scale = col_sc)

  l_ci <- jaspGraphsNg::vl_chart(sub_df) |>
    jaspGraphsNg::vl_mark_rule(strokeWidth = 2.0, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x       = jaspGraphsNg::vl_q("lower", title = x_title, scale = x_scale),
      x2      = jaspGraphsNg::vl_field("upper"),
      y       = jaspGraphsNg::vl_q("repetition", title = y_title, scale = jaspGraphsNg::vl_scale(zero = FALSE)),
      color   = col_enc,
      tooltip = list(
        jaspGraphsNg::vl_tooltip("repetition:Q", title = "Repetition"),
        jaspGraphsNg::vl_tooltip("mean:Q", format = ".3f", title = "Mean"),
        jaspGraphsNg::vl_tooltip("lower:Q", format = ".3f", title = "Lower"),
        jaspGraphsNg::vl_tooltip("upper:Q", format = ".3f", title = "Upper"),
        jaspGraphsNg::vl_tooltip("status:N", title = "Status")
      )
    )

  l_pts <- jaspGraphsNg::vl_chart(sub_df) |>
    jaspGraphsNg::vl_mark_point(shape = "diamond", filled = TRUE, size = 65, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x       = jaspGraphsNg::vl_q("mean", title = x_title, scale = x_scale),
      y       = jaspGraphsNg::vl_q("repetition", title = y_title, scale = jaspGraphsNg::vl_scale(zero = FALSE)),
      color   = col_enc,
      tooltip = list(
        jaspGraphsNg::vl_tooltip("repetition:Q", title = "Repetition"),
        jaspGraphsNg::vl_tooltip("mean:Q", format = ".3f", title = "Mean")
      )
    )

  l_mu <- jaspGraphsNg::vl_chart(data.frame(x = mu)) |>
    jaspGraphsNg::vl_mark_rule(strokeDash = c(5, 4), strokeWidth = 1.6, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x       = jaspGraphsNg::vl_q("x", title = x_title, scale = x_scale),
      tooltip = list(jaspGraphsNg::vl_tooltip("x:Q", format = ".3f", title = "True \u03BC"))
    )

  h_px <- as.integer(max(260L, min(900L, 180L + k_show * 12L)))
  jaspGraphsNg::vl_layer(l_ci, l_pts, l_mu) |>
    jaspGraphsNg::vl_resolve_scale(color = "shared") |>
    jaspGraphsNg::vl_resolve_legend(color = "shared") |>
    jaspGraphsNg::vl_properties(width = 520L, height = h_px)
}

.ci_build_convergence_plot <- function(df, conf_level, zoom_in, zoom_margin) {
  y_lim <- if (isTRUE(zoom_in)) {
    c(max(0.0, conf_level - zoom_margin), min(1.0, conf_level + zoom_margin))
  } else {
    c(0.0, 1.0)
  }
  y_sc <- jaspGraphsNg::vl_scale(domain = as.list(y_lim))
  x_title <- "Number of Replications"
  y_title <- "p(Coverage)"

  col_dom <- c("Observed Coverage", "Target Confidence Level")
  col_sc <- .lst_vl_color_scale(col_dom, c("#1F77B4", "#D62728"))

  band_l <- jaspGraphsNg::vl_chart(df) |>
    jaspGraphsNg::vl_mark_area(opacity = 0.25, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x  = jaspGraphsNg::vl_q("repetition", title = x_title),
      y  = jaspGraphsNg::vl_q("hpd_lo", title = y_title, scale = y_sc),
      y2 = jaspGraphsNg::vl_field("hpd_hi")
    )

  obs_df <- data.frame(
    repetition = df$repetition,
    y          = df$cum_cov,
    series     = rep("Observed Coverage", nrow(df))
  )
  tgt_df <- data.frame(
    repetition = c(1L, nrow(df)),
    y          = c(conf_level, conf_level),
    series     = rep("Target Confidence Level", 2L)
  )

  obs_l <- jaspGraphsNg::vl_chart(obs_df) |>
    jaspGraphsNg::vl_mark_line(strokeWidth = 2.0, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x       = jaspGraphsNg::vl_q("repetition", title = x_title),
      y       = jaspGraphsNg::vl_q("y", title = y_title, scale = y_sc),
      color   = jaspGraphsNg::vl_n("series", title = "Series",
                                   legend = jaspGraphsNg::vl_legend(title = "Series"),
                                   scale = col_sc),
      tooltip = list(
        jaspGraphsNg::vl_tooltip("repetition:Q", title = "Replication"),
        jaspGraphsNg::vl_tooltip("y:Q", format = ".3f", title = "Observed Coverage")
      )
    )

  tgt_l <- jaspGraphsNg::vl_chart(tgt_df) |>
    jaspGraphsNg::vl_mark_line(strokeDash = c(5, 3), strokeWidth = 1.8, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x     = jaspGraphsNg::vl_q("repetition", title = x_title),
      y     = jaspGraphsNg::vl_q("y", title = y_title, scale = y_sc),
      color = jaspGraphsNg::vl_n("series", title = "Series",
                                 legend = jaspGraphsNg::vl_legend(title = "Series"),
                                 scale = col_sc)
    )

  jaspGraphsNg::vl_layer(band_l, obs_l, tgt_l) |>
    jaspGraphsNg::vl_resolve_scale(color = "shared") |>
    jaspGraphsNg::vl_resolve_legend(color = "shared") |>
    jaspGraphsNg::vl_properties(width = 520L, height = 320L)
}

# ── Analysis 8: LSTconfidenceIntervals ───────────────────────────────────────

#' Confidence Intervals Demonstration (NEO R NG).
#' @export
LSTconfidenceIntervals <- jaspNg::jasp_analysis(
  "LSTconfidenceIntervals",
  options    = LSTConfidenceIntervalsOptions,
  input_mode = "none"
) %jasp% function(opts) {
  report <- jaspNg::jasp_report()

  sim <- .step_ci_simulate(
    mu         = opts$mu,
    sigma      = opts$sigma,
    n          = opts$n,
    conf_level = opts$confidence_interval_interval,
    n_reps     = opts$n_reps,
    set_seed   = opts$set_seed,
    seed       = opts$seed
  )
  df <- sim$df

  report$table(
    "results_table",
    "Results Table",
    columns = list(
      jaspNg::jasp_col("Repetitions",        "Repetitions", "int"),
      jaspNg::jasp_col("mu",                 "\u03BC",      "number"),
      jaspNg::jasp_col("sigma",              "\u03C3",      "number"),
      jaspNg::jasp_col("n",                  "n",           "int"),
      jaspNg::jasp_col("coverage",           "Coverage",    "int"),
      jaspNg::jasp_col("coveragePercentage", "Coverage %",  "percent")
    ),
    rows = list(list(
      Repetitions        = as.integer(opts$n_reps),
      mu                 = opts$mu,
      sigma              = opts$sigma,
      n                  = as.integer(opts$n),
      coverage           = sim$coverage_count,
      coveragePercentage = sim$coverage_prop
    ))
  )

  if (isTRUE(opts$tree_plot)) {
    if (isTRUE(opts$fix_axis_tree_plot) && opts$fix_axis_lower >= opts$fix_axis_upper) {
      report$callout(
        "invalid_axis",
        "Make sure to specify a lower bound that is lower than the upper bound for the x-axis.",
        level = "warning",
        title = "Invalid Axis Bounds"
      )
    } else {
      t_spec <- .ci_build_tree_plot(
        df, opts$mu, opts$confidence_interval_interval, opts$data_plot_show_n,
        opts$fix_axis_tree_plot, opts$fix_axis_lower, opts$fix_axis_upper
      )
      report$plot("plots/tree_plot", "Tree Plot", t_spec, width = 520L, height = 360L)
    }
  }

  if (isTRUE(opts$table_tree_plot)) {
    k_show <- max(1L, min(nrow(df), as.integer(opts$data_plot_show_n)))
    sub_df <- df[seq_len(k_show), , drop = FALSE]
    ci_hdr <- sprintf("%g%% CI for Mean", opts$confidence_interval_interval * 100.0)
    t_rows <- lapply(seq_len(k_show), function(i) {
      list(
        Repetition   = as.integer(sub_df$repetition[i]),
        mean         = sub_df$mean[i],
        n            = as.integer(sub_df$n[i]),
        sd           = sub_df$sd[i],
        lower        = sub_df$lower[i],
        upper        = sub_df$upper[i],
        successfulCI = if (isTRUE(sub_df$success[i])) "Yes" else "No"
      )
    })
    report$table(
      "tree_table",
      "Confidence Interval Table",
      columns = list(
        jaspNg::jasp_col("Repetition",   "Repetition", "int"),
        jaspNg::jasp_col("mean",         "Mean",       "number"),
        jaspNg::jasp_col("n",            "n",          "int"),
        jaspNg::jasp_col("sd",           "SD",         "number"),
        jaspNg::jasp_col("lower",        "Lower",      "number", overtitle = ci_hdr),
        jaspNg::jasp_col("upper",        "Upper",      "number", overtitle = ci_hdr),
        jaspNg::jasp_col("successfulCI", "CI contains \u03BC?", "string")
      ),
      rows = t_rows
    )
  }

  if (isTRUE(opts$data_plot)) {
    win <- .lst_sample_window(
      opts$ci_sample_show_type,
      length(sim$samples),
      single_val = opts$ci_first_or_last_samples,
      start_val  = opts$ci_from_sample,
      stop_val   = opts$ci_to_sample
    )
    vis <- seq.int(win[["from"]], win[["to"]])
    cap_vis <- if (length(vis) > 12L) vis[seq_len(12L)] else vis
    grp_labels <- sprintf("Repetition %d", cap_vis)
    vals_all <- unlist(sim$samples[cap_vis], use.names = FALSE)
    grps_all <- rep(grp_labels, each = opts$n)
    rc_spec <- jaspGraphsNg::jg_raincloud(
      groups        = grps_all,
      values        = vals_all,
      group_order   = grp_labels,
      group_label   = "Repetition",
      value_label   = "Value",
      color_palette = "colorblind",
      selectable    = FALSE,
      width         = 560L,
      height        = 360L
    )
    report$plot("plots/data_distribution", "Data Distribution Plots", rc_spec, width = 560L, height = 360L)
  }

  if (isTRUE(opts$convergence_plot)) {
    c_spec <- .ci_build_convergence_plot(
      df, opts$confidence_interval_interval,
      opts$convergence_zoom_in, opts$convergence_zoom_margin
    )
    report$plot("plots/convergence_plot", "Convergence Plot", c_spec, width = 520L, height = 320L)
  }

  report
}
