# Learn Stats Descriptive Statistics (`LSTdescriptives`).
# Hybrid `input_mode = "multi"` so sequence, random-sample, and D11-encoded
# dataset-variable modes all work seamlessly.

# ── Option Schema ────────────────────────────────────────────────────────────

LSTDescriptivesOptions <- jaspNg::jasp_options(
  lst_desc_data_type               = jaspNg::opt_enum(c("dataSequence", "dataRandom", "dataVariable"), default = "dataSequence"),
  lst_desc_sample_n                = jaspNg::opt_int(default = 100L, min = 1L, max = 50000L),
  lst_desc_sample_seed             = jaspNg::opt_int(default = 123L),
  lst_desc_sample_dist_type        = jaspNg::opt_enum(c("lstSampleDistDiscrete", "lstSampleDistCont"), default = "lstSampleDistDiscrete"),
  ls_desc_discrete_distributions   = jaspNg::opt_enum(c("binomialDist", "poissonDist"), default = "binomialDist", alias = "LSdescDiscreteDistributions"),
  ls_desc_continuous_distributions = jaspNg::opt_enum(c("skewedNormal", "uniform", "normal"), default = "skewedNormal", alias = "LSdescContinuousDistributions"),
  lst_desc_data_sequence_input     = jaspNg::opt_string(default = ""),
  selected_variable                = jaspNg::opt_var(default = NULL),
  # RadioButtonGroup + child RadioButton names
  ls_desc_statistics = jaspNg::opt_enum(
    c("LSdescMean", "LSdescMedian", "LSdescMode", "LSdescMMM", "LSdescRange", "LSdescQR", "LSdescSD", "none"),
    default = "none",
    alias   = "LSdescStatistics"
  ),
  opt_ls_desc_mean   = jaspNg::opt_bool(default = FALSE, alias = "LSdescMean"),
  opt_ls_desc_median = jaspNg::opt_bool(default = FALSE, alias = "LSdescMedian"),
  opt_ls_desc_mode   = jaspNg::opt_bool(default = FALSE, alias = "LSdescMode"),
  opt_ls_desc_mmm    = jaspNg::opt_bool(default = FALSE, alias = "LSdescMMM"),
  opt_ls_desc_range  = jaspNg::opt_bool(default = FALSE, alias = "LSdescRange"),
  opt_ls_desc_qr     = jaspNg::opt_bool(default = FALSE, alias = "LSdescQR"),
  opt_ls_desc_sd     = jaspNg::opt_bool(default = FALSE, alias = "LSdescSD"),
  opt_none           = jaspNg::opt_bool(default = FALSE, alias = "none"),
  ls_desc_explanation      = jaspNg::opt_bool(default = FALSE, alias = "LSdescExplanation"),
  ls_desc_hist_bar         = jaspNg::opt_bool(default = FALSE, alias = "LSdescHistBar"),
  ls_desc_hist_count_or_dens = jaspNg::opt_enum(
    c("LSdescHistCount", "LSdescHistDens"),
    default = "LSdescHistCount",
    alias   = "LSdescHistCountOrDens"
  ),
  opt_ls_desc_hist_count   = jaspNg::opt_bool(default = FALSE, alias = "LSdescHistCount"),
  opt_ls_desc_hist_dens    = jaspNg::opt_bool(default = FALSE, alias = "LSdescHistDens"),
  ls_desc_hist_bar_rugs    = jaspNg::opt_bool(default = TRUE, alias = "LSdescHistBarRugs"),
  desc_bin_width_type      = jaspNg::opt_enum(c("sturges", "scott", "doane", "fd", "manual"), default = "sturges"),
  desc_number_of_bins      = jaspNg::opt_int(default = 30L, min = 3L, max = 10000L),
  ls_desc_dot_plot         = jaspNg::opt_bool(default = TRUE, alias = "LSdescDotPlot"),
  ls_desc_dot_plot_rugs    = jaspNg::opt_bool(default = TRUE, alias = "LSdescDotPlotRugs"),
  desc_color_palette       = jaspNg::opt_enum(c("colorblind", "colorblind3", "viridis", "ggplot2", "gray"), default = "colorblind"),
  # Distribution parameters
  binomial_p               = jaspNg::opt_number(default = 0.5, min = 0.0, max = 1.0, alias = "binomialDistributionSuccessProbability"),
  binomial_n               = jaspNg::opt_int(default = 10L, min = 1L, alias = "binomialDistributionNumberOfTrials"),
  poisson_lambda           = jaspNg::opt_number(default = 1.0, min = 0.0, alias = "poissonDistributionLambda"),
  skewed_normal_location   = jaspNg::opt_number(default = 0.0, alias = "skewedNormalDistributionLocation"),
  skewed_normal_scale      = jaspNg::opt_number(default = 1.0, min = 0.0, alias = "skewedNormalDistributionScale"),
  skewed_normal_shape      = jaspNg::opt_number(default = 100.0, alias = "skewedNormalDistributionShape"),
  uniform_lower            = jaspNg::opt_number(default = 0.0, alias = "uniformDistributionLowerBound"),
  uniform_upper            = jaspNg::opt_number(default = 5.0, alias = "uniformDistributionUpperBound"),
  normal_mean              = jaspNg::opt_number(default = 0.0, alias = "normalDistributionMean"),
  normal_sd                = jaspNg::opt_number(default = 10.0, min = 0.0, alias = "normalDistributionStdDev")
)

# ── Cached Compute Steps ─────────────────────────────────────────────────────

.step_desc_sample_random <- jaspNg::jasp_step(cache = "auto") %jasp% function(n, seed, dist_type,
                                                                               disc_dist, cont_dist,
                                                                               binom_n, binom_p,
                                                                               pois_lambda,
                                                                               sn_xi, sn_omega, sn_alpha,
                                                                               unif_lo, unif_hi,
                                                                               norm_mu, norm_sd) {
  n <- as.integer(n)
  eff_seed <- abs(as.integer(seed))
  jaspNg::jasp_with_optional_seed(TRUE, eff_seed, {
    if (identical(dist_type, "lstSampleDistDiscrete")) {
      if (identical(disc_dist, "binomialDist")) {
        as.numeric(stats::rbinom(n, size = as.integer(binom_n), prob = binom_p))
      } else {
        as.numeric(stats::rpois(n, lambda = max(0.0, pois_lambda)))
      }
    } else {
      if (identical(cont_dist, "skewedNormal")) {
        .lst_rsn(n, xi = sn_xi, omega = max(1e-9, sn_omega), alpha = sn_alpha)
      } else if (identical(cont_dist, "uniform")) {
        lo <- min(unif_lo, unif_hi)
        hi <- max(unif_lo, unif_hi)
        if (hi == lo) rep(lo, n) else stats::runif(n, min = lo, max = hi)
      } else {
        stats::rnorm(n, mean = norm_mu, sd = max(0.0, norm_sd))
      }
    }
  })
}

.desc_compute_stats <- function(vals) {
  n <- length(vals)
  is_int <- suppressWarnings({
    iv <- as.integer(vals)
    !any(is.na(iv)) && all(vals == iv)
  })
  m <- jaspStatsNg::js_safe_mean(vals)
  v <- if (n > 1L) jaspStatsNg::js_safe_var(vals) else NaN
  s <- if (n > 1L) jaspStatsNg::js_safe_std(vals) else NaN
  # Classic LSTdescriptives uses `quantile(x, type = 2)`
  qs <- unname(stats::quantile(vals, probs = c(0.0, 0.25, 0.5, 0.75, 1.0), type = 2, names = FALSE))
  med <- stats::median(vals)

  tab <- table(vals)
  max_freq <- max(tab)
  if (max_freq == 1L && length(tab) == n) {
    modes <- numeric(0)
    mode_count <- 0L
    mode_str <- "None (all values unique)"
  } else {
    modes <- as.numeric(names(tab)[tab == max_freq])
    mode_count <- as.integer(max_freq)
    fmt <- if (is_int) "%d" else "%.2f"
    mode_str <- paste(sprintf(fmt, if (is_int) as.integer(round(modes)) else modes), collapse = ", ")
  }

  list(
    n          = as.integer(n),
    discrete   = isTRUE(is_int),
    mean       = as.numeric(m),
    median     = as.numeric(med),
    modes      = modes,
    mode_count = mode_count,
    mode_str   = mode_str,
    min        = as.numeric(qs[1L]),
    q1         = as.numeric(qs[2L]),
    q2         = as.numeric(qs[3L]),
    q3         = as.numeric(qs[4L]),
    max        = as.numeric(qs[5L]),
    range      = as.numeric(qs[5L] - qs[1L]),
    iqr        = as.numeric(qs[4L] - qs[2L]),
    variance   = as.numeric(v),
    sd         = as.numeric(s)
  )
}

.step_desc_from_view <- jaspNg::jasp_step(cache = "auto") %jasp% function(view, col) {
  df <- view$to_data_frame(include_row_id = TRUE)
  vals <- jaspNg::jasp_to_numeric(df[[col]])
  rids <- as.integer(df[["__row_id"]])
  keep <- is.finite(vals)
  vals <- as.numeric(vals[keep])
  rids <- rids[keep]
  if (length(vals) == 0L) {
    return(list(values = numeric(0), row_ids = integer(0), stats = NULL))
  }
  list(values = vals, row_ids = rids, stats = .desc_compute_stats(vals))
}

.step_desc_from_values <- jaspNg::jasp_step(cache = "auto") %jasp% function(vals) {
  if (length(vals) == 0L) return(NULL)
  .desc_compute_stats(vals)
}

# ── Overlay Reference Lines for Central Tendency / Spread ────────────────────

.desc_stat_vlines <- function(stat_choice, st) {
  if (identical(stat_choice, "none")) return(NULL)
  if (identical(stat_choice, "LSdescMean")) {
    return(data.frame(x = st$mean, label = sprintf("Mean = %.2f", st$mean)))
  }
  if (identical(stat_choice, "LSdescMedian")) {
    return(data.frame(x = st$median, label = sprintf("Median = %.2f", st$median)))
  }
  if (identical(stat_choice, "LSdescMode")) {
    if (length(st$modes) == 0L) return(NULL)
    return(data.frame(x = st$modes, label = rep(sprintf("Mode = %s (n=%d)", st$mode_str, st$mode_count), length(st$modes))))
  }
  if (identical(stat_choice, "LSdescMMM")) {
    rows <- list(
      data.frame(x = st$mean,   label = sprintf("Mean = %.2f", st$mean)),
      data.frame(x = st$median, label = sprintf("Median = %.2f", st$median))
    )
    if (length(st$modes) > 0L) {
      rows[[3L]] <- data.frame(x = st$modes, label = rep(sprintf("Mode = %s", st$mode_str), length(st$modes)))
    }
    return(do.call(rbind, rows))
  }
  if (identical(stat_choice, "LSdescRange")) {
    return(data.frame(
      x     = c(st$min, st$max),
      label = c(sprintf("Min = %.2f", st$min), sprintf("Max = %.2f (Range = %.2f)", st$max, st$range))
    ))
  }
  if (identical(stat_choice, "LSdescQR")) {
    return(data.frame(
      x     = c(st$q1, st$q2, st$q3),
      label = c(sprintf("Q1 = %.2f", st$q1), sprintf("Median (Q2) = %.2f", st$q2),
                sprintf("Q3 = %.2f (IQR = %.2f)", st$q3, st$iqr))
    ))
  }
  if (identical(stat_choice, "LSdescSD")) {
    if (!is.finite(st$sd) || st$sd <= 0.0) return(NULL)
    return(data.frame(
      x     = c(st$mean - st$sd, st$mean, st$mean + st$sd),
      label = c(sprintf("Mean - 1 SD (%.2f)", st$mean - st$sd),
                sprintf("Mean (%.2f)", st$mean),
                sprintf("Mean + 1 SD (%.2f)", st$mean + st$sd))
    ))
  }
  NULL
}

.desc_build_discrete_barplot <- function(vals, x_label, vlines, palette = "colorblind", width = 520L, height = 320L) {
  tab <- table(vals)
  df <- data.frame(x = as.numeric(names(tab)), count = as.integer(tab))
  y_title <- "Counts"

  bars <- jaspGraphsNg::vl_chart(df) |>
    jaspGraphsNg::vl_mark_bar(opacity = 0.82, strokeWidth = 0.6, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x       = jaspGraphsNg::vl_q("x", title = x_label),
      y       = jaspGraphsNg::vl_q("count", title = y_title, scale = jaspGraphsNg::vl_scale(zero = TRUE)),
      tooltip = list(
        jaspGraphsNg::vl_tooltip("x:Q", title = x_label),
        jaspGraphsNg::vl_tooltip("count:Q", title = "Count")
      )
    )

  if (is.null(vlines) || !is.data.frame(vlines) || nrow(vlines) == 0L) {
    return(bars |> jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height)))
  }

  pal <- .lst_palette_colors(palette, n = 8L)
  col_sc <- .lst_vl_color_scale(unique(as.character(vlines$label)), pal)
  rules <- jaspGraphsNg::vl_chart(vlines) |>
    jaspGraphsNg::vl_mark_rule(strokeWidth = 2.0, strokeDash = c(5, 3), clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x       = jaspGraphsNg::vl_q("x", title = x_label),
      color   = jaspGraphsNg::vl_n("label", title = "Summary",
                                   legend = jaspGraphsNg::vl_legend(title = "Summary"),
                                   scale = col_sc),
      tooltip = list(
        jaspGraphsNg::vl_tooltip("label:N", title = "Statistic"),
        jaspGraphsNg::vl_tooltip("x:Q", format = ".3f", title = "Value")
      )
    )

  jaspGraphsNg::vl_layer(bars, rules) |>
    jaspGraphsNg::vl_resolve_scale(color = "shared") |>
    jaspGraphsNg::vl_resolve_legend(color = "shared") |>
    jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
}

.desc_explanation_text <- function(stat_choice) {
  switch(
    stat_choice,
    LSdescMean   = "The **mean** is the arithmetic average of all observations (`sum(x) / n`), acting as the balance point of the distribution.",
    LSdescMedian = "The **median** is the middle value splitting the ordered observations into two equal 50% halves, making it resistant to extreme outliers.",
    LSdescMode   = "The **mode** is the most frequently occurring value in the sample; distributions can be unimodal, multimodal, or have no mode when all values are unique.",
    LSdescMMM    = "Comparing **mean**, **median**, and **mode** reveals skewness: in symmetric distributions they coincide, whereas in skewed distributions the mean is pulled toward the longer tail.",
    LSdescRange  = "The **range** (`max - min`) measures the total span between the smallest and largest observations.",
    LSdescQR     = "The **quartiles** (Q1, Q2/Median, Q3) divide the ordered data into four 25% segments; the **interquartile range** (`IQR = Q3 - Q1`) captures the middle 50% spread.",
    LSdescSD     = "The **standard deviation** (`SD`) measures the typical distance of observations from the mean (the square root of the average squared deviation).",
    "Select a central tendency or spread measure to display an explanation."
  )
}

# ── Analysis 5: LSTdescriptives ──────────────────────────────────────────────

#' Learn Stats Descriptive Statistics (NEO R NG).
#' @export
LSTdescriptives <- jaspNg::jasp_analysis(
  "LSTdescriptives",
  options    = LSTDescriptivesOptions,
  input_mode = "multi"
) %jasp% function(datasets, opts) {
  report <- jaspNg::jasp_report()
  data <- .lst_first_dataset(datasets)

  stat_choice <- .lst_resolve_radio(
    opts$ls_desc_statistics,
    c("LSdescMean", "LSdescMedian", "LSdescMode", "LSdescMMM", "LSdescRange", "LSdescQR", "LSdescSD", "none"),
    flag_values = list(
      LSdescMean   = opts$opt_ls_desc_mean,
      LSdescMedian = opts$opt_ls_desc_median,
      LSdescMode   = opts$opt_ls_desc_mode,
      LSdescMMM    = opts$opt_ls_desc_mmm,
      LSdescRange  = opts$opt_ls_desc_range,
      LSdescQR     = opts$opt_ls_desc_qr,
      LSdescSD     = opts$opt_ls_desc_sd,
      none         = opts$opt_none
    ),
    default = "none"
  )

  hist_mode <- .lst_resolve_radio(
    opts$ls_desc_hist_count_or_dens,
    c("LSdescHistCount", "LSdescHistDens"),
    flag_values = list(
      LSdescHistCount = opts$opt_ls_desc_hist_count,
      LSdescHistDens  = opts$opt_ls_desc_hist_dens
    ),
    default = "LSdescHistCount"
  )

  input_type <- opts$lst_desc_data_type
  vals <- numeric(0)
  rids <- NULL
  x_label <- "Observations"
  st <- NULL

  if (identical(input_type, "dataSequence")) {
    raw_txt <- trimws(as.character(opts$lst_desc_data_sequence_input %||% ""))
    if (!nzchar(raw_txt)) {
      report$callout(
        "empty_sequence",
        "Enter a comma-, semicolon-, or newline-separated sequence of numbers to visualize descriptive statistics.",
        level = "info",
        title = "Enter Data Sequence"
      )
      return(report)
    }
    toks <- unlist(strsplit(raw_txt, "[,;\\s]+", perl = TRUE), use.names = FALSE)
    toks <- toks[nzchar(toks)]
    parsed <- suppressWarnings(as.numeric(toks))
    if (length(parsed) == 0L || any(!is.finite(parsed))) {
      report$callout(
        "invalid_sequence",
        "Could not parse sequence as finite numbers. Please enter comma-separated numeric values (e.g., 1, 2, 3, 4, 5).",
        level = "warning",
        title = "Invalid Sequence"
      )
      return(report)
    }
    vals <- parsed
    st <- .step_desc_from_values(vals)
  } else if (identical(input_type, "dataRandom")) {
    vals <- .step_desc_sample_random(
      n           = opts$lst_desc_sample_n,
      seed        = opts$lst_desc_sample_seed,
      dist_type   = opts$lst_desc_sample_dist_type,
      disc_dist   = opts$ls_desc_discrete_distributions,
      cont_dist   = opts$ls_desc_continuous_distributions,
      binom_n     = opts$binomial_n,
      binom_p     = opts$binomial_p,
      pois_lambda = opts$poisson_lambda,
      sn_xi       = opts$skewed_normal_location,
      sn_omega    = opts$skewed_normal_scale,
      sn_alpha    = opts$skewed_normal_shape,
      unif_lo     = opts$uniform_lower,
      unif_hi     = opts$uniform_upper,
      norm_mu     = opts$normal_mean,
      norm_sd     = opts$normal_sd
    )
    st <- .step_desc_from_values(vals)
  } else {
    if (.lst_null_or_empty(opts$selected_variable)) {
      report$callout(
        "no_variable",
        "Select a scale variable from the active dataset.",
        level = "info",
        title = "Select Variable"
      )
      return(report)
    }
    col <- as.character(opts$selected_variable)[1L]
    if (is.null(data) || !(col %in% data$columns)) {
      report$callout(
        "missing_variable",
        sprintf("Variable '%s' was not found in the active dataset.", jaspNg::jasp_decode(col)),
        level = "warning",
        title = "Missing Variable"
      )
      return(report)
    }
    view <- data$select(col)
    x_label <- view$display_name(col)
    ext <- .step_desc_from_view(view, col)
    vals <- ext$values
    rids <- ext$row_ids
    st <- ext$stats
    if (length(vals) == 0L || is.null(st)) {
      report$callout(
        "empty_variable",
        sprintf("Variable '%s' has no finite numeric observations.", x_label),
        level = "warning",
        title = "Empty Variable"
      )
      return(report)
    }
  }

  # Always emit clean Descriptive Statistics summary table
  report$table(
    "descriptives_summary",
    sprintf("Descriptive Statistics \u2014 %s", x_label),
    columns = list(
      jaspNg::jasp_col("n",        "n",        "int"),
      jaspNg::jasp_col("mean",     "Mean",     "number"),
      jaspNg::jasp_col("median",   "Median",   "number"),
      jaspNg::jasp_col("mode",     "Mode",     "string"),
      jaspNg::jasp_col("sd",       "Std. Dev.", "number"),
      jaspNg::jasp_col("variance", "Variance", "number"),
      jaspNg::jasp_col("min",      "Min",      "number"),
      jaspNg::jasp_col("q1",       "Q1",       "number"),
      jaspNg::jasp_col("q3",       "Q3",       "number"),
      jaspNg::jasp_col("iqr",      "IQR",      "number"),
      jaspNg::jasp_col("max",      "Max",      "number"),
      jaspNg::jasp_col("range",    "Range",    "number")
    ),
    rows = list(list(
      n        = st$n,
      mean     = st$mean,
      median   = st$median,
      mode     = st$mode_str,
      sd       = st$sd,
      variance = st$variance,
      min      = st$min,
      q1       = st$q1,
      q3       = st$q3,
      iqr      = st$iqr,
      max      = st$max,
      range    = st$range
    ))
  )

  # Zero-variance guard for SD visualization (mirrors Classic `.plotErrors`)
  zero_var_err <- identical(stat_choice, "LSdescSD") && (!is.finite(st$sd) || st$sd == 0.0)
  if (zero_var_err) {
    report$callout(
      "zero_variance",
      "No variance: All values are equal.",
      level = "warning",
      title = "No Variance"
    )
  }

  vlines <- if (zero_var_err) NULL else .desc_stat_vlines(stat_choice, st)

  if (isTRUE(opts$ls_desc_explanation) && !identical(stat_choice, "none")) {
    report$text("explanation_text", .desc_explanation_text(stat_choice), title = "Explanation")
  }

  if (isTRUE(opts$ls_desc_hist_bar) && !zero_var_err) {
    if (isTRUE(st$discrete)) {
      b_spec <- .desc_build_discrete_barplot(vals, x_label, vlines, palette = opts$desc_color_palette)
      report$plot("plots/barplot", "Barplot", b_spec, width = 520L, height = 320L)
    } else {
      h_spec <- .lst_vl_histogram(
        vals,
        x_label        = x_label,
        bin_width_type = opts$desc_bin_width_type,
        manual_bins    = opts$desc_number_of_bins,
        density        = identical(hist_mode, "LSdescHistDens"),
        show_rugs      = isTRUE(opts$ls_desc_hist_bar_rugs),
        vlines         = vlines,
        palette        = opts$desc_color_palette,
        width          = 520L,
        height         = 320L
      )
      report$plot("plots/histogram", "Histogram", h_spec, width = 520L, height = 320L)
    }
  }

  if (isTRUE(opts$ls_desc_dot_plot) && !zero_var_err) {
    dp_spec <- .lst_vl_dotplot(
      vals,
      x_label   = x_label,
      row_ids   = rids,
      show_rugs = isTRUE(opts$ls_desc_dot_plot_rugs),
      vlines    = vlines,
      palette   = opts$desc_color_palette,
      n_bins    = min(40L, max(10L, as.integer(round(sqrt(st$n) * 2.5)))),
      width     = 520L,
      height    = 320L
    )
    report$plot("plots/dotplot", "Dotplot", dp_spec, width = 520L, height = 320L)
  }

  report
}
