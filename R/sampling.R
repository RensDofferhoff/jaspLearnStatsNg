# Central Limit Theorem, Standard Error, and Sample Variability
# (`LSTcentralLimitTheorem`, `LSTstandardError`, `LSTsampleVariability`).
# All three are pure 0-input simulations (`input_mode = "none"`).

# ── Option Schemas ───────────────────────────────────────────────────────────

LSTCentralLimitTheoremOptions <- jaspNg::jasp_options(
  clt_parent_distribution  = jaspNg::opt_enum(c("normal", "uniform", "skewed"), default = "normal"),
  parent_show              = jaspNg::opt_bool(default = TRUE),
  parent_explain           = jaspNg::opt_bool(default = FALSE),
  clt_mean                 = jaspNg::opt_number(default = 0.0),
  clt_std_dev              = jaspNg::opt_number(default = 1.0, min = 1e-6),
  clt_range                = jaspNg::opt_number(default = 1.0, min = 1e-6),
  clt_skew_direction       = jaspNg::opt_enum(c("left", "right"), default = "left"),
  clt_skew_intensity       = jaspNg::opt_enum(c("low", "medium", "high"), default = "low"),
  clt_sample_size          = jaspNg::opt_int(default = 30L, min = 1L, max = 50000L),
  clt_sample_amount        = jaspNg::opt_int(default = 100L, min = 1L, max = 50000L),
  samples_show             = jaspNg::opt_bool(default = TRUE),
  samples_show_rugs        = jaspNg::opt_bool(default = TRUE),
  samples_explain          = jaspNg::opt_bool(default = FALSE),
  clt_sample_seed          = jaspNg::opt_int(default = 1L),
  clt_sample_show_type     = jaspNg::opt_enum(c("first", "last", "range", "all"), default = "first"),
  clt_first_or_last_samples = jaspNg::opt_int(default = 7L, min = 1L),
  clt_from_sample          = jaspNg::opt_int(default = 1L, min = 1L),
  clt_to_sample            = jaspNg::opt_int(default = 7L, min = 1L),
  sampling_dist_show       = jaspNg::opt_bool(default = TRUE),
  sampling_dist_show_normal = jaspNg::opt_bool(default = TRUE),
  sampling_dist_show_rugs  = jaspNg::opt_bool(default = TRUE),
  sampling_dist_explain    = jaspNg::opt_bool(default = FALSE),
  clt_color_palette        = jaspNg::opt_enum(c("colorblind", "colorblind3", "viridis", "ggplot2", "gray"), default = "colorblind"),
  clt_bin_width_type       = jaspNg::opt_enum(c("sturges", "scott", "doane", "fd", "manual"), default = "sturges"),
  clt_number_of_bins       = jaspNg::opt_int(default = 30L, min = 3L, max = 10000L)
)

LSTStandardErrorOptions <- LSTCentralLimitTheoremOptions

LSTSampleVariabilityOptions <- jaspNg::jasp_options(
  sv_parent_size_type      = jaspNg::opt_enum(c("svParentInfinite", "svParentFinite"), default = "svParentInfinite"),
  sv_parent_size           = jaspNg::opt_int(default = 100L, min = 1L, max = 100000L),
  clt_parent_distribution  = jaspNg::opt_enum(c("normal", "uniform", "skewed", "binomial"), default = "normal"),
  parent_show              = jaspNg::opt_bool(default = TRUE),
  parent_explain           = jaspNg::opt_bool(default = FALSE),
  clt_mean                 = jaspNg::opt_number(default = 0.0),
  clt_std_dev              = jaspNg::opt_number(default = 1.0, min = 1e-6),
  clt_range                = jaspNg::opt_number(default = 1.0, min = 1e-6),
  clt_skew_direction       = jaspNg::opt_enum(c("left", "right"), default = "left"),
  clt_skew_intensity       = jaspNg::opt_enum(c("low", "medium", "high"), default = "low"),
  binom_prob               = jaspNg::opt_number(default = 0.5, min = 0.01, max = 1.0),
  clt_sample_size          = jaspNg::opt_int(default = 10L, min = 1L, max = 50000L),
  clt_sample_amount        = jaspNg::opt_int(default = 10L, min = 1L, max = 50000L),
  samples_show             = jaspNg::opt_bool(default = TRUE),
  samples_show_rugs        = jaspNg::opt_bool(default = TRUE),
  samples_explain          = jaspNg::opt_bool(default = FALSE),
  clt_sample_seed          = jaspNg::opt_int(default = 1L),
  sv_sample_show_type      = jaspNg::opt_enum(c("first", "last", "range", "all"), default = "first"),
  sv_first_or_last_samples = jaspNg::opt_int(default = 7L, min = 1L),
  sv_from_sample           = jaspNg::opt_int(default = 1L, min = 1L),
  sv_to_sample             = jaspNg::opt_int(default = 7L, min = 1L),
  clt_color_palette        = jaspNg::opt_enum(c("colorblind", "colorblind3", "viridis", "ggplot2", "gray"), default = "colorblind"),
  clt_bin_width_type       = jaspNg::opt_enum(c("sturges", "scott", "doane", "fd", "manual"), default = "sturges"),
  clt_number_of_bins       = jaspNg::opt_int(default = 30L, min = 3L, max = 10000L)
)

# ── Cached Simulation Step ───────────────────────────────────────────────────

.clt_skew_alpha <- function(intensity, direction, for_plot = FALSE) {
  mag <- if (isTRUE(for_plot)) {
    switch(intensity, low = 2.0, medium = 5.0, high = 50.0, 2.0)
  } else {
    switch(intensity, low = 1.5, medium = 3.0, high = 10.0, 1.5)
  }
  if (identical(direction, "left")) -mag else mag
}

.clt_parent_sd <- function(distribution, sd_val, range_val, binom_prob = 0.5) {
  if (identical(distribution, "uniform")) {
    range_val / sqrt(12.0)
  } else if (identical(distribution, "binomial")) {
    sqrt(binom_prob * (1.0 - binom_prob))
  } else {
    sd_val
  }
}

.step_clt_simulate <- jaspNg::jasp_step(cache = "auto") %jasp% function(distribution, mean_val, sd_val,
                                                                        range_val, skew_dir, skew_int,
                                                                        binom_prob, sample_size,
                                                                        sample_amount, seed,
                                                                        finite_size = NULL) {
  n <- as.integer(sample_size)
  k <- as.integer(sample_amount)
  is_finite <- !is.null(finite_size)
  pop_n <- if (is_finite) as.integer(finite_size) else 100000L
  eff_seed <- abs(as.integer(seed))

  jaspNg::jasp_with_optional_seed(TRUE, eff_seed, {
    pop_x <- if (identical(distribution, "normal")) {
      raw <- stats::rnorm(pop_n, mean = mean_val, sd = sd_val)
      if (pop_n > 1L) {
        s <- jaspStatsNg::js_safe_std(raw)
        m <- jaspStatsNg::js_safe_mean(raw)
        if (is.finite(s) && s > 0.0) mean_val + sd_val * (raw - m) / s else raw
      } else {
        raw
      }
    } else if (identical(distribution, "uniform")) {
      lo <- mean_val - range_val / 2.0
      hi <- mean_val + range_val / 2.0
      raw <- stats::runif(pop_n, min = lo, max = hi)
      raw - mean(raw) + mean_val
    } else if (identical(distribution, "skewed")) {
      alpha <- .clt_skew_alpha(skew_int, skew_dir, for_plot = FALSE)
      .lst_scaled_skew_normal(pop_n, xi = mean_val, omega = sd_val, alpha = alpha)
    } else {
      n1 <- as.integer(round(pop_n * binom_prob))
      n2 <- max(0L, pop_n - n1)
      c(rep(1.0, n1), rep(2.0, n2))
    }

    samples <- vector("list", k)
    indices <- if (is_finite) vector("list", k) else NULL
    if (!is_finite) {
      for (i in seq_len(k)) {
        if ((i %% 250L) == 0L) jaspNg::jasp_check_cancelled()
        samples[[i]] <- sample(pop_x, size = n, replace = TRUE)
      }
    } else {
      avail <- seq_len(length(pop_x))
      for (i in seq_len(k)) {
        if ((i %% 250L) == 0L) jaspNg::jasp_check_cancelled()
        pick <- sample(avail, size = n, replace = FALSE)
        indices[[i]] <- pick
        samples[[i]] <- pop_x[pick]
        avail <- setdiff(avail, pick)
      }
    }

    sample_means <- vapply(samples, jaspStatsNg::js_safe_mean, numeric(1L))
    sample_sds <- vapply(samples, function(s) if (length(s) > 1L) jaspStatsNg::js_safe_std(s) else NaN, numeric(1L))
    sample_ses <- sample_sds / sqrt(n)

    list(
      pop_x        = if (is_finite) pop_x else NULL,
      samples      = samples,
      indices      = indices,
      sample_means = sample_means,
      sample_sds   = sample_sds,
      sample_ses   = sample_ses,
      mean_of_means = jaspStatsNg::js_safe_mean(sample_means),
      sd_of_means   = if (k > 1L) jaspStatsNg::js_safe_std(sample_means) else NaN
    )
  })
}

# ── Shared Sampling Plot Builders ────────────────────────────────────────────

.clt_build_parent_plot <- function(distribution, mean_val, sd_val, range_val, skew_dir, skew_int,
                                   binom_prob = 0.5, palette = "colorblind",
                                   show_mean = TRUE, show_sd = FALSE) {
  pal <- .lst_palette_colors(palette, n = 8L)

  if (identical(distribution, "binomial")) {
    df <- data.frame(
      category = c("Outcome 1", "Outcome 2"),
      prob     = c(binom_prob, 1.0 - binom_prob)
    )
    col_sc <- .lst_vl_color_scale(c("Outcome 1", "Outcome 2"), pal[1:2])
    return(
      jaspGraphsNg::vl_chart(df) |>
        jaspGraphsNg::vl_mark_bar(opacity = 0.85, strokeWidth = 0.8, clip = TRUE) |>
        jaspGraphsNg::vl_encode(
          x       = jaspGraphsNg::vl_n("category", title = "Outcome", sort = c("Outcome 1", "Outcome 2")),
          y       = jaspGraphsNg::vl_q("prob", title = "Probability", scale = jaspGraphsNg::vl_scale(domain = as.list(c(0, 1)))),
          color   = jaspGraphsNg::vl_n("category", title = "Outcome",
                                       legend = jaspGraphsNg::vl_legend(title = "Outcome"),
                                       scale = col_sc),
          tooltip = list(
            jaspGraphsNg::vl_tooltip("category:N", title = "Outcome"),
            jaspGraphsNg::vl_tooltip("prob:Q", format = ".3f", title = "Probability")
          )
        ) |>
        jaspGraphsNg::vl_properties(width = 520L, height = 300L)
    )
  }

  eff_sd <- .clt_parent_sd(distribution, sd_val, range_val)
  lo_x <- mean_val - 4.0 * eff_sd
  hi_x <- mean_val + 4.0 * eff_sd
  xs <- seq(lo_x, hi_x, length.out = 260L)

  ys <- if (identical(distribution, "normal")) {
    stats::dnorm(xs, mean = mean_val, sd = eff_sd)
  } else if (identical(distribution, "uniform")) {
    u_lo <- mean_val - range_val / 2.0
    u_hi <- mean_val + range_val / 2.0
    stats::dunif(xs, min = u_lo, max = u_hi)
  } else {
    # Exact analytical density of rescaled SN(alpha) with mean = mean_val and sd = eff_sd
    alpha <- .clt_skew_alpha(skew_int, skew_dir, for_plot = TRUE)
    delta <- alpha / sqrt(1.0 + alpha * alpha)
    mu_z <- delta * sqrt(2.0 / pi)
    sd_z <- sqrt(max(1e-12, 1.0 - 2.0 * delta * delta / pi))
    omega_eff <- eff_sd / sd_z
    xi_eff <- mean_val - omega_eff * mu_z
    .lst_dsn(xs, xi = xi_eff, omega = omega_eff, alpha = alpha)
  }

  df_curve <- data.frame(x = xs, y = ys)
  y_max <- max(ys, na.rm = TRUE)
  y_dom <- jaspGraphsNg::vl_scale(domain = as.list(c(0.0, y_max * 1.18)))
  x_dom <- jaspGraphsNg::vl_scale(domain = as.list(c(lo_x, hi_x)))

  area_l <- jaspGraphsNg::vl_chart(df_curve) |>
    jaspGraphsNg::vl_mark_area(opacity = 0.25, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x = jaspGraphsNg::vl_q("x", title = "Value", scale = x_dom),
      y = jaspGraphsNg::vl_q("y", title = "Density", scale = y_dom)
    )
  line_l <- jaspGraphsNg::vl_chart(df_curve) |>
    jaspGraphsNg::vl_mark_line(strokeWidth = 2.0, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x       = jaspGraphsNg::vl_q("x", title = "Value", scale = x_dom),
      y       = jaspGraphsNg::vl_q("y", title = "Density", scale = y_dom),
      tooltip = list(
        jaspGraphsNg::vl_tooltip("x:Q", format = ".3f", title = "Value"),
        jaspGraphsNg::vl_tooltip("y:Q", format = ".4f", title = "Density")
      )
    )

  layers <- list(area_l, line_l)
  ref_rows <- list()
  if (isTRUE(show_mean)) {
    ref_rows[[length(ref_rows) + 1L]] <- data.frame(
      x     = mean_val,
      label = sprintf("Mean (%.2f)", mean_val)
    )
  }
  if (isTRUE(show_sd)) {
    sd_lbl <- sprintf("Mean +/- 1 SD (SD = %.2f)", eff_sd)
    ref_rows[[length(ref_rows) + 1L]] <- data.frame(
      x     = c(mean_val - eff_sd, mean_val + eff_sd),
      label = c(sd_lbl, sd_lbl)
    )
  }
  has_ref <- length(ref_rows) > 0L
  if (has_ref) {
    ref_df <- do.call(rbind, ref_rows)
    col_sc <- .lst_vl_color_scale(unique(ref_df$label), pal[c(3L, 2L, 4L)])
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(ref_df) |>
      jaspGraphsNg::vl_mark_rule(strokeWidth = 2.0, strokeDash = c(5, 3), clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x       = jaspGraphsNg::vl_q("x", title = "Value", scale = x_dom),
        color   = jaspGraphsNg::vl_n("label", title = "Parameter",
                                     legend = jaspGraphsNg::vl_legend(title = "Parameter"),
                                     scale = col_sc),
        tooltip = list(
          jaspGraphsNg::vl_tooltip("label:N", title = "Parameter"),
          jaspGraphsNg::vl_tooltip("x:Q", format = ".3f", title = "Value")
        )
      )
  }

  spec <- do.call(jaspGraphsNg::vl_layer, layers) |>
    jaspGraphsNg::vl_properties(width = 520L, height = 300L)
  if (has_ref) {
    spec <- spec |>
      jaspGraphsNg::vl_resolve_scale(color = "shared") |>
      jaspGraphsNg::vl_resolve_legend(color = "shared")
  }
  spec
}

# Build a faceted multi-sample grid (capped at 24 panels so Vega-Lite stays responsive).
.clt_build_samples_grid <- function(sim_res, visible_idx, distribution, bin_width_type,
                                    manual_bins, show_rugs, palette,
                                    show_mean = TRUE, show_sd = FALSE, show_se = FALSE) {
  pal <- .lst_palette_colors(palette, n = 8L)
  cap_idx <- if (length(visible_idx) > 24L) visible_idx[seq_len(24L)] else visible_idx
  panel_order <- sprintf("Sample %d", cap_idx)

  if (identical(distribution, "binomial")) {
    rows <- lapply(seq_along(cap_idx), function(j) {
      idx <- cap_idx[j]
      s <- sim_res$samples[[idx]]
      c1 <- sum(s == 1.0)
      c2 <- sum(s == 2.0)
      data.frame(
        panel    = rep(panel_order[j], 2L),
        category = c("Outcome 1", "Outcome 2"),
        count    = as.integer(c(c1, c2))
      )
    })
    df_all <- do.call(rbind, rows)
    col_sc <- .lst_vl_color_scale(c("Outcome 1", "Outcome 2"), pal[1:2])
    base <- jaspGraphsNg::vl_chart(df_all) |>
      jaspGraphsNg::vl_mark_bar(opacity = 0.85, strokeWidth = 0.6, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x       = jaspGraphsNg::vl_n("category", title = "", sort = c("Outcome 1", "Outcome 2")),
        y       = jaspGraphsNg::vl_q("count", title = "Count", scale = jaspGraphsNg::vl_scale(zero = TRUE)),
        color   = jaspGraphsNg::vl_n("category", title = "Outcome",
                                     legend = jaspGraphsNg::vl_legend(title = "Outcome"),
                                     scale = col_sc),
        tooltip = list(
          jaspGraphsNg::vl_tooltip("panel:N", title = "Sample"),
          jaspGraphsNg::vl_tooltip("category:N", title = "Outcome"),
          jaspGraphsNg::vl_tooltip("count:Q", title = "Count")
        )
      ) |>
      jaspGraphsNg::vl_properties(width = 240L, height = 160L)
    return(
      jaspGraphsNg::vl_facet(
        base,
        facet   = jaspGraphsNg::vl_o("panel", title = NULL, sort = panel_order),
        columns = 2L
      )
    )
  }

  # Continuous samples: shared bin grid across visible samples -> single clean faceted VL6 spec
  all_vals <- unlist(sim_res$samples[cap_idx], use.names = FALSE)
  edges <- .lst_histogram_edges(all_vals, bin_width_type = bin_width_type, manual_bins = manual_bins)
  x_dom <- jaspGraphsNg::vl_scale(domain = as.list(range(edges)))

  # Build per-panel individual charts and arrange in a 2-column vconcat/hconcat grid
  panel_charts <- lapply(seq_along(cap_idx), function(j) {
    idx <- cap_idx[j]
    s <- sim_res$samples[[idx]]
    m_i <- sim_res$sample_means[idx]
    sd_i <- sim_res$sample_sds[idx]
    se_i <- sim_res$sample_ses[idx]

    h <- .lst_with_null_device(graphics::hist(s, breaks = edges, plot = FALSE, right = FALSE))
    hdf <- data.frame(
      bin_start = as.numeric(h$breaks[-length(h$breaks)]),
      bin_end   = as.numeric(h$breaks[-1L]),
      count     = as.integer(h$counts)
    )
    subtitle_parts <- character(0)
    if (isTRUE(show_mean) && is.finite(m_i)) subtitle_parts <- c(subtitle_parts, sprintf("M=%.2f", m_i))
    if (isTRUE(show_sd) && is.finite(sd_i))   subtitle_parts <- c(subtitle_parts, sprintf("SD=%.2f", sd_i))
    if (isTRUE(show_se) && is.finite(se_i))   subtitle_parts <- c(subtitle_parts, sprintf("SE=%.2f", se_i))
    ttl <- if (length(subtitle_parts) > 0L) {
      sprintf("Sample %d (%s)", idx, paste(subtitle_parts, collapse = ", "))
    } else {
      sprintf("Sample %d", idx)
    }

    bars <- jaspGraphsNg::vl_chart(hdf) |>
      jaspGraphsNg::vl_mark_bar(opacity = 0.78, strokeWidth = 0.5, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x       = jaspGraphsNg::vl_q("bin_start", bin = list(binned = TRUE), title = "Value", scale = x_dom),
        x2      = jaspGraphsNg::vl_field("bin_end"),
        y       = jaspGraphsNg::vl_q("count", title = "Count", scale = jaspGraphsNg::vl_scale(zero = TRUE)),
        tooltip = list(
          jaspGraphsNg::vl_tooltip("bin_start:Q", format = ".2f", title = "Bin Start"),
          jaspGraphsNg::vl_tooltip("bin_end:Q", format = ".2f", title = "Bin End"),
          jaspGraphsNg::vl_tooltip("count:Q", title = "Count")
        )
      )
    p_layers <- list(bars)
    if (isTRUE(show_rugs)) {
      r_n <- min(length(s), 500L)
      p_layers[[length(p_layers) + 1L]] <- jaspGraphsNg::vl_chart(data.frame(x = s[seq_len(r_n)], y = rep(0.0, r_n))) |>
        jaspGraphsNg::vl_mark_tick(thickness = 1.0, size = 6, opacity = 0.55, clip = TRUE) |>
        jaspGraphsNg::vl_encode(
          x = jaspGraphsNg::vl_q("x", title = "Value", scale = x_dom),
          y = jaspGraphsNg::vl_q("y", title = "Count")
        )
    }
    if (isTRUE(show_mean) && is.finite(m_i)) {
      p_layers[[length(p_layers) + 1L]] <- jaspGraphsNg::vl_chart(data.frame(x = m_i)) |>
        jaspGraphsNg::vl_mark_rule(strokeWidth = 2.0, strokeDash = c(4, 3), clip = TRUE) |>
        jaspGraphsNg::vl_encode(
          x       = jaspGraphsNg::vl_q("x", title = "Value", scale = x_dom),
          tooltip = list(jaspGraphsNg::vl_tooltip("x:Q", format = ".3f", title = "Sample Mean"))
        )
    }
    do.call(jaspGraphsNg::vl_layer, p_layers) |>
      jaspGraphsNg::vl_properties(width = 260L, height = 165L, title = ttl)
  })

  if (length(panel_charts) == 1L) return(panel_charts[[1L]])
  rows <- list()
  i <- 1L
  while (i <= length(panel_charts)) {
    if (i + 1L <= length(panel_charts)) {
      rows[[length(rows) + 1L]] <- jaspGraphsNg::vl_hconcat(panel_charts[[i]], panel_charts[[i + 1L]])
    } else {
      rows[[length(rows) + 1L]] <- panel_charts[[i]]
    }
    i <- i + 2L
  }
  if (length(rows) == 1L) return(rows[[1L]])
  do.call(jaspGraphsNg::vl_vconcat, rows)
}

# Build Sampling Distribution of the Mean plot (histogram + mean + optional normal overlay + optional SD band).
.clt_build_sampling_dist_plot <- function(sim_res, opts, show_sd = FALSE, x_axis_to_scale = FALSE) {
  means <- sim_res$sample_means
  m_means <- sim_res$mean_of_means
  sd_means <- sim_res$sd_of_means
  n_samples <- length(means)

  x_dom <- if (isTRUE(x_axis_to_scale)) {
    p_sd <- .clt_parent_sd(opts$clt_parent_distribution, opts$clt_std_dev, opts$clt_range)
    c(opts$clt_mean - 3.5 * p_sd, opts$clt_mean + 3.5 * p_sd)
  } else {
    NULL
  }

  normal_ov <- NULL
  if (isTRUE(opts$sampling_dist_show_normal) && is.finite(sd_means) && sd_means > 0.0 && n_samples >= 2L) {
    edges <- .lst_histogram_edges(means, bin_width_type = opts$clt_bin_width_type, manual_bins = opts$clt_number_of_bins)
    lo_g <- min(edges[1L], m_means - 3.5 * sd_means)
    hi_g <- max(edges[length(edges)], m_means + 3.5 * sd_means)
    if (!is.null(x_dom)) {
      lo_g <- min(lo_g, x_dom[1L])
      hi_g <- max(hi_g, x_dom[2L])
    }
    gx <- seq(lo_g, hi_g, length.out = 200L)
    normal_ov <- data.frame(
      x      = gx,
      y      = stats::dnorm(gx, mean = m_means, sd = sd_means),
      series = rep("Normal Approximation", length(gx))
    )
  }

  vlines_list <- list(data.frame(x = m_means, label = sprintf("Mean of Means (%.3f)", m_means)))
  if (isTRUE(show_sd) && is.finite(sd_means) && sd_means > 0.0) {
    se_lbl <- sprintf("Mean +/- 1 SE (%.3f)", sd_means)
    vlines_list[[2L]] <- data.frame(x = c(m_means - sd_means, m_means + sd_means), label = c(se_lbl, se_lbl))
  }
  vlines_df <- do.call(rbind, vlines_list)

  .lst_vl_histogram(
    means,
    x_label        = "Sample Mean",
    bin_width_type = opts$clt_bin_width_type,
    manual_bins    = opts$clt_number_of_bins,
    density        = TRUE,
    show_rugs      = isTRUE(opts$sampling_dist_show_rugs),
    vlines         = vlines_df,
    normal_overlay = normal_ov,
    x_domain       = x_dom,
    palette        = opts$clt_color_palette,
    width          = 520L,
    height         = 300L
  )
}

# Build finite-population stacked dotplots for Sample Variability.
.sv_build_finite_pop_plot <- function(pop_x, distribution, palette = "colorblind") {
  pal <- .lst_palette_colors(palette, n = 8L)
  if (identical(distribution, "binomial")) {
    n <- length(pop_x)
    dummy_x <- jaspNg::jasp_with_seed(123L, sort(stats::runif(n, -3.0, 3.0)))
    df <- .lst_stacked_dotplot_df(dummy_x, n_bins = min(30L, max(10L, n %/% 3L)))
    df$outcome <- ifelse(pop_x[df$idx] == 1.0, "Outcome 1", "Outcome 2")
    col_sc <- .lst_vl_color_scale(c("Outcome 1", "Outcome 2"), pal[1:2])
    return(
      jaspGraphsNg::vl_chart(df) |>
        jaspGraphsNg::vl_mark_circle(size = 55, opacity = 0.88, clip = TRUE) |>
        jaspGraphsNg::vl_encode(
          x       = jaspGraphsNg::vl_q("x", title = "Population Units"),
          y       = jaspGraphsNg::vl_q("y", title = "Count", scale = jaspGraphsNg::vl_scale(zero = TRUE)),
          color   = jaspGraphsNg::vl_n("outcome", title = "Outcome",
                                       legend = jaspGraphsNg::vl_legend(title = "Outcome"),
                                       scale = col_sc),
          tooltip = list(
            jaspGraphsNg::vl_tooltip("outcome:N", title = "Outcome"),
            jaspGraphsNg::vl_tooltip("y:Q", title = "Stack")
          )
        ) |>
        jaspGraphsNg::vl_properties(width = 520L, height = 300L)
    )
  }

  m_pop <- jaspStatsNg::js_safe_mean(pop_x)
  vl_df <- data.frame(x = m_pop, label = sprintf("Population Mean (%.2f)", m_pop))
  .lst_vl_dotplot(
    pop_x,
    x_label   = "Population Value",
    show_rugs = FALSE,
    vlines    = vl_df,
    palette   = palette,
    n_bins    = min(35L, max(10L, length(pop_x) %/% 3L)),
    width     = 520L,
    height    = 300L
  )
}

.sv_build_finite_samples_grid <- function(sim_res, visible_idx, distribution, palette = "colorblind") {
  pal <- .lst_palette_colors(palette, n = 8L)
  pop_x <- sim_res$pop_x
  n_pop <- length(pop_x)
  cap_idx <- if (length(visible_idx) > 20L) visible_idx[seq_len(20L)] else visible_idx
  base_vals <- if (identical(distribution, "binomial")) {
    jaspNg::jasp_with_seed(123L, sort(stats::runif(n_pop, -3.0, 3.0)))
  } else {
    pop_x
  }
  base_df <- .lst_stacked_dotplot_df(base_vals, n_bins = min(30L, max(10L, n_pop %/% 3L)))
  col_dom <- c("Current Sample", "Remaining", "Previously Sampled")
  col_sc <- .lst_vl_color_scale(col_dom, c(pal[1L], "#888888", "#D3D3D3"))

  rows_all <- list()
  prev_taken <- integer(0)
  for (j in seq_along(cap_idx)) {
    s_idx <- cap_idx[j]
    cur <- sim_res$indices[[s_idx]]
    status <- ifelse(
      base_df$idx %in% cur, "Current Sample",
      ifelse(base_df$idx %in% prev_taken, "Previously Sampled", "Remaining")
    )
    prev_taken <- unique(c(prev_taken, cur))
    s_mean <- sim_res$sample_means[s_idx]
    pnl <- if (identical(distribution, "binomial")) {
      sprintf("Sample %d (O1=%d, O2=%d)", s_idx, sum(sim_res$samples[[s_idx]] == 1.0), sum(sim_res$samples[[s_idx]] == 2.0))
    } else {
      sprintf("Sample %d (M=%.2f)", s_idx, s_mean)
    }
    rows_all[[j]] <- data.frame(
      panel  = rep(pnl, nrow(base_df)),
      x      = base_df$x,
      y      = base_df$y,
      status = status
    )
  }
  panel_order <- vapply(rows_all, function(d) as.character(d$panel[1L]), character(1L))
  df_all <- do.call(rbind, rows_all)

  base <- jaspGraphsNg::vl_chart(df_all) |>
    jaspGraphsNg::vl_mark_circle(size = 38, opacity = 0.88, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x       = jaspGraphsNg::vl_q("x", title = "Value"),
      y       = jaspGraphsNg::vl_q("y", title = "Count", scale = jaspGraphsNg::vl_scale(zero = TRUE)),
      color   = jaspGraphsNg::vl_n("status", title = "Unit Status",
                                   legend = jaspGraphsNg::vl_legend(title = "Unit Status"),
                                   scale = col_sc),
      tooltip = list(
        jaspGraphsNg::vl_tooltip("panel:N", title = "Sample"),
        jaspGraphsNg::vl_tooltip("status:N", title = "Status"),
        jaspGraphsNg::vl_tooltip("x:Q", format = ".2f", title = "Value")
      )
    ) |>
    jaspGraphsNg::vl_properties(width = 250L, height = 165L)

  jaspGraphsNg::vl_facet(
    base,
    facet   = jaspGraphsNg::vl_o("panel", title = NULL, sort = panel_order),
    columns = 2L
  )
}

# ── Shared Runner for CLT & SE ───────────────────────────────────────────────

.run_clt_or_se <- function(opts, is_se = FALSE) {
  report <- jaspNg::jasp_report()

  sim <- .step_clt_simulate(
    distribution  = opts$clt_parent_distribution,
    mean_val      = opts$clt_mean,
    sd_val        = opts$clt_std_dev,
    range_val     = opts$clt_range,
    skew_dir      = opts$clt_skew_direction,
    skew_int      = opts$clt_skew_intensity,
    binom_prob    = 0.5,
    sample_size   = opts$clt_sample_size,
    sample_amount = opts$clt_sample_amount,
    seed          = opts$clt_sample_seed,
    finite_size   = NULL
  )

  p_sd <- .clt_parent_sd(opts$clt_parent_distribution, opts$clt_std_dev, opts$clt_range)
  theo_se <- p_sd / sqrt(opts$clt_sample_size)

  report$table(
    "sampling_summary",
    if (isTRUE(is_se)) "Standard Error Summary" else "Central Limit Theorem Summary",
    columns = list(
      jaspNg::jasp_col("distribution", "Parent Distribution", "string"),
      jaspNg::jasp_col("n",            "Sample Size (n)",     "int"),
      jaspNg::jasp_col("k",            "Samples (k)",         "int"),
      jaspNg::jasp_col("parentMean",   "Parent Mean",         "number"),
      jaspNg::jasp_col("parentSd",     "Parent SD",           "number"),
      jaspNg::jasp_col("theoreticalSe", "Theoretical SE",     "number"),
      jaspNg::jasp_col("meanOfMeans",  "Observed Mean of Means", "number"),
      jaspNg::jasp_col("observedSe",   "Observed SD of Means",   "number")
    ),
    rows = list(list(
      distribution  = opts$clt_parent_distribution,
      n             = as.integer(opts$clt_sample_size),
      k             = as.integer(opts$clt_sample_amount),
      parentMean    = opts$clt_mean,
      parentSd      = p_sd,
      theoreticalSe = theo_se,
      meanOfMeans   = sim$mean_of_means,
      observedSe    = sim$sd_of_means
    ))
  )

  if (isTRUE(opts$parent_show)) {
    p_spec <- .clt_build_parent_plot(
      distribution = opts$clt_parent_distribution,
      mean_val     = opts$clt_mean,
      sd_val       = opts$clt_std_dev,
      range_val    = opts$clt_range,
      skew_dir     = opts$clt_skew_direction,
      skew_int     = opts$clt_skew_intensity,
      palette      = opts$clt_color_palette,
      show_mean    = TRUE,
      show_sd      = isTRUE(is_se)
    )
    report$plot("plots/parent_distribution", "Parent Distribution", p_spec, width = 520L, height = 300L)
  }

  if (isTRUE(opts$parent_explain)) {
    report$text(
      "parent_explain",
      sprintf(
        "The parent population follows a **%s** distribution with mean **%.2f** and standard deviation **%.2f**.",
        opts$clt_parent_distribution, opts$clt_mean, p_sd
      ),
      title = "Parent Distribution Explanation"
    )
  }

  if (isTRUE(opts$samples_show)) {
    win <- .lst_sample_window(
      opts$clt_sample_show_type,
      length(sim$samples),
      single_val = opts$clt_first_or_last_samples,
      start_val  = opts$clt_from_sample,
      stop_val   = opts$clt_to_sample
    )
    vis <- seq.int(win[["from"]], win[["to"]])
    s_spec <- .clt_build_samples_grid(
      sim, vis,
      distribution   = opts$clt_parent_distribution,
      bin_width_type = opts$clt_bin_width_type,
      manual_bins    = opts$clt_number_of_bins,
      show_rugs      = opts$samples_show_rugs,
      palette        = opts$clt_color_palette,
      show_mean      = TRUE,
      show_sd        = isTRUE(is_se),
      show_se        = isTRUE(is_se)
    )
    report$plot("plots/samples", "Samples", s_spec, width = 580L, height = max(220L, as.integer(ceiling(min(length(vis), 24L) / 2L) * 195L)))
  }

  if (isTRUE(opts$samples_explain)) {
    report$text(
      "samples_explain",
      sprintf(
        "Each panel shows an independent random sample of **n = %d** observations drawn from the parent distribution (out of **%d** total samples).",
        opts$clt_sample_size, opts$clt_sample_amount
      ),
      title = "Samples Explanation"
    )
  }

  if (isTRUE(opts$sampling_dist_show)) {
    sd_spec <- .clt_build_sampling_dist_plot(sim, opts, show_sd = isTRUE(is_se), x_axis_to_scale = isTRUE(is_se))
    report$plot("plots/sampling_distribution", "Sampling Distribution of the Mean", sd_spec, width = 520L, height = 300L)
  }

  if (isTRUE(opts$sampling_dist_explain)) {
    report$text(
      "sampling_dist_explain",
      sprintf(
        "The sampling distribution of the mean across **%d** samples of size **n = %d** has theoretical standard error **SE = \u03C3 / \u221An = %.3f** and observed SD of sample means **%.3f**.",
        opts$clt_sample_amount, opts$clt_sample_size, theo_se, sim$sd_of_means
      ),
      title = "Sampling Distribution Explanation"
    )
  }

  report
}

# ── Analysis 3: LSTcentralLimitTheorem ───────────────────────────────────────

#' Central Limit Theorem Demonstration (NEO R NG).
#' @export
LSTcentralLimitTheorem <- jaspNg::jasp_analysis(
  "LSTcentralLimitTheorem",
  options    = LSTCentralLimitTheoremOptions,
  input_mode = "none"
) %jasp% function(opts) {
  .run_clt_or_se(opts, is_se = FALSE)
}

# ── Analysis 4: LSTstandardError ─────────────────────────────────────────────

#' Standard Error Demonstration (NEO R NG).
#' @export
LSTstandardError <- jaspNg::jasp_analysis(
  "LSTstandardError",
  options    = LSTStandardErrorOptions,
  input_mode = "none"
) %jasp% function(opts) {
  .run_clt_or_se(opts, is_se = TRUE)
}

# ── Analysis 6: LSTsampleVariability ─────────────────────────────────────────

#' Sample Variability Demonstration (NEO R NG).
#' @export
LSTsampleVariability <- jaspNg::jasp_analysis(
  "LSTsampleVariability",
  options    = LSTSampleVariabilityOptions,
  input_mode = "none"
) %jasp% function(opts) {
  report <- jaspNg::jasp_report()
  is_finite <- identical(opts$sv_parent_size_type, "svParentFinite")

  if (is_finite && (as.numeric(opts$clt_sample_size) * as.numeric(opts$clt_sample_amount) > as.numeric(opts$sv_parent_size))) {
    report$callout(
      "population_too_small",
      sprintf(
        "Population size too small. Cannot draw %d samples with size %d from a finite population of %d.",
        opts$clt_sample_amount, opts$clt_sample_size, opts$sv_parent_size
      ),
      level = "warning",
      title = "Population Size Too Small"
    )
    return(report)
  }

  sim <- .step_clt_simulate(
    distribution  = opts$clt_parent_distribution,
    mean_val      = opts$clt_mean,
    sd_val        = opts$clt_std_dev,
    range_val     = opts$clt_range,
    skew_dir      = opts$clt_skew_direction,
    skew_int      = opts$clt_skew_intensity,
    binom_prob    = opts$binom_prob,
    sample_size   = opts$clt_sample_size,
    sample_amount = opts$clt_sample_amount,
    seed          = opts$clt_sample_seed,
    finite_size   = if (is_finite) opts$sv_parent_size else NULL
  )

  p_sd <- .clt_parent_sd(opts$clt_parent_distribution, opts$clt_std_dev, opts$clt_range, opts$binom_prob)
  p_mean <- if (identical(opts$clt_parent_distribution, "binomial")) opts$binom_prob else opts$clt_mean

  report$table(
    "variability_summary",
    "Sample Variability Summary",
    columns = list(
      jaspNg::jasp_col("populationType", "Population",       "string"),
      jaspNg::jasp_col("distribution",   "Shape",            "string"),
      jaspNg::jasp_col("n",              "Sample Size (n)",  "int"),
      jaspNg::jasp_col("k",              "Samples (k)",      "int"),
      jaspNg::jasp_col("parentMean",     "Parent Mean / p",  "number"),
      jaspNg::jasp_col("parentSd",       "Parent SD",        "number"),
      jaspNg::jasp_col("meanOfMeans",    "Mean of Samples",  "number"),
      jaspNg::jasp_col("sdOfMeans",      "SD Across Samples", "number")
    ),
    rows = list(list(
      populationType = if (is_finite) sprintf("Finite (N = %d)", opts$sv_parent_size) else "Infinite",
      distribution   = opts$clt_parent_distribution,
      n              = as.integer(opts$clt_sample_size),
      k              = as.integer(opts$clt_sample_amount),
      parentMean     = p_mean,
      parentSd       = p_sd,
      meanOfMeans    = sim$mean_of_means,
      sdOfMeans      = sim$sd_of_means
    ))
  )

  if (isTRUE(opts$parent_show)) {
    p_spec <- if (is_finite) {
      .sv_build_finite_pop_plot(sim$pop_x, opts$clt_parent_distribution, opts$clt_color_palette)
    } else {
      .clt_build_parent_plot(
        distribution = opts$clt_parent_distribution,
        mean_val     = opts$clt_mean,
        sd_val       = opts$clt_std_dev,
        range_val    = opts$clt_range,
        skew_dir     = opts$clt_skew_direction,
        skew_int     = opts$clt_skew_intensity,
        binom_prob   = opts$binom_prob,
        palette      = opts$clt_color_palette,
        show_mean    = !identical(opts$clt_parent_distribution, "binomial"),
        show_sd      = FALSE
      )
    }
    report$plot("plots/parent_distribution", "Parent Distribution", p_spec, width = 520L, height = 300L)
  }

  if (isTRUE(opts$parent_explain)) {
    report$text(
      "parent_explain",
      sprintf(
        "Parent population (%s, %s shape) used to demonstrate sampling variability across repeated draws.",
        if (is_finite) sprintf("finite N = %d", opts$sv_parent_size) else "infinite",
        opts$clt_parent_distribution
      ),
      title = "Parent Distribution Explanation"
    )
  }

  if (isTRUE(opts$samples_show)) {
    win <- .lst_sample_window(
      opts$sv_sample_show_type,
      length(sim$samples),
      single_val = opts$sv_first_or_last_samples,
      start_val  = opts$sv_from_sample,
      stop_val   = opts$sv_to_sample
    )
    vis <- seq.int(win[["from"]], win[["to"]])
    s_spec <- if (is_finite) {
      .sv_build_finite_samples_grid(sim, vis, opts$clt_parent_distribution, opts$clt_color_palette)
    } else {
      .clt_build_samples_grid(
        sim, vis,
        distribution   = opts$clt_parent_distribution,
        bin_width_type = opts$clt_bin_width_type,
        manual_bins    = opts$clt_number_of_bins,
        show_rugs      = opts$samples_show_rugs,
        palette        = opts$clt_color_palette,
        show_mean      = !identical(opts$clt_parent_distribution, "binomial"),
        show_sd        = FALSE,
        show_se        = FALSE
      )
    }
    report$plot("plots/samples", "Samples", s_spec, width = 580L,
                height = max(220L, as.integer(ceiling(min(length(vis), 20L) / 2L) * 195L)))
  }

  if (isTRUE(opts$samples_explain)) {
    report$text(
      "samples_explain",
      sprintf(
        "Repeated samples of size **n = %d** drawn %s from the parent population illustrate natural sample-to-sample variability.",
        opts$clt_sample_size,
        if (is_finite) "without replacement" else "with replacement"
      ),
      title = "Samples Explanation"
    )
  }

  report
}
