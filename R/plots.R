# Shared theme-free Vega-Lite v6 plot builders for `jaspLearnStatsNg`.
# All specs use `jaspGraphsNg::vl_*`, set `clip = TRUE`, avoid `jasp_zoom`,
# keep data.frames lazy for automatic Arrow externalization (>3,000 rows),
# wrap single-element scale domains/ranges via `as.list()`, and enforce
# shared legends (`legends.length >= 1`) on every grouped/multi-series plot.

.lst_vl_color_scale <- function(domain, range = NULL) {
  dom <- as.list(as.character(domain))
  if (is.null(range)) {
    jaspGraphsNg::vl_scale(domain = dom)
  } else {
    rng <- as.list(as.character(range[seq_along(dom)]))
    jaspGraphsNg::vl_scale(domain = dom, range = rng)
  }
}

# Pre-binned histogram with optional density normalization, rug ticks, normal overlay,
# and vertical reference rules with shared legend.
.lst_vl_histogram <- function(values,
                              x_label = "Value",
                              bin_width_type = "sturges",
                              manual_bins = 30L,
                              density = FALSE,
                              show_rugs = FALSE,
                              vlines = NULL,
                              normal_overlay = NULL,
                              x_domain = NULL,
                              palette = "colorblind",
                              width = 480L,
                              height = 300L) {
  arr <- as.numeric(values)
  arr <- arr[is.finite(arr)]
  if (length(arr) == 0L) stop("Cannot build histogram from empty values.", call. = FALSE)

  edges <- .lst_histogram_edges(arr, bin_width_type = bin_width_type, manual_bins = manual_bins)
  h <- .lst_with_null_device(graphics::hist(arr, breaks = edges, plot = FALSE, right = FALSE))
  counts <- as.integer(h$counts)
  widths <- pmax(diff(h$breaks), 1e-12)
  dens <- counts / (length(arr) * widths)
  y_vals <- if (isTRUE(density)) dens else as.numeric(counts)
  y_title <- if (isTRUE(density)) "Density" else "Count"

  hist_df <- data.frame(
    bin_start = as.numeric(h$breaks[-length(h$breaks)]),
    bin_end   = as.numeric(h$breaks[-1L]),
    y         = y_vals,
    count     = counts
  )

  x_scale <- if (!is.null(x_domain) && length(x_domain) == 2L && all(is.finite(x_domain))) {
    jaspGraphsNg::vl_scale(domain = as.list(as.numeric(x_domain)))
  } else {
    NULL
  }
  x_enc <- if (is.null(x_scale)) {
    jaspGraphsNg::vl_q("bin_start", bin = list(binned = TRUE), title = x_label)
  } else {
    jaspGraphsNg::vl_q("bin_start", bin = list(binned = TRUE), title = x_label, scale = x_scale)
  }

  bars <- jaspGraphsNg::vl_chart(hist_df) |>
    jaspGraphsNg::vl_mark_bar(opacity = 0.78, strokeWidth = 0.6, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x       = x_enc,
      x2      = jaspGraphsNg::vl_field("bin_end"),
      y       = jaspGraphsNg::vl_q("y", title = y_title, scale = jaspGraphsNg::vl_scale(zero = TRUE)),
      tooltip = list(
        jaspGraphsNg::vl_tooltip("bin_start:Q", format = ".3f", title = "Bin Start"),
        jaspGraphsNg::vl_tooltip("bin_end:Q", format = ".3f", title = "Bin End"),
        jaspGraphsNg::vl_tooltip("count:Q", title = "Count"),
        jaspGraphsNg::vl_tooltip("y:Q", format = if (isTRUE(density)) ".4f" else "d", title = y_title)
      )
    )

  layers <- list(bars)

  # Optional rug marks
  if (isTRUE(show_rugs)) {
    rug_vals <- if (length(arr) > 2000L) {
      arr[seq.int(1L, length(arr), length.out = 2000L)]
    } else {
      arr
    }
    rug_df <- data.frame(x = rug_vals, y = rep(0.0, length(rug_vals)))
    rug_x <- if (is.null(x_scale)) {
      jaspGraphsNg::vl_q("x", title = x_label)
    } else {
      jaspGraphsNg::vl_q("x", title = x_label, scale = x_scale)
    }
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(rug_df) |>
      jaspGraphsNg::vl_mark_tick(thickness = 1.2, size = 8, opacity = 0.6, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x = rug_x,
        y = jaspGraphsNg::vl_q("y", title = y_title)
      )
  }

  # Track shared color domain for overlays + vlines so legend is unified and clean
  pal_cols <- .lst_palette_colors(palette, n = 8L)
  series_labels <- character(0)
  if (!is.null(normal_overlay) && is.data.frame(normal_overlay) && nrow(normal_overlay) > 1L) {
    series_labels <- c(series_labels, unique(as.character(normal_overlay$series)))
  }
  if (!is.null(vlines) && is.data.frame(vlines) && nrow(vlines) > 0L) {
    series_labels <- c(series_labels, unique(as.character(vlines$label)))
  }
  series_labels <- unique(series_labels)
  has_color_legend <- length(series_labels) > 0L
  col_scale <- if (has_color_legend) .lst_vl_color_scale(series_labels, pal_cols) else NULL

  if (!is.null(normal_overlay) && is.data.frame(normal_overlay) && nrow(normal_overlay) > 1L) {
    ov_x <- if (is.null(x_scale)) {
      jaspGraphsNg::vl_q("x", title = x_label)
    } else {
      jaspGraphsNg::vl_q("x", title = x_label, scale = x_scale)
    }
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(normal_overlay) |>
      jaspGraphsNg::vl_mark_line(strokeWidth = 2.0, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x       = ov_x,
        y       = jaspGraphsNg::vl_q("y", title = y_title),
        color   = jaspGraphsNg::vl_n("series", title = "Overlay",
                                     legend = jaspGraphsNg::vl_legend(title = "Overlay"),
                                     scale = col_scale),
        tooltip = list(
          jaspGraphsNg::vl_tooltip("series:N", title = "Overlay"),
          jaspGraphsNg::vl_tooltip("x:Q", format = ".3f", title = x_label),
          jaspGraphsNg::vl_tooltip("y:Q", format = ".4f", title = y_title)
        )
      )
  }

  if (!is.null(vlines) && is.data.frame(vlines) && nrow(vlines) > 0L) {
    vl_x <- if (is.null(x_scale)) {
      jaspGraphsNg::vl_q("x", title = x_label)
    } else {
      jaspGraphsNg::vl_q("x", title = x_label, scale = x_scale)
    }
    legend_title <- if (!is.null(normal_overlay)) "Overlay" else "Summary"
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(vlines) |>
      jaspGraphsNg::vl_mark_rule(strokeWidth = 2.0, strokeDash = c(5, 3), clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x       = vl_x,
        color   = jaspGraphsNg::vl_n("label", title = legend_title,
                                     legend = jaspGraphsNg::vl_legend(title = legend_title),
                                     scale = col_scale),
        tooltip = list(
          jaspGraphsNg::vl_tooltip("label:N", title = "Statistic"),
          jaspGraphsNg::vl_tooltip("x:Q", format = ".3f", title = "Value")
        )
      )
  }

  if (length(layers) == 1L) {
    return(bars |> jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height)))
  }
  spec <- do.call(jaspGraphsNg::vl_layer, layers) |>
    jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
  if (has_color_legend) {
    spec <- spec |>
      jaspGraphsNg::vl_resolve_scale(color = "shared") |>
      jaspGraphsNg::vl_resolve_legend(color = "shared")
  }
  spec
}

# Empirical CDF plot with optional theoretical CDF overlay (with shared legend).
.lst_vl_ecdf <- function(values,
                         var_label,
                         fitted_x = NULL,
                         fitted_y = NULL,
                         width = 500L,
                         height = 300L) {
  sx <- sort(as.numeric(values))
  n <- length(sx)
  probs <- seq_len(n) / n
  y_title <- "Probability P(X <= x)"
  has_fit <- !is.null(fitted_x) && !is.null(fitted_y) && length(fitted_x) >= 2L

  emp_df <- data.frame(x = sx, y = probs, series = rep("Empirical", n))
  emp_layer <- if (has_fit) {
    col_sc <- .lst_vl_color_scale(c("Empirical", "Theoretical CDF"))
    jaspGraphsNg::vl_chart(emp_df) |>
      jaspGraphsNg::vl_mark_line(interpolate = "step-after", strokeWidth = 2.0, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x       = jaspGraphsNg::vl_q("x", title = var_label),
        y       = jaspGraphsNg::vl_q("y", title = y_title, scale = jaspGraphsNg::vl_scale(domain = as.list(c(0, 1)))),
        color   = jaspGraphsNg::vl_n("series", title = "Curve",
                                     legend = jaspGraphsNg::vl_legend(title = "Curve"),
                                     scale = col_sc),
        tooltip = list(
          jaspGraphsNg::vl_tooltip("x:Q", format = ".3f", title = var_label),
          jaspGraphsNg::vl_tooltip("y:Q", format = ".3f", title = "ECDF")
        )
      )
  } else {
    jaspGraphsNg::vl_chart(emp_df) |>
      jaspGraphsNg::vl_mark_line(interpolate = "step-after", strokeWidth = 2.0, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x       = jaspGraphsNg::vl_q("x", title = var_label),
        y       = jaspGraphsNg::vl_q("y", title = y_title, scale = jaspGraphsNg::vl_scale(domain = as.list(c(0, 1)))),
        tooltip = list(
          jaspGraphsNg::vl_tooltip("x:Q", format = ".3f", title = var_label),
          jaspGraphsNg::vl_tooltip("y:Q", format = ".3f", title = "ECDF")
        )
      )
  }

  layers <- list(emp_layer)
  if (has_fit) {
    col_sc <- .lst_vl_color_scale(c("Empirical", "Theoretical CDF"))
    fit_df <- data.frame(
      x      = as.numeric(fitted_x),
      y      = as.numeric(fitted_y),
      series = rep("Theoretical CDF", length(fitted_x))
    )
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(fit_df) |>
      jaspGraphsNg::vl_mark_line(strokeDash = c(5, 3), strokeWidth = 2.0, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x       = jaspGraphsNg::vl_q("x", title = var_label),
        y       = jaspGraphsNg::vl_q("y", title = y_title, scale = jaspGraphsNg::vl_scale(domain = as.list(c(0, 1)))),
        color   = jaspGraphsNg::vl_n("series", title = "Curve",
                                     legend = jaspGraphsNg::vl_legend(title = "Curve"),
                                     scale = col_sc),
        tooltip = list(
          jaspGraphsNg::vl_tooltip("x:Q", format = ".3f", title = var_label),
          jaspGraphsNg::vl_tooltip("y:Q", format = ".3f", title = "Theoretical CDF")
        )
      )
  }

  rug_n <- min(n, 2000L)
  rug_df <- data.frame(x = sx[seq_len(rug_n)], y = rep(0.0, rug_n))
  layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(rug_df) |>
    jaspGraphsNg::vl_mark_tick(thickness = 1.0, size = 7, opacity = 0.5, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x = jaspGraphsNg::vl_q("x", title = var_label),
      y = jaspGraphsNg::vl_q("y", title = y_title)
    )

  spec <- do.call(jaspGraphsNg::vl_layer, layers) |>
    jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
  if (has_fit) {
    spec <- spec |>
      jaspGraphsNg::vl_resolve_scale(color = "shared") |>
      jaspGraphsNg::vl_resolve_legend(color = "shared")
  }
  spec
}

# Fitted Q-Q plot with optional confidence band and selectable `_row_id` points.
.lst_vl_qq <- function(values,
                       row_ids,
                       theo_q_fn,
                       pdf_fn = NULL,
                       ci_level = NULL,
                       width = 460L,
                       height = 320L) {
  ord <- order(values, method = "radix")
  samp <- as.numeric(values[ord])
  rids <- as.integer(row_ids[ord])
  n <- length(samp)
  a <- if (n <= 10L) 0.375 else 0.5
  probs <- (seq_len(n) - a) / (n + 1.0 - 2.0 * a)
  theo <- as.numeric(theo_q_fn(probs))

  lo <- min(c(theo, samp), na.rm = TRUE)
  hi <- max(c(theo, samp), na.rm = TRUE)
  layers <- list()

  if (!is.null(ci_level) && !is.null(pdf_fn) && n >= 3L) {
    slope <- if (diff(range(theo)) > 0.0) unname(stats::coef(stats::lm(samp ~ theo))[2L]) else 1.0
    z_crit <- stats::qnorm(0.5 + 0.5 * ci_level)
    dens <- pmax(as.numeric(pdf_fn(theo)), 1e-12)
    se <- sqrt(probs * (1.0 - probs) / n) * abs(slope) / dens
    band_df <- data.frame(x = theo, lower = theo - z_crit * se, upper = theo + z_crit * se)
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(band_df) |>
      jaspGraphsNg::vl_mark_area(opacity = 0.22, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x  = jaspGraphsNg::vl_q("x", title = "Theoretical", scale = jaspGraphsNg::vl_scale(zero = FALSE)),
        y  = jaspGraphsNg::vl_q("lower", title = "Sample", scale = jaspGraphsNg::vl_scale(zero = FALSE)),
        y2 = jaspGraphsNg::vl_field("upper")
      )
  }

  ref_df <- data.frame(x = c(lo, hi), y = c(lo, hi))
  layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(ref_df) |>
    jaspGraphsNg::vl_mark_line(strokeDash = c(5, 4), strokeWidth = 1.5, opacity = 0.75, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x = jaspGraphsNg::vl_q("x", title = "Theoretical", scale = jaspGraphsNg::vl_scale(zero = FALSE)),
      y = jaspGraphsNg::vl_q("y", title = "Sample", scale = jaspGraphsNg::vl_scale(zero = FALSE))
    )

  pts_df <- data.frame(
    `_row_id`   = rids,
    theoretical = theo,
    sample      = samp,
    check.names = FALSE
  )
  layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(pts_df) |>
    jaspGraphsNg::vl_mark_circle(size = 45, clip = TRUE) |>
    jaspGraphsNg::vl_params(jaspGraphsNg::vl_select_points()) |>
    jaspGraphsNg::vl_encode(
      x       = jaspGraphsNg::vl_q("theoretical", title = "Theoretical", scale = jaspGraphsNg::vl_scale(zero = FALSE)),
      y       = jaspGraphsNg::vl_q("sample", title = "Sample", scale = jaspGraphsNg::vl_scale(zero = FALSE)),
      opacity = jaspGraphsNg::vl_cond("jasp_select", 0.85, 0.25),
      tooltip = list(
        jaspGraphsNg::vl_tooltip("_row_id:Q", title = "Row"),
        jaspGraphsNg::vl_tooltip("theoretical:Q", format = ".3f", title = "Theoretical"),
        jaspGraphsNg::vl_tooltip("sample:Q", format = ".3f", title = "Sample")
      )
    )

  do.call(jaspGraphsNg::vl_layer, layers) |>
    jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
}

# Fitted P-P plot with exact Beta order-statistic horizontal CI ribbon and selectable `_row_id` points.
.lst_vl_pp <- function(values,
                       row_ids,
                       cdf_fn,
                       ci_level = NULL,
                       width = 460L,
                       height = 320L) {
  ord <- order(values, method = "radix")
  samp <- as.numeric(values[ord])
  rids <- as.integer(row_ids[ord])
  n <- length(samp)
  a <- if (n <= 10L) 0.375 else 0.5
  emp_p <- (seq_len(n) - a) / (n + 1.0 - 2.0 * a)
  theo_p <- sort(as.numeric(cdf_fn(samp)))

  dom01 <- jaspGraphsNg::vl_scale(domain = as.list(c(0.0, 1.0)))
  layers <- list()

  if (!is.null(ci_level) && n >= 3L) {
    alpha <- 1.0 - ci_level
    idx <- seq_len(n)
    lower <- stats::qbeta(alpha / 2.0, idx, n - idx + 1.0)
    upper <- stats::qbeta(1.0 - alpha / 2.0, idx, n - idx + 1.0)
    # Pre-sorted by y, orient="horizontal", NO order and NO line (Vega-Lite v6 rule)
    band_df <- data.frame(y = emp_p, lower = lower, upper = upper)
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(band_df) |>
      jaspGraphsNg::vl_mark_area(orient = "horizontal", opacity = 0.22, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x  = jaspGraphsNg::vl_q("lower", title = "Theoretical", scale = dom01),
        x2 = jaspGraphsNg::vl_field("upper"),
        y  = jaspGraphsNg::vl_q("y", title = "Sample", scale = dom01)
      )
  }

  ref_df <- data.frame(x = c(0.0, 1.0), y = c(0.0, 1.0))
  layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(ref_df) |>
    jaspGraphsNg::vl_mark_line(strokeDash = c(5, 4), strokeWidth = 1.5, opacity = 0.75, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x = jaspGraphsNg::vl_q("x", title = "Theoretical", scale = dom01),
      y = jaspGraphsNg::vl_q("y", title = "Sample", scale = dom01)
    )

  pts_df <- data.frame(
    `_row_id`   = rids,
    theoretical = theo_p,
    sample      = emp_p,
    check.names = FALSE
  )
  layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(pts_df) |>
    jaspGraphsNg::vl_mark_circle(size = 45, clip = TRUE) |>
    jaspGraphsNg::vl_params(jaspGraphsNg::vl_select_points()) |>
    jaspGraphsNg::vl_encode(
      x       = jaspGraphsNg::vl_q("theoretical", title = "Theoretical", scale = dom01),
      y       = jaspGraphsNg::vl_q("sample", title = "Sample", scale = dom01),
      opacity = jaspGraphsNg::vl_cond("jasp_select", 0.85, 0.25),
      tooltip = list(
        jaspGraphsNg::vl_tooltip("_row_id:Q", title = "Row"),
        jaspGraphsNg::vl_tooltip("theoretical:Q", format = ".3f", title = "Theoretical"),
        jaspGraphsNg::vl_tooltip("sample:Q", format = ".3f", title = "Sample")
      )
    )

  do.call(jaspGraphsNg::vl_layer, layers) |>
    jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
}

# Stacked dotplot with optional rugs, selectable `_row_id`, and summary reference lines.
.lst_vl_dotplot <- function(values,
                            x_label = "Value",
                            row_ids = NULL,
                            show_rugs = TRUE,
                            vlines = NULL,
                            palette = "colorblind",
                            n_bins = 30L,
                            width = 520L,
                            height = 320L) {
  df <- .lst_stacked_dotplot_df(values, n_bins = n_bins, row_ids = row_ids)
  y_title <- "Count"
  dot_size <- if (nrow(df) <= 50L) 75 else if (nrow(df) <= 150L) 45 else 24

  if (!is.null(row_ids) && "_row_id" %in% names(df)) {
    pts <- jaspGraphsNg::vl_chart(df) |>
      jaspGraphsNg::vl_mark_circle(size = dot_size, clip = TRUE) |>
      jaspGraphsNg::vl_params(jaspGraphsNg::vl_select_points()) |>
      jaspGraphsNg::vl_encode(
        x       = jaspGraphsNg::vl_q("x", title = x_label),
        y       = jaspGraphsNg::vl_q("y", title = y_title, scale = jaspGraphsNg::vl_scale(zero = TRUE)),
        opacity = jaspGraphsNg::vl_cond("jasp_select", 0.85, 0.25),
        tooltip = list(
          jaspGraphsNg::vl_tooltip("_row_id:Q", title = "Row"),
          jaspGraphsNg::vl_tooltip("raw_x:Q", format = ".3f", title = x_label),
          jaspGraphsNg::vl_tooltip("y:Q", title = "Stack")
        )
      )
  } else {
    pts <- jaspGraphsNg::vl_chart(df) |>
      jaspGraphsNg::vl_mark_circle(size = dot_size, opacity = 0.82, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x       = jaspGraphsNg::vl_q("x", title = x_label),
        y       = jaspGraphsNg::vl_q("y", title = y_title, scale = jaspGraphsNg::vl_scale(zero = TRUE)),
        tooltip = list(
          jaspGraphsNg::vl_tooltip("raw_x:Q", format = ".3f", title = x_label),
          jaspGraphsNg::vl_tooltip("y:Q", title = "Stack")
        )
      )
  }

  layers <- list(pts)
  if (isTRUE(show_rugs) && nrow(df) > 0L) {
    rug_n <- min(nrow(df), 2000L)
    rug_df <- data.frame(x = df$raw_x[seq_len(rug_n)], y = rep(0.0, rug_n))
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(rug_df) |>
      jaspGraphsNg::vl_mark_tick(thickness = 1.2, size = 7, opacity = 0.55, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x = jaspGraphsNg::vl_q("x", title = x_label),
        y = jaspGraphsNg::vl_q("y", title = y_title)
      )
  }

  has_vl <- !is.null(vlines) && is.data.frame(vlines) && nrow(vlines) > 0L
  if (has_vl) {
    pal_cols <- .lst_palette_colors(palette, n = 8L)
    dom <- unique(as.character(vlines$label))
    col_sc <- .lst_vl_color_scale(dom, pal_cols)
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(vlines) |>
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
  }

  if (length(layers) == 1L) {
    return(pts |> jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height)))
  }
  spec <- do.call(jaspGraphsNg::vl_layer, layers) |>
    jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
  if (has_vl) {
    spec <- spec |>
      jaspGraphsNg::vl_resolve_scale(color = "shared") |>
      jaspGraphsNg::vl_resolve_legend(color = "shared")
  }
  spec
}
