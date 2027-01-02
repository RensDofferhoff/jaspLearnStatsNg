# Shared theme-free Vega-Lite v6 plot builders for `jaspLearnStatsNg`.
# Built directly on `jaspGraphsNg` high-level builders (`jg_step_curve`,
# `jg_distribution_plot`, `jg_pp_plot`, `jg_discrete_color_scale`) and `vl_*`
# DSL primitives with `clip = TRUE`, zero `jasp_zoom`, lazy DataFrames, and
# shared legends (`legends.length >= 1`) on every grouped/multi-series plot.

.lst_color_enc <- function(field, domain, title = "Series", palette = "colorblind", colors = NULL) {
  dom <- unique(as.character(domain))
  sc <- jaspGraphsNg::jg_discrete_color_scale(dom, palette_name = palette, custom_colors = colors)
  jaspGraphsNg::vl_n(field, title = title, sort = dom, legend = jaspGraphsNg::vl_legend(title = title), scale = sc)
}

.lst_finalize_layers <- function(layers, width = 500L, height = 300L, shared_color = FALSE, title = NULL) {
  layers <- layers[!vapply(layers, is.null, logical(1L))]
  spec <- if (length(layers) == 1L) layers[[1L]] else jaspGraphsNg::vl_layer(layers)
  if (isTRUE(shared_color) && length(layers) > 1L) {
    spec <- spec |>
      jaspGraphsNg::vl_resolve_scale(color = "shared") |>
      jaspGraphsNg::vl_resolve_legend(color = "shared")
  }
  spec |> jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height), title = title)
}

.lst_x_scale <- function(x_domain = NULL) {
  if (!is.null(x_domain) && length(x_domain) == 2L && all(is.finite(x_domain))) {
    jaspGraphsNg::vl_scale(domain = as.numeric(x_domain))
  } else {
    NULL
  }
}

.lst_rug_layer <- function(values, x_label, y_label, x_scale = NULL, max_n = 2000L, size = 7) {
  n <- length(values)
  if (n == 0L) return(NULL)
  rv <- if (n > max_n) values[seq.int(1L, n, length.out = max_n)] else values
  x_enc <- if (is.null(x_scale)) jaspGraphsNg::vl_q("x", title = x_label) else jaspGraphsNg::vl_q("x", title = x_label, scale = x_scale)
  jaspGraphsNg::vl_chart(data.frame(x = as.numeric(rv), y = rep(0.0, length(rv)))) |>
    jaspGraphsNg::vl_mark_tick(thickness = 1.2, size = size, opacity = 0.55, clip = TRUE) |>
    jaspGraphsNg::vl_encode(x = x_enc, y = jaspGraphsNg::vl_q("y", title = y_label))
}

.lst_vlines_layer <- function(vlines, x_label, col_enc, x_scale = NULL, field_name = NULL,
                              y_label = NULL, y_max_rule = NULL, y_scale = NULL) {
  if (is.null(vlines) || !is.data.frame(vlines) || nrow(vlines) == 0L) return(NULL)
  x_enc <- if (is.null(x_scale)) jaspGraphsNg::vl_q("x", title = x_label) else jaspGraphsNg::vl_q("x", title = x_label, scale = x_scale)
  tt_field <- field_name %||% if ("label" %in% names(vlines)) "label" else "series"
  tt <- list(
    jaspGraphsNg::vl_tooltip(paste0(tt_field, ":N"), title = "Statistic"),
    jaspGraphsNg::vl_tooltip("x:Q", format = ".3f", title = "Value")
  )
  if (!is.null(y_max_rule) && is.finite(y_max_rule)) {
    vdf <- vlines
    vdf$y0 <- rep(0.0, nrow(vdf))
    vdf$y1 <- rep(as.numeric(y_max_rule), nrow(vdf))
    y_enc <- if (is.null(y_scale)) jaspGraphsNg::vl_q("y0", title = y_label) else jaspGraphsNg::vl_q("y0", title = y_label, scale = y_scale)
    return(
      jaspGraphsNg::vl_chart(vdf) |>
        jaspGraphsNg::vl_mark_rule(strokeWidth = 2.0, strokeDash = c(5, 3), clip = TRUE) |>
        jaspGraphsNg::vl_encode(x = x_enc, y = y_enc, y2 = jaspGraphsNg::vl_field("y1"), color = col_enc, tooltip = tt)
    )
  }
  jaspGraphsNg::vl_chart(vlines) |>
    jaspGraphsNg::vl_mark_rule(strokeWidth = 2.0, strokeDash = c(5, 3), clip = TRUE) |>
    jaspGraphsNg::vl_encode(x = x_enc, color = col_enc, tooltip = tt)
}

.lst_vlines_tag_layer <- function(vlines, x_label, y_label, y_pos, col_enc, x_scale = NULL, y_scale = NULL) {
  if (is.null(vlines) || !is.data.frame(vlines) || !("tag" %in% names(vlines))) return(NULL)
  keep <- !is.na(vlines$tag) & nzchar(as.character(vlines$tag))
  if (!any(keep)) return(NULL)
  tdf <- vlines[keep, , drop = FALSE]
  tdf$y_lbl <- rep(as.numeric(y_pos), nrow(tdf))
  x_enc <- if (is.null(x_scale)) jaspGraphsNg::vl_q("x", title = x_label) else jaspGraphsNg::vl_q("x", title = x_label, scale = x_scale)
  y_enc <- if (is.null(y_scale)) jaspGraphsNg::vl_q("y_lbl", title = y_label) else jaspGraphsNg::vl_q("y_lbl", title = y_label, scale = y_scale)
  jaspGraphsNg::vl_chart(tdf) |>
    jaspGraphsNg::vl_mark_text(align = "center", baseline = "bottom", fontSize = 9.5, fontWeight = "bold") |>
    jaspGraphsNg::vl_encode(
      x     = x_enc,
      y     = y_enc,
      text  = jaspGraphsNg::vl_text("tag"),
      color = col_enc
    )
}

# Pre-binned histogram with optional count/density/rel_freq y-axis, KDE density
# curve, rug ticks, theoretical curve overlay, and vertical reference rules.
.lst_vl_histogram <- function(values,
                              x_label = "Value",
                              y_label = NULL,
                              bin_width_type = "sturges",
                              manual_bins = 30L,
                              use_pretty = TRUE,
                              density = FALSE,
                              show_density = FALSE,
                              y_mode = if (isTRUE(density)) "density" else "count",
                              show_rugs = FALSE,
                              vlines = NULL,
                              normal_overlay = NULL,
                              x_domain = NULL,
                              palette = "colorblind",
                              width = 480L,
                              height = 300L) {
  arr <- as.numeric(values)
  arr <- arr[is.finite(arr)]
  hist_df <- .lst_hist_df(
    arr,
    bin_width_type = bin_width_type,
    manual_bins    = manual_bins,
    use_pretty     = use_pretty,
    mode           = y_mode
  )
  y_title <- y_label %||% switch(y_mode, density = "Density", rel_freq = "Rel. Freq", "Count")
  y_fmt <- if (identical(y_mode, "count")) "d" else ".4f"

  kde_df <- NULL
  if (isTRUE(show_density) && identical(y_mode, "density") && length(arr) >= 2L && stats::sd(arr) > 0.0) {
    d <- jaspGraphsNg::jg_fft_kde(arr, n_grid = 200L)
    if (length(d$x) >= 2L) {
      kde_df <- data.frame(x = as.numeric(d$x), y = as.numeric(d$y))
    }
  }

  has_ov <- !is.null(normal_overlay) && is.data.frame(normal_overlay) && nrow(normal_overlay) > 1L
  has_vl <- !is.null(vlines) && is.data.frame(vlines) && nrow(vlines) > 0L
  has_tags <- has_vl && ("tag" %in% names(vlines)) && any(!is.na(vlines$tag) & nzchar(as.character(vlines$tag)))

  max_y <- max(c(
    hist_df$y,
    if (!is.null(kde_df)) kde_df$y else 0.0,
    if (has_ov) normal_overlay$y else 0.0
  ), na.rm = TRUE)
  if (!is.finite(max_y) || max_y <= 0.0) max_y <- 1.0
  y_top <- max_y * (if (has_tags) 1.16 else if (!is.null(kde_df) || has_ov) 1.08 else 1.05)
  y_sc <- if (has_tags || !is.null(kde_df)) {
    jaspGraphsNg::vl_scale(domain = c(0.0, y_top))
  } else {
    jaspGraphsNg::vl_scale(zero = TRUE)
  }

  x_sc <- .lst_x_scale(x_domain)
  x_enc <- if (is.null(x_sc)) {
    jaspGraphsNg::vl_q("bin_start", bin = list(binned = TRUE), title = x_label)
  } else {
    jaspGraphsNg::vl_q("bin_start", bin = list(binned = TRUE), title = x_label, scale = x_sc)
  }

  bars <- jaspGraphsNg::vl_chart(hist_df) |>
    jaspGraphsNg::vl_mark_bar(opacity = 0.78, strokeWidth = 0.6, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x       = x_enc,
      x2      = jaspGraphsNg::vl_field("bin_end"),
      y       = jaspGraphsNg::vl_q("y", title = y_title, scale = y_sc),
      tooltip = list(
        jaspGraphsNg::vl_tooltip("bin_start:Q", format = ".3f", title = "Bin Start"),
        jaspGraphsNg::vl_tooltip("bin_end:Q", format = ".3f", title = "Bin End"),
        jaspGraphsNg::vl_tooltip("count:Q", title = "Count"),
        jaspGraphsNg::vl_tooltip("y:Q", format = y_fmt, title = y_title)
      )
    )

  layers <- list(bars)
  if (!is.null(kde_df)) {
    kde_x <- if (is.null(x_sc)) jaspGraphsNg::vl_q("x", title = x_label) else jaspGraphsNg::vl_q("x", title = x_label, scale = x_sc)
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(kde_df) |>
      jaspGraphsNg::vl_mark_line(strokeWidth = 2.0, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x       = kde_x,
        y       = jaspGraphsNg::vl_q("y", title = y_title, scale = y_sc),
        tooltip = list(
          jaspGraphsNg::vl_tooltip("x:Q", format = ".3f", title = x_label),
          jaspGraphsNg::vl_tooltip("y:Q", format = ".4f", title = "Density")
        )
      )
  }

  if (isTRUE(show_rugs)) {
    layers[[length(layers) + 1L]] <- .lst_rug_layer(arr, x_label, y_title, x_scale = x_sc, size = 8)
  }

  vl_color_field <- if (has_vl && ("series" %in% names(vlines))) "series" else "label"
  series_labels <- unique(c(
    if (has_ov) as.character(normal_overlay$series),
    if (has_vl) as.character(vlines[[vl_color_field]])
  ))
  has_legend <- length(series_labels) > 0L
  leg_title <- if (has_ov) "Overlay" else "Summary"

  if (has_ov) {
    ov_x <- if (is.null(x_sc)) jaspGraphsNg::vl_q("x", title = x_label) else jaspGraphsNg::vl_q("x", title = x_label, scale = x_sc)
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(normal_overlay) |>
      jaspGraphsNg::vl_mark_line(strokeWidth = 2.0, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x       = ov_x,
        y       = jaspGraphsNg::vl_q("y", title = y_title, scale = y_sc),
        color   = .lst_color_enc("series", series_labels, title = leg_title, palette = palette),
        tooltip = list(
          jaspGraphsNg::vl_tooltip("series:N", title = leg_title),
          jaspGraphsNg::vl_tooltip("x:Q", format = ".3f", title = x_label),
          jaspGraphsNg::vl_tooltip("y:Q", format = ".4f", title = y_title)
        )
      )
  }

  if (has_vl) {
    col_vl <- .lst_color_enc(vl_color_field, series_labels, title = leg_title, palette = palette)
    layers[[length(layers) + 1L]] <- .lst_vlines_layer(
      vlines, x_label, col_vl, x_scale = x_sc,
      y_label = if (has_tags) y_title else NULL,
      y_max_rule = if (has_tags) max_y * 1.04 else NULL,
      y_scale = if (has_tags) y_sc else NULL
    )
    if (has_tags) {
      layers[[length(layers) + 1L]] <- .lst_vlines_tag_layer(
        vlines, x_label, y_title, max_y * 1.06, col_vl, x_scale = x_sc, y_scale = y_sc
      )
    }
  }

  .lst_finalize_layers(layers, width = width, height = height, shared_color = has_legend)
}

# Empirical CDF plot (via `jg_step_curve`), with optional theoretical CDF overlay
# (via `jg_distribution_plot(..., empirical_type = "ecdf")`).
.lst_vl_ecdf <- function(values,
                         var_label,
                         fitted_x = NULL,
                         fitted_y = NULL,
                         width = 500L,
                         height = 300L) {
  sx <- sort(as.numeric(values))
  n <- length(sx)
  emp_df <- data.frame(x = sx, y = seq_len(n) / n)
  y_title <- "Probability P(X <= x)"

  if (!is.null(fitted_x) && !is.null(fitted_y) && length(fitted_x) >= 2L) {
    return(jaspGraphsNg::jg_distribution_plot(
      x              = fitted_x,
      y              = fitted_y,
      type           = "continuous",
      curve_label    = "Theoretical CDF",
      x_label        = var_label,
      y_label        = y_title,
      empirical_df   = emp_df,
      empirical_type = "ecdf",
      y_domain       = c(0.0, 1.0),
      width          = width,
      height         = height
    ))
  }

  jaspGraphsNg::jg_step_curve(
    emp_df,
    x           = "x",
    y           = "y",
    interpolate = "step-after",
    x_label     = var_label,
    y_label     = y_title,
    y_domain    = c(0.0, 1.0),
    width       = width,
    height      = height
  )
}

# Fitted Q-Q plot for arbitrary distribution quantiles with optional Fox/order-statistic CI band
# and selectable `_row_id` points (uses `jaspStatsNg::js_plotting_positions`).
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
  probs <- jaspStatsNg::js_plotting_positions(n, method = if (n <= 10L) "blom" else "hazen")
  theo <- as.numeric(theo_q_fn(probs))

  lo <- min(c(theo, samp), na.rm = TRUE)
  hi <- max(c(theo, samp), na.rm = TRUE)
  nz_scale <- jaspGraphsNg::vl_scale(zero = FALSE)
  layers <- list()

  if (!is.null(ci_level) && !is.null(pdf_fn) && n >= 3L) {
    slope <- if (diff(range(theo)) > 0.0) unname(stats::coef(stats::lm(samp ~ theo))[2L]) else 1.0
    z_crit <- stats::qnorm(0.5 + 0.5 * ci_level)
    dens <- pmax(as.numeric(pdf_fn(theo)), 1e-12)
    se <- sqrt(probs * (1.0 - probs) / n) * abs(slope) / dens
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(
      data.frame(x = theo, lower = theo - z_crit * se, upper = theo + z_crit * se)
    ) |>
      jaspGraphsNg::vl_mark_area(opacity = 0.22, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x  = jaspGraphsNg::vl_q("x", title = "Theoretical", scale = nz_scale),
        y  = jaspGraphsNg::vl_q("lower", title = "Sample", scale = nz_scale),
        y2 = jaspGraphsNg::vl_field("upper")
      )
  }

  layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(data.frame(x = c(lo, hi), y = c(lo, hi))) |>
    jaspGraphsNg::vl_mark_line(strokeDash = c(5, 4), strokeWidth = 1.5, opacity = 0.75, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x = jaspGraphsNg::vl_q("x", title = "Theoretical", scale = nz_scale),
      y = jaspGraphsNg::vl_q("y", title = "Sample", scale = nz_scale)
    )

  pts_df <- data.frame(`_row_id` = rids, theoretical = theo, sample = samp, check.names = FALSE)
  layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(pts_df) |>
    jaspGraphsNg::vl_mark_circle(size = 45, clip = TRUE) |>
    jaspGraphsNg::vl_params(jaspGraphsNg::vl_select_points()) |>
    jaspGraphsNg::vl_encode(
      x       = jaspGraphsNg::vl_q("theoretical", title = "Theoretical", scale = nz_scale),
      y       = jaspGraphsNg::vl_q("sample", title = "Sample", scale = nz_scale),
      opacity = jaspGraphsNg::vl_cond("jasp_select", 0.85, 0.25),
      tooltip = list(
        jaspGraphsNg::vl_tooltip("_row_id:Q", title = "Row"),
        jaspGraphsNg::vl_tooltip("theoretical:Q", format = ".3f", title = "Theoretical"),
        jaspGraphsNg::vl_tooltip("sample:Q", format = ".3f", title = "Sample")
      )
    )

  .lst_finalize_layers(layers, width = width, height = height)
}

# Fitted P-P plot delegated directly to `jaspStatsNg::js_pp_envelope()` + `jaspGraphsNg::jg_pp_plot()`.
.lst_vl_pp <- function(values,
                       row_ids,
                       cdf_fn,
                       ci_level = NULL,
                       width = 460L,
                       height = 320L) {
  n <- length(values)
  has_ci <- !is.null(ci_level) && n >= 3L
  env <- jaspStatsNg::js_pp_envelope(
    values,
    pfn        = cdf_fn,
    conf_level = if (has_ci) ci_level else 0.95,
    method     = if (n <= 10L) "blom" else "hazen"
  )
  jaspGraphsNg::jg_pp_plot(
    theoretical = env$theoretical,
    empirical   = env$empirical,
    ci_lower    = if (has_ci) env$ci_lower else NULL,
    ci_upper    = if (has_ci) env$ci_upper else NULL,
    row_ids     = as.integer(row_ids[env$order]),
    x_label     = "Theoretical",
    y_label     = "Sample",
    width       = width,
    height      = height
  )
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
  sel <- !is.null(row_ids) && ("_row_id" %in% names(df))

  has_vl <- !is.null(vlines) && is.data.frame(vlines) && nrow(vlines) > 0L
  has_tags <- has_vl && ("tag" %in% names(vlines)) && any(!is.na(vlines$tag) & nzchar(as.character(vlines$tag)))
  max_y <- if (nrow(df) > 0L) max(df$y, na.rm = TRUE) else 1.0
  y_pad <- max(1.5, ceiling(max_y * (if (has_tags) 0.22 else 0.15)))
  y_top <- as.numeric(max_y + y_pad)
  y_sc <- jaspGraphsNg::vl_scale(domain = c(0.0, y_top))
  x_sc <- jaspGraphsNg::vl_scale(zero = FALSE)

  tt <- list(
    jaspGraphsNg::vl_tooltip("raw_x:Q", format = ".3f", title = x_label),
    jaspGraphsNg::vl_tooltip("y:Q", title = "Stack")
  )
  if (sel) tt <- c(list(jaspGraphsNg::vl_tooltip("_row_id:Q", title = "Row")), tt)

  pts <- if (sel) {
    jaspGraphsNg::vl_chart(df) |>
      jaspGraphsNg::vl_mark_circle(size = dot_size, clip = TRUE) |>
      jaspGraphsNg::vl_params(jaspGraphsNg::vl_select_points()) |>
      jaspGraphsNg::vl_encode(
        x       = jaspGraphsNg::vl_q("x", title = x_label, scale = x_sc),
        y       = jaspGraphsNg::vl_q("y", title = y_title, scale = y_sc),
        opacity = jaspGraphsNg::vl_cond("jasp_select", 0.85, 0.25),
        tooltip = tt
      )
  } else {
    jaspGraphsNg::vl_chart(df) |>
      jaspGraphsNg::vl_mark_circle(size = dot_size, opacity = 0.82, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x       = jaspGraphsNg::vl_q("x", title = x_label, scale = x_sc),
        y       = jaspGraphsNg::vl_q("y", title = y_title, scale = y_sc),
        tooltip = tt
      )
  }

  layers <- list(pts)
  if (isTRUE(show_rugs) && nrow(df) > 0L) {
    layers[[length(layers) + 1L]] <- .lst_rug_layer(df$raw_x, x_label, y_title, x_scale = x_sc, size = 7)
  }

  if (has_vl) {
    vl_color_field <- if ("series" %in% names(vlines)) "series" else "label"
    col_vl <- .lst_color_enc(vl_color_field, vlines[[vl_color_field]], title = "Summary", palette = palette)
    layers[[length(layers) + 1L]] <- .lst_vlines_layer(
      vlines, x_label, col_vl, x_scale = x_sc,
      y_label = if (has_tags) y_title else NULL,
      y_max_rule = if (has_tags) as.numeric(max_y) + 0.45 * y_pad else NULL,
      y_scale = if (has_tags) y_sc else NULL
    )
    if (has_tags) {
      layers[[length(layers) + 1L]] <- .lst_vlines_tag_layer(
        vlines, x_label, y_title, as.numeric(max_y) + 0.55 * y_pad, col_vl, x_scale = x_sc, y_scale = y_sc
      )
    }
  }

  .lst_finalize_layers(layers, width = width, height = height, shared_color = has_vl)
}
