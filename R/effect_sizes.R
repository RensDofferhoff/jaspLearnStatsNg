# Effect Sizes demonstration and simulation (`LSeffectSizes`: delta, rho, phi).
# Pure 0-input analysis (`input_mode = "none"`) powered by Classic R engines:
# `psych` (`t2d`, `d.ci`, `phi`), `extraDistr` (`dbvnorm`, `rbvnorm`),
# `metafor` (`escalc`), and `stats` (`t.test`, `cor.test`).

# ── Option Schema ────────────────────────────────────────────────────────────

LSEffectSizesOptions <- jaspNg::jasp_options(
  effect_size            = jaspNg::opt_enum(c("delta", "rho", "phi"), default = "delta"),
  # Cohen's delta
  effect_size_value_delta = jaspNg::opt_number(default = 0.5),
  mu_c                   = jaspNg::opt_number(default = 0.0, alias = "muC"),
  mu_e                   = jaspNg::opt_number(default = 0.0, alias = "muE"),
  sigma                  = jaspNg::opt_number(default = 1.0, min = 1e-9),
  # Pearson's rho
  effect_size_value_rho  = jaspNg::opt_number(default = 0.5, min = -1.0, max = 1.0),
  mu1                    = jaspNg::opt_number(default = 0.0),
  mu2                    = jaspNg::opt_number(default = 0.0),
  sigma1                 = jaspNg::opt_number(default = 1.0, min = 1e-9),
  sigma2                 = jaspNg::opt_number(default = 1.0, min = 1e-9),
  # Contingency phi
  effect_size_value_phi  = jaspNg::opt_number(default = 0.5, min = -1.0, max = 1.0),
  p_x                    = jaspNg::opt_number(default = 0.5, min = 1e-9, max = 1.0 - 1e-9, alias = "pX"),
  p_y                    = jaspNg::opt_number(default = 0.5, min = 1e-9, max = 1.0 - 1e-9, alias = "pY"),
  p_x1_y1                = jaspNg::opt_number(default = 0.25, min = 0.0, alias = "pX1Y1"),
  p_x1_y0                = jaspNg::opt_number(default = 0.25, min = 0.0, alias = "pX1Y0"),
  p_x0_y1                = jaspNg::opt_number(default = 0.25, min = 0.0, alias = "pX0Y1"),
  p_x0_y0                = jaspNg::opt_number(default = 0.25, min = 0.0, alias = "pX0Y0"),
  # General
  explanatory_texts      = jaspNg::opt_bool(default = FALSE),
  simulate_data          = jaspNg::opt_bool(default = FALSE),
  simulate_data_n        = jaspNg::opt_int(default = 100L, min = 0L, max = 100000L),
  # Additional statistics
  delta_cohens_u3        = jaspNg::opt_bool(default = FALSE, alias = "deltaCohensU3"),
  delta_overlap          = jaspNg::opt_bool(default = FALSE),
  delta_prob_super       = jaspNg::opt_bool(default = FALSE, alias = "deltaProbabilityOfSuperiority"),
  delta_nnt              = jaspNg::opt_bool(default = FALSE, alias = "deltaNumberNeededToTreat"),
  event_rate             = jaspNg::opt_proportion(default = 0.5),
  rho_shared_variance    = jaspNg::opt_bool(default = FALSE),
  phi_or                 = jaspNg::opt_bool(default = FALSE, alias = "phiOR"),
  phi_rr                 = jaspNg::opt_bool(default = FALSE, alias = "phiRR"),
  phi_rd                 = jaspNg::opt_bool(default = FALSE, alias = "phiRD"),
  # Plot options
  plot_combine           = jaspNg::opt_bool(default = FALSE),
  plot_delta_raincloud   = jaspNg::opt_bool(default = FALSE),
  plot_rho_regression    = jaspNg::opt_bool(default = FALSE),
  plot_phi_mosaic        = jaspNg::opt_bool(default = FALSE),
  plot_phi_proportions   = jaspNg::opt_bool(default = FALSE),
  set_seed               = jaspNg::opt_bool(default = FALSE),
  seed                   = jaspNg::opt_int(default = 1L),
  input_population       = jaspNg::opt_bool(default = FALSE)
)

# ── Helpers & Cached Simulation Steps ────────────────────────────────────────

.es_phi_to_freqs <- function(phi, p_x, p_y) {
  a <- phi * sqrt(p_x * p_y * (1.0 - p_x) * (1.0 - p_y)) + p_x * p_y
  b <- p_x - a
  c_val <- p_y - a
  d <- 1.0 - a - b - c_val
  freqs <- c(A = a, B = b, C = c_val, D = d)
  # Allow tiny floating-point tolerance around 0 and 1
  if (any(!is.finite(freqs)) || any(freqs < -1e-9) || any(freqs > 1.0 + 1e-9)) {
    return(NULL)
  }
  freqs <- pmax(freqs, 0.0)
  freqs <- pmin(freqs, 1.0)
  freqs <- freqs / sum(freqs)
  names(freqs) <- c("A", "B", "C", "D")
  freqs
}

.step_es_sim_delta <- jaspNg::jasp_step(cache = "auto") %jasp% function(mu_c, delta, sigma, n, set_seed, seed) {
  n <- max(2L, as.integer(n))
  eff_seed <- if (isTRUE(set_seed)) abs(as.integer(seed)) else 1L
  jaspNg::jasp_with_optional_seed(TRUE, eff_seed, {
    x_ctrl <- stats::rnorm(n, mean = mu_c, sd = sigma)
    x_exp <- stats::rnorm(n, mean = mu_c + delta * sigma, sd = sigma)
    df <- data.frame(
      x     = c(x_ctrl, x_exp),
      Group = factor(c(rep("Control", n), rep("Experimental", n)), levels = c("Control", "Experimental"))
    )
    t_res <- stats::t.test(df$x ~ df$Group)
    d_raw <- psych::t2d(unname(as.numeric(t_res$statistic)), n1 = n, n2 = n)
    d_ci_mat <- .lst_with_null_device(suppressWarnings(
      psych::d.ci(-d_raw, n1 = n, n2 = n)
    ))
    list(
      x_ctrl = x_ctrl,
      x_exp  = x_exp,
      d_sim  = as.numeric(d_ci_mat[1L, 2L]),
      d_lo   = as.numeric(d_ci_mat[1L, 1L]),
      d_hi   = as.numeric(d_ci_mat[1L, 3L])
    )
  })
}

.step_es_sim_rho <- jaspNg::jasp_step(cache = "auto") %jasp% function(rho, mu1, mu2, sigma1, sigma2, n, set_seed, seed) {
  n <- max(3L, as.integer(n))
  eff_seed <- if (isTRUE(set_seed)) abs(as.integer(seed)) else 1L
  jaspNg::jasp_with_optional_seed(TRUE, eff_seed, {
    if (abs(rho) >= 1.0 - 1e-12) {
      z <- stats::rnorm(n)
      x <- mu1 + sigma1 * z
      y <- mu2 + sign(rho) * sigma2 * z
      r_sim <- sign(rho)
      r_lo <- sign(rho)
      r_hi <- sign(rho)
    } else {
      mat <- extraDistr::rbvnorm(n, mean1 = mu1, mean2 = mu2, sd1 = sigma1, sd2 = sigma2, cor = rho)
      x <- as.numeric(mat[, 1L])
      y <- as.numeric(mat[, 2L])
      ct <- stats::cor.test(x, y)
      r_sim <- unname(as.numeric(ct$estimate))
      r_lo <- as.numeric(ct$conf.int[1L])
      r_hi <- as.numeric(ct$conf.int[2L])
    }
    list(x = x, y = y, r_sim = r_sim, r_lo = r_lo, r_hi = r_hi)
  })
}

.step_es_sim_phi <- jaspNg::jasp_step(cache = "auto") %jasp% function(freqs, n, set_seed, seed) {
  n <- max(1L, as.integer(n))
  eff_seed <- if (isTRUE(set_seed)) abs(as.integer(seed)) else 1L
  jaspNg::jasp_with_optional_seed(TRUE, eff_seed, {
    draws <- sample(c("A", "B", "C", "D"), size = n, replace = TRUE, prob = as.numeric(freqs))
    tab <- table(factor(draws, levels = c("A", "B", "C", "D")))
    cnts <- c(
      A = as.numeric(tab[["A"]]),
      B = as.numeric(tab[["B"]]),
      C = as.numeric(tab[["C"]]),
      D = as.numeric(tab[["D"]])
    )
    tot <- sum(cnts)
    px_hat <- (cnts[["A"]] + cnts[["B"]]) / tot
    py_hat <- (cnts[["A"]] + cnts[["C"]]) / tot
    px_se <- sqrt(max(0.0, px_hat * (1.0 - px_hat) / tot))
    py_se <- sqrt(max(0.0, py_hat * (1.0 - py_hat) / tot))

    # psych::phi (with high precision) + asymptotic CI via .lst_phi_ci
    mat2x2 <- rbind(c(cnts[["A"]], cnts[["B"]]), c(cnts[["C"]], cnts[["D"]]))
    phi_hat <- suppressWarnings(tryCatch(
      as.numeric(psych::phi(mat2x2, digits = 8L)),
      error = function(e) NaN
    ))
    ci_phi <- .lst_phi_ci(cnts[["A"]], cnts[["B"]], cnts[["C"]], cnts[["D"]])

    # metafor::escalc for OR, RR, RD
    calc_es <- function(measure, exp_trans = FALSE) {
      res <- suppressWarnings(tryCatch(
        metafor::escalc(
          measure = measure,
          ai      = cnts[["A"]],
          bi      = cnts[["B"]],
          ci      = cnts[["C"]],
          di      = cnts[["D"]]
        ),
        error = function(e) NULL
      ))
      if (is.null(res)) return(c(est = NaN, lo = NaN, hi = NaN))
      yi <- as.numeric(res$yi[1L])
      se <- sqrt(max(0.0, as.numeric(res$vi[1L])))
      vals <- c(yi, yi - 1.96 * se, yi + 1.96 * se)
      if (isTRUE(exp_trans)) vals <- exp(vals)
      c(est = vals[1L], lo = vals[2L], hi = vals[3L])
    }

    list(
      counts  = cnts,
      props   = cnts / tot,
      px      = c(est = px_hat, lo = max(0.0, px_hat - 1.96 * px_se), hi = min(1.0, px_hat + 1.96 * px_se)),
      py      = c(est = py_hat, lo = max(0.0, py_hat - 1.96 * py_se), hi = min(1.0, py_hat + 1.96 * py_se)),
      phi     = c(est = if (is.finite(phi_hat)) phi_hat else ci_phi[["phi"]], lo = ci_phi[["lower"]], hi = ci_phi[["upper"]]),
      or      = calc_es("OR", exp_trans = TRUE),
      rr      = calc_es("RR", exp_trans = TRUE),
      rd      = calc_es("RD", exp_trans = FALSE)
    )
  })
}

# ── Vega-Lite v6 Plot Builders ───────────────────────────────────────────────

.es_delta_pop_plot <- function(delta, mu_c, sigma, sim_res = NULL) {
  mu_e <- mu_c + delta * sigma
  lo_x <- min(stats::qnorm(0.005, mu_c, sigma), stats::qnorm(0.005, mu_e, sigma))
  hi_x <- max(stats::qnorm(0.995, mu_c, sigma), stats::qnorm(0.995, mu_e, sigma))
  if (!is.null(sim_res)) {
    lo_x <- min(lo_x, min(sim_res$x_ctrl), min(sim_res$x_exp))
    hi_x <- max(hi_x, max(sim_res$x_ctrl), max(sim_res$x_exp))
  }
  xs <- seq(lo_x, hi_x, length.out = 220L)
  y1 <- stats::dnorm(xs, mean = mu_c, sd = sigma)
  y2 <- stats::dnorm(xs, mean = mu_e, sd = sigma)

  df_c <- data.frame(x = xs, y = y1, Group = rep("Control", length(xs)))
  df_e <- data.frame(x = xs, y = y2, Group = rep("Experimental", length(xs)))
  df_means <- data.frame(x = c(mu_c, mu_e), Group = c("Control", "Experimental"))

  pal <- .lst_palette_colors("colorblind", n = 2L)
  col_sc <- .lst_vl_color_scale(c("Control", "Experimental"), pal)
  col_enc <- jaspGraphsNg::vl_n("Group", title = "Group",
                                legend = jaspGraphsNg::vl_legend(title = "Group"),
                                scale = col_sc)
  x_dom <- jaspGraphsNg::vl_scale(domain = as.list(c(lo_x, hi_x)))

  layers <- list()

  if (!is.null(sim_res)) {
    edges <- .lst_histogram_edges(c(sim_res$x_ctrl, sim_res$x_exp), bin_width_type = "sturges")
    h1 <- .lst_with_null_device(graphics::hist(sim_res$x_ctrl, breaks = edges, plot = FALSE, right = FALSE))
    h2 <- .lst_with_null_device(graphics::hist(sim_res$x_exp,  breaks = edges, plot = FALSE, right = FALSE))
    w <- pmax(diff(edges), 1e-12)
    hdf <- rbind(
      data.frame(bin_start = edges[-length(edges)], bin_end = edges[-1L],
                 y = h1$counts / (length(sim_res$x_ctrl) * w), Group = rep("Control", length(h1$counts))),
      data.frame(bin_start = edges[-length(edges)], bin_end = edges[-1L],
                 y = h2$counts / (length(sim_res$x_exp) * w), Group = rep("Experimental", length(h2$counts)))
    )
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(hdf) |>
      jaspGraphsNg::vl_mark_bar(opacity = 0.32, strokeWidth = 0.4, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x     = jaspGraphsNg::vl_q("bin_start", bin = list(binned = TRUE), title = "X", scale = x_dom),
        x2    = jaspGraphsNg::vl_field("bin_end"),
        y     = jaspGraphsNg::vl_q("y", title = "Density", scale = jaspGraphsNg::vl_scale(zero = TRUE)),
        color = col_enc
      )
  }

  for (df_g in list(df_c, df_e)) {
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(df_g) |>
      jaspGraphsNg::vl_mark_area(opacity = 0.22, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x     = jaspGraphsNg::vl_q("x", title = "X", scale = x_dom),
        y     = jaspGraphsNg::vl_q("y", title = "Density", scale = jaspGraphsNg::vl_scale(zero = TRUE)),
        color = col_enc
      )
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(df_g) |>
      jaspGraphsNg::vl_mark_line(strokeWidth = 2.0, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x       = jaspGraphsNg::vl_q("x", title = "X", scale = x_dom),
        y       = jaspGraphsNg::vl_q("y", title = "Density", scale = jaspGraphsNg::vl_scale(zero = TRUE)),
        color   = col_enc,
        tooltip = list(
          jaspGraphsNg::vl_tooltip("Group:N", title = "Group"),
          jaspGraphsNg::vl_tooltip("x:Q", format = ".3f", title = "X"),
          jaspGraphsNg::vl_tooltip("y:Q", format = ".4f", title = "Density")
        )
      )
  }

  layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(df_means) |>
    jaspGraphsNg::vl_mark_rule(strokeDash = c(4, 3), strokeWidth = 1.6, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x     = jaspGraphsNg::vl_q("x", title = "X", scale = x_dom),
      color = col_enc
    )

  do.call(jaspGraphsNg::vl_layer, layers) |>
    jaspGraphsNg::vl_resolve_scale(color = "shared") |>
    jaspGraphsNg::vl_resolve_legend(color = "shared") |>
    jaspGraphsNg::vl_properties(width = 500L, height = 320L)
}

.es_delta_sim_plot <- function(sim_res) {
  edges <- .lst_histogram_edges(c(sim_res$x_ctrl, sim_res$x_exp), bin_width_type = "sturges")
  h1 <- .lst_with_null_device(graphics::hist(sim_res$x_ctrl, breaks = edges, plot = FALSE, right = FALSE))
  h2 <- .lst_with_null_device(graphics::hist(sim_res$x_exp,  breaks = edges, plot = FALSE, right = FALSE))
  hdf <- rbind(
    data.frame(bin_start = edges[-length(edges)], bin_end = edges[-1L],
               count = as.integer(h1$counts), Group = rep("Control", length(h1$counts))),
    data.frame(bin_start = edges[-length(edges)], bin_end = edges[-1L],
               count = as.integer(h2$counts), Group = rep("Experimental", length(h2$counts)))
  )
  pal <- .lst_palette_colors("colorblind", n = 2L)
  col_sc <- .lst_vl_color_scale(c("Control", "Experimental"), pal)

  jaspGraphsNg::vl_chart(hdf) |>
    jaspGraphsNg::vl_mark_bar(opacity = 0.55, strokeWidth = 0.5, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x       = jaspGraphsNg::vl_q("bin_start", bin = list(binned = TRUE), title = "X"),
      x2      = jaspGraphsNg::vl_field("bin_end"),
      y       = jaspGraphsNg::vl_q("count", title = "Count", stack = NULL, scale = jaspGraphsNg::vl_scale(zero = TRUE)),
      color   = jaspGraphsNg::vl_n("Group", title = "Group",
                                   legend = jaspGraphsNg::vl_legend(title = "Group"),
                                   scale = col_sc),
      tooltip = list(
        jaspGraphsNg::vl_tooltip("Group:N", title = "Group"),
        jaspGraphsNg::vl_tooltip("bin_start:Q", format = ".2f", title = "Bin Start"),
        jaspGraphsNg::vl_tooltip("bin_end:Q", format = ".2f", title = "Bin End"),
        jaspGraphsNg::vl_tooltip("count:Q", title = "Count")
      )
    ) |>
    jaspGraphsNg::vl_properties(width = 500L, height = 320L)
}

.es_rho_pop_or_combined_plot <- function(rho, mu1, mu2, sigma1, sigma2, show_reg = FALSE, sim_res = NULL) {
  x_title <- "X1"
  y_title <- "X2"
  layers <- list()

  if (abs(rho) >= 1.0 - 1e-12) {
    xs <- mu1 + c(-3.0, 3.0) * sigma1
    ys <- mu2 + sign(rho) * c(-3.0, 3.0) * sigma2
    line_df <- data.frame(x = xs, y = ys, series = rep("Population Line", 2L))
    col_dom <- if (!is.null(sim_res)) c("Population Line", "Simulated Sample") else "Population Line"
    col_sc <- .lst_vl_color_scale(col_dom, .lst_palette_colors("colorblind", n = length(col_dom)))
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(line_df) |>
      jaspGraphsNg::vl_mark_line(strokeWidth = 2.2, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x     = jaspGraphsNg::vl_q("x", title = x_title, scale = jaspGraphsNg::vl_scale(zero = FALSE)),
        y     = jaspGraphsNg::vl_q("y", title = y_title, scale = jaspGraphsNg::vl_scale(zero = FALSE)),
        color = jaspGraphsNg::vl_n("series", title = "Series",
                                   legend = jaspGraphsNg::vl_legend(title = "Series"),
                                   scale = col_sc)
      )
    if (!is.null(sim_res)) {
      pts_df <- data.frame(x = sim_res$x, y = sim_res$y, series = rep("Simulated Sample", length(sim_res$x)))
      layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(pts_df) |>
        jaspGraphsNg::vl_mark_circle(size = 38, opacity = 0.75, clip = TRUE) |>
        jaspGraphsNg::vl_encode(
          x     = jaspGraphsNg::vl_q("x", title = x_title, scale = jaspGraphsNg::vl_scale(zero = FALSE)),
          y     = jaspGraphsNg::vl_q("y", title = y_title, scale = jaspGraphsNg::vl_scale(zero = FALSE)),
          color = jaspGraphsNg::vl_n("series", title = "Series",
                                     legend = jaspGraphsNg::vl_legend(title = "Series"),
                                     scale = col_sc)
        )
    }
    return(
      do.call(jaspGraphsNg::vl_layer, layers) |>
        jaspGraphsNg::vl_resolve_scale(color = "shared") |>
        jaspGraphsNg::vl_resolve_legend(color = "shared") |>
        jaspGraphsNg::vl_properties(width = 460L, height = 420L)
    )
  }

  # Bivariate normal density contours + extraDistr::dbvnorm() evaluation
  cov_mat <- matrix(c(sigma1^2, rho * sigma1 * sigma2, rho * sigma1 * sigma2, sigma2^2), 2L, 2L)
  ev <- eigen(cov_mat, symmetric = TRUE)
  angles <- seq(0.0, 2.0 * pi, length.out = 90L)
  unit_xy <- rbind(cos(angles), sin(angles))
  transform_mat <- ev$vectors %*% diag(sqrt(pmax(ev$values, 1e-12)), 2L)

  lvls <- c(0.25, 0.50, 0.75, 0.90)
  ell_rows <- lapply(lvls, function(lv) {
    rad <- sqrt(stats::qchisq(lv, df = 2L))
    pts <- transform_mat %*% (rad * unit_xy)
    ex <- mu1 + pts[1L, ]
    ey <- mu2 + pts[2L, ]
    dens <- extraDistr::dbvnorm(ex, ey, mean1 = mu1, mean2 = mu2, sd1 = sigma1, sd2 = sigma2, cor = rho)
    data.frame(
      x       = ex,
      y       = ey,
      density = dens,
      ord     = seq_along(angles),
      level   = rep(sprintf("%d%% Contour", as.integer(lv * 100)), length(angles))
    )
  })
  ell_df <- do.call(rbind, ell_rows)
  lvl_order <- sprintf("%d%% Contour", as.integer(lvls * 100))

  series_dom <- lvl_order
  if (isTRUE(show_reg)) series_dom <- c(series_dom, "Population Regression")
  if (!is.null(sim_res)) {
    series_dom <- c(series_dom, "Simulated Sample")
    if (isTRUE(show_reg)) series_dom <- c(series_dom, "Sample OLS Fit")
  }
  col_sc <- .lst_vl_color_scale(series_dom, .lst_palette_colors("colorblind", n = length(series_dom)))
  col_enc <- jaspGraphsNg::vl_n("level", title = "Layer",
                                legend = jaspGraphsNg::vl_legend(title = "Layer"),
                                scale = col_sc)

  layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(ell_df) |>
    jaspGraphsNg::vl_mark_line(strokeWidth = 1.6, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x       = jaspGraphsNg::vl_q("x", title = x_title, scale = jaspGraphsNg::vl_scale(zero = FALSE)),
      y       = jaspGraphsNg::vl_q("y", title = y_title, scale = jaspGraphsNg::vl_scale(zero = FALSE)),
      order   = jaspGraphsNg::vl_q("ord"),
      color   = col_enc,
      tooltip = list(
        jaspGraphsNg::vl_tooltip("level:N", title = "Contour"),
        jaspGraphsNg::vl_tooltip("density:Q", format = ".4f", title = "Bivariate Density")
      )
    )

  if (!is.null(sim_res)) {
    pts_df <- data.frame(x = sim_res$x, y = sim_res$y, level = rep("Simulated Sample", length(sim_res$x)))
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(pts_df) |>
      jaspGraphsNg::vl_mark_circle(size = 38, opacity = 0.72, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x       = jaspGraphsNg::vl_q("x", title = x_title, scale = jaspGraphsNg::vl_scale(zero = FALSE)),
        y       = jaspGraphsNg::vl_q("y", title = y_title, scale = jaspGraphsNg::vl_scale(zero = FALSE)),
        color   = col_enc,
        tooltip = list(
          jaspGraphsNg::vl_tooltip("x:Q", format = ".3f", title = "X1"),
          jaspGraphsNg::vl_tooltip("y:Q", format = ".3f", title = "X2")
        )
      )
  }

  if (isTRUE(show_reg)) {
    xr <- range(c(ell_df$x, if (!is.null(sim_res)) sim_res$x))
    slope <- rho * (sigma2 / sigma1)
    intercept <- mu2 - slope * mu1
    reg_df <- data.frame(
      x     = xr,
      y     = intercept + slope * xr,
      level = rep("Population Regression", 2L)
    )
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(reg_df) |>
      jaspGraphsNg::vl_mark_line(strokeWidth = 2.0, strokeDash = c(5, 3), clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x     = jaspGraphsNg::vl_q("x", title = x_title, scale = jaspGraphsNg::vl_scale(zero = FALSE)),
        y     = jaspGraphsNg::vl_q("y", title = y_title, scale = jaspGraphsNg::vl_scale(zero = FALSE)),
        color = col_enc
      )
    if (!is.null(sim_res)) {
      fit <- stats::lm(y ~ x, data = data.frame(x = sim_res$x, y = sim_res$y))
      xr_s <- range(sim_res$x)
      ols_df <- data.frame(
        x     = xr_s,
        y     = as.numeric(stats::predict(fit, newdata = data.frame(x = xr_s))),
        level = rep("Sample OLS Fit", 2L)
      )
      layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(ols_df) |>
        jaspGraphsNg::vl_mark_line(strokeWidth = 2.0, clip = TRUE) |>
        jaspGraphsNg::vl_encode(
          x     = jaspGraphsNg::vl_q("x", title = x_title, scale = jaspGraphsNg::vl_scale(zero = FALSE)),
          y     = jaspGraphsNg::vl_q("y", title = y_title, scale = jaspGraphsNg::vl_scale(zero = FALSE)),
          color = col_enc
        )
    }
  }

  do.call(jaspGraphsNg::vl_layer, layers) |>
    jaspGraphsNg::vl_resolve_scale(color = "shared") |>
    jaspGraphsNg::vl_resolve_legend(color = "shared") |>
    jaspGraphsNg::vl_properties(width = 460L, height = 420L)
}

.es_rho_sim_plot <- function(sim_res, show_reg = FALSE) {
  pts_df <- data.frame(x = sim_res$x, y = sim_res$y)
  pts <- jaspGraphsNg::vl_chart(pts_df) |>
    jaspGraphsNg::vl_mark_circle(size = 42, opacity = 0.78, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x       = jaspGraphsNg::vl_q("x", title = "X1", scale = jaspGraphsNg::vl_scale(zero = FALSE)),
      y       = jaspGraphsNg::vl_q("y", title = "X2", scale = jaspGraphsNg::vl_scale(zero = FALSE)),
      tooltip = list(
        jaspGraphsNg::vl_tooltip("x:Q", format = ".3f", title = "X1"),
        jaspGraphsNg::vl_tooltip("y:Q", format = ".3f", title = "X2")
      )
    )
  if (!isTRUE(show_reg)) {
    return(pts |> jaspGraphsNg::vl_properties(width = 460L, height = 420L))
  }
  fit <- stats::lm(y ~ x, data = pts_df)
  gx <- seq(min(pts_df$x), max(pts_df$x), length.out = 80L)
  pr <- stats::predict(fit, newdata = data.frame(x = gx), interval = "confidence")
  reg_df <- data.frame(x = gx, fit = pr[, "fit"], lwr = pr[, "lwr"], upr = pr[, "upr"])
  rib <- jaspGraphsNg::vl_chart(reg_df) |>
    jaspGraphsNg::vl_mark_area(opacity = 0.22, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x  = jaspGraphsNg::vl_q("x", title = "X1", scale = jaspGraphsNg::vl_scale(zero = FALSE)),
      y  = jaspGraphsNg::vl_q("lwr", title = "X2", scale = jaspGraphsNg::vl_scale(zero = FALSE)),
      y2 = jaspGraphsNg::vl_field("upr")
    )
  lin <- jaspGraphsNg::vl_chart(reg_df) |>
    jaspGraphsNg::vl_mark_line(strokeWidth = 2.0, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x = jaspGraphsNg::vl_q("x", title = "X1", scale = jaspGraphsNg::vl_scale(zero = FALSE)),
      y = jaspGraphsNg::vl_q("fit", title = "X2", scale = jaspGraphsNg::vl_scale(zero = FALSE))
    )
  jaspGraphsNg::vl_layer(rib, pts, lin) |>
    jaspGraphsNg::vl_properties(width = 460L, height = 420L)
}

.es_phi_rects_df <- function(freqs, mosaic = FALSE) {
  a <- freqs[["A"]]
  b <- freqs[["B"]]
  c_val <- freqs[["C"]]
  d <- freqs[["D"]]
  if (isTRUE(mosaic)) {
    px <- max(1e-9, a + b)
    q_x <- max(1e-9, c_val + d)
    # Match Classic LSeffectSizes mosaic geometry
    df <- data.frame(
      x_start = c(0.0,         0.0,  px,        px),
      x_stop  = c(px,          px,   1.0,       1.0),
      y_start = c(0.0,         b/px, 0.0,       d/q_x),
      y_stop  = c(b/px,        1.0,  d/q_x,     1.0),
      Outcome = c("P(X=1,Y=0)", "P(X=1,Y=1)", "P(X=0,Y=0)", "P(X=0,Y=1)"),
      prop    = c(b, a, d, c_val)
    )
    df$x_mid <- 0.5 * (df$x_start + df$x_stop)
    df$y_mid <- 0.5 * (df$y_start + df$y_stop)
    df$label <- sprintf("%.2f", df$prop)
    df
  } else {
    df <- data.frame(
      x_start = c(-sqrt(a), 0.0,     -sqrt(c_val), 0.0),
      x_stop  = c(0.0,      sqrt(b),  0.0,         sqrt(d)),
      y_start = c(0.0,      0.0,     -sqrt(c_val), -sqrt(d)),
      y_stop  = c(sqrt(a),  sqrt(b),  0.0,         0.0),
      Outcome = c("P(X=1,Y=1)", "P(X=1,Y=0)", "P(X=0,Y=1)", "P(X=0,Y=0)"),
      prop    = c(a, b, c_val, d)
    )
    df$x_mid <- 0.5 * (df$x_start + df$x_stop)
    df$y_mid <- 0.5 * (df$y_start + df$y_stop)
    df$label <- sprintf("%.2f", df$prop)
    df
  }
}

.es_phi_plot <- function(freqs_pop, mosaic = FALSE, show_props = FALSE, freqs_sim = NULL) {
  df_p <- .es_phi_rects_df(freqs_pop, mosaic = mosaic)
  outcomes <- c("P(X=1,Y=1)", "P(X=1,Y=0)", "P(X=0,Y=1)", "P(X=0,Y=0)")
  col_sc <- .lst_vl_color_scale(outcomes, .lst_palette_colors("colorblind", n = 4L))
  col_enc <- jaspGraphsNg::vl_n("Outcome", title = "Outcome",
                                legend = jaspGraphsNg::vl_legend(title = "Outcome"),
                                scale = col_sc)

  layers <- list()
  if (!is.null(freqs_sim)) {
    df_s <- .es_phi_rects_df(freqs_sim, mosaic = mosaic)
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(df_s) |>
      jaspGraphsNg::vl_mark_rect(opacity = 0.28, stroke = "#333333", strokeDash = c(4, 3), strokeWidth = 1.2, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x       = jaspGraphsNg::vl_q("x_start", title = ""),
        x2      = jaspGraphsNg::vl_field("x_stop"),
        y       = jaspGraphsNg::vl_q("y_start", title = ""),
        y2      = jaspGraphsNg::vl_field("y_stop"),
        color   = col_enc,
        tooltip = list(
          jaspGraphsNg::vl_tooltip("Outcome:N", title = "Simulated Cell"),
          jaspGraphsNg::vl_tooltip("prop:Q", format = ".3f", title = "Simulated Proportion")
        )
      )
  }

  layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(df_p) |>
    jaspGraphsNg::vl_mark_rect(opacity = 0.55, stroke = "#222222", strokeWidth = 1.2, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x       = jaspGraphsNg::vl_q("x_start", title = ""),
      x2      = jaspGraphsNg::vl_field("x_stop"),
      y       = jaspGraphsNg::vl_q("y_start", title = ""),
      y2      = jaspGraphsNg::vl_field("y_stop"),
      color   = col_enc,
      tooltip = list(
        jaspGraphsNg::vl_tooltip("Outcome:N", title = "Cell"),
        jaspGraphsNg::vl_tooltip("prop:Q", format = ".3f", title = "Proportion")
      )
    )

  if (isTRUE(show_props)) {
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(df_p) |>
      jaspGraphsNg::vl_mark_text(fontSize = 11, fontWeight = "bold", clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x    = jaspGraphsNg::vl_q("x_mid", title = ""),
        y    = jaspGraphsNg::vl_q("y_mid", title = ""),
        text = jaspGraphsNg::vl_text("label")
      )
  }

  do.call(jaspGraphsNg::vl_layer, layers) |>
    jaspGraphsNg::vl_resolve_scale(color = "shared") |>
    jaspGraphsNg::vl_resolve_legend(color = "shared") |>
    jaspGraphsNg::vl_properties(width = 460L, height = 420L)
}

# ── Analysis 9: LSeffectSizes ────────────────────────────────────────────────

#' Effect Sizes Demonstration and Simulation (NEO R NG).
#' @export
LSeffectSizes <- jaspNg::jasp_analysis(
  "LSeffectSizes",
  options    = LSEffectSizesOptions,
  input_mode = "none"
) %jasp% function(opts) {
  report <- jaspNg::jasp_report()
  es_type <- opts$effect_size
  do_sim <- isTRUE(opts$simulate_data) && (opts$simulate_data_n >= 2L)

  # ── 1. Cohen's delta ───────────────────────────────────────────────────────
  if (identical(es_type, "delta")) {
    delta_pop <- if (isTRUE(opts$input_population)) {
      (opts$mu_e - opts$mu_c) / opts$sigma
    } else {
      opts$effect_size_value_delta
    }
    sim_res <- if (do_sim) {
      .step_es_sim_delta(opts$mu_c, delta_pop, opts$sigma, opts$simulate_data_n, opts$set_seed, opts$seed)
    } else {
      NULL
    }

    if (do_sim && isTRUE(opts$plot_combine)) {
      report$plot(
        "plots/delta_combined",
        "Population and Simulation Distribution",
        .es_delta_pop_plot(delta_pop, opts$mu_c, opts$sigma, sim_res = sim_res),
        width = 500L, height = 320L
      )
    } else {
      report$plot(
        "plots/delta_population",
        "Population Distribution",
        .es_delta_pop_plot(delta_pop, opts$mu_c, opts$sigma),
        width = 500L, height = 320L
      )
      if (do_sim) {
        report$plot(
          "plots/delta_simulation",
          "Simulation Distribution",
          .es_delta_sim_plot(sim_res),
          width = 500L, height = 320L
        )
      }
    }

    if (do_sim && isTRUE(opts$plot_delta_raincloud)) {
      rc_spec <- jaspGraphsNg::jg_raincloud(
        groups        = c(rep("Control", length(sim_res$x_ctrl)), rep("Experimental", length(sim_res$x_exp))),
        values        = c(sim_res$x_ctrl, sim_res$x_exp),
        group_order   = c("Control", "Experimental"),
        group_label   = "Group",
        value_label   = "X",
        color_palette = "colorblind",
        selectable    = FALSE,
        width         = 500L,
        height        = 320L
      )
      report$plot("plots/delta_raincloud", "Raincloud Plot", rc_spec, width = 500L, height = 320L)
    }

    # Statistics summary table
    cols <- list(
      jaspNg::jasp_col("variable",   "",           "string"),
      jaspNg::jasp_col("population", "Population", "number")
    )
    if (do_sim) {
      cols <- c(cols, list(
        jaspNg::jasp_col("simulation", "Simulation", "number"),
        jaspNg::jasp_col("lower",      "Lower",      "number", overtitle = "95% CI"),
        jaspNg::jasp_col("upper",      "Upper",      "number", overtitle = "95% CI")
      ))
    }
    mk_row <- function(lbl, pop_v, sim_v = NULL, lo_v = NULL, hi_v = NULL) {
      r <- list(variable = lbl, population = as.numeric(pop_v))
      if (do_sim) {
        r$simulation <- as.numeric(sim_v)
        r$lower <- as.numeric(lo_v)
        r$upper <- as.numeric(hi_v)
      }
      r
    }

    d_s <- if (do_sim) sim_res$d_sim else NA_real_
    d_l <- if (do_sim) sim_res$d_lo else NA_real_
    d_u <- if (do_sim) sim_res$d_hi else NA_real_

    rows <- list(mk_row("Cohen's d", delta_pop, d_s, d_l, d_u))
    if (isTRUE(opts$delta_cohens_u3)) {
      rows[[length(rows) + 1L]] <- mk_row(
        "Cohen's U\u2083",
        stats::pnorm(delta_pop),
        if (do_sim) stats::pnorm(d_s) else NULL,
        if (do_sim) stats::pnorm(d_l) else NULL,
        if (do_sim) stats::pnorm(d_u) else NULL
      )
    }
    if (isTRUE(opts$delta_overlap)) {
      ov_lo <- if (do_sim) 2.0 * stats::pnorm(-max(abs(c(d_l, d_u))) / 2.0) else NULL
      ov_hi <- if (do_sim) {
        if (d_l <= 0.0 && d_u >= 0.0) 1.0 else 2.0 * stats::pnorm(-min(abs(c(d_l, d_u))) / 2.0)
      } else NULL
      rows[[length(rows) + 1L]] <- mk_row(
        "Overlap",
        2.0 * stats::pnorm(-abs(delta_pop) / 2.0),
        if (do_sim) 2.0 * stats::pnorm(-abs(d_s) / 2.0) else NULL,
        ov_lo, ov_hi
      )
    }
    if (isTRUE(opts$delta_prob_super)) {
      rows[[length(rows) + 1L]] <- mk_row(
        "Probability of superiority",
        stats::pnorm(delta_pop / sqrt(2.0)),
        if (do_sim) stats::pnorm(d_s / sqrt(2.0)) else NULL,
        if (do_sim) stats::pnorm(d_l / sqrt(2.0)) else NULL,
        if (do_sim) stats::pnorm(d_u / sqrt(2.0)) else NULL
      )
    }
    fns <- list()
    if (isTRUE(opts$delta_nnt)) {
      er <- max(1e-9, min(1.0 - 1e-9, opts$event_rate))
      nnt_fn <- function(dv) {
        if (!is.finite(dv) || dv < 0.0) return(Inf)
        denom <- stats::pnorm(dv + stats::qnorm(er)) - er
        if (denom <= 0.0) Inf else 1.0 / denom
      }
      pop_nnt <- 1.0 / (stats::pnorm(delta_pop + stats::qnorm(er)) - er)
      rows[[length(rows) + 1L]] <- mk_row(
        "Number needed to treat*",
        pop_nnt,
        if (do_sim) nnt_fn(d_s) else NULL,
        if (do_sim) nnt_fn(d_u) else NULL,
        if (do_sim) nnt_fn(d_l) else NULL
      )
      fns[[1L]] <- jaspNg::jasp_footnote("nnt_er", sprintf("The number needed to treat is based on a %g event rate.", opts$event_rate))
    }

    report$table(
      "statistics_summary",
      "Statistics Summary",
      columns   = cols,
      rows      = rows,
      footnotes = if (length(fns) > 0L) fns else NULL
    )

    if (isTRUE(opts$explanatory_texts)) {
      txt <- "Cohen's \u03B4 is a measure of the standardized difference between two groups. Rules of thumb: Small = 0.20, Medium = 0.50, Large = 0.80."
      if (isTRUE(opts$delta_cohens_u3)) txt <- paste0(txt, "\n- **Cohen's U\u2083**: proportion of the control group surpassed by the upper half of the experimental group.")
      if (isTRUE(opts$delta_overlap)) txt <- paste0(txt, "\n- **Overlap**: common area shared by the control and experimental densities.")
      if (isTRUE(opts$delta_prob_super)) txt <- paste0(txt, "\n- **Probability of superiority**: probability that a random experimental observation exceeds a random control observation.")
      if (isTRUE(opts$delta_nnt)) txt <- paste0(txt, "\n- **Number needed to treat**: experimental participants needed to observe one additional favorable outcome.")
      report$text("explanatory_text", txt, title = "Interpretation")
    }
    return(report)
  }

  # ── 2. Pearson's rho ───────────────────────────────────────────────────────
  if (identical(es_type, "rho")) {
    rho_pop <- opts$effect_size_value_rho
    sim_res <- if (do_sim && opts$simulate_data_n >= 3L) {
      .step_es_sim_rho(rho_pop, opts$mu1, opts$mu2, opts$sigma1, opts$sigma2, opts$simulate_data_n, opts$set_seed, opts$seed)
    } else {
      NULL
    }
    has_sim <- !is.null(sim_res)

    if (has_sim && isTRUE(opts$plot_combine)) {
      report$plot(
        "plots/rho_combined",
        "Population and Simulation Distribution",
        .es_rho_pop_or_combined_plot(rho_pop, opts$mu1, opts$mu2, opts$sigma1, opts$sigma2,
                                     show_reg = isTRUE(opts$plot_rho_regression), sim_res = sim_res),
        width = 460L, height = 420L
      )
    } else {
      report$plot(
        "plots/rho_population",
        "Population Distribution",
        .es_rho_pop_or_combined_plot(rho_pop, opts$mu1, opts$mu2, opts$sigma1, opts$sigma2,
                                     show_reg = isTRUE(opts$plot_rho_regression)),
        width = 460L, height = 420L
      )
      if (has_sim) {
        report$plot(
          "plots/rho_simulation",
          "Simulation Distribution",
          .es_rho_sim_plot(sim_res, show_reg = isTRUE(opts$plot_rho_regression)),
          width = 460L, height = 420L
        )
      }
    }

    cols <- list(
      jaspNg::jasp_col("variable",   "",           "string"),
      jaspNg::jasp_col("population", "Population", "number")
    )
    if (has_sim) {
      cols <- c(cols, list(
        jaspNg::jasp_col("simulation", "Simulation", "number"),
        jaspNg::jasp_col("lower",      "Lower",      "number", overtitle = "95% CI"),
        jaspNg::jasp_col("upper",      "Upper",      "number", overtitle = "95% CI")
      ))
    }
    r1 <- list(variable = "Pearson correlation", population = rho_pop)
    if (has_sim) {
      r1$simulation <- sim_res$r_sim
      r1$lower <- sim_res$r_lo
      r1$upper <- sim_res$r_hi
    }
    rows <- list(r1)
    if (isTRUE(opts$rho_shared_variance)) {
      r2 <- list(variable = "Shared variance (R\u00B2)", population = rho_pop^2)
      if (has_sim) {
        r2$simulation <- sim_res$r_sim^2
        r2$lower <- sim_res$r_lo^2
        r2$upper <- sim_res$r_hi^2
      }
      rows[[2L]] <- r2
    }
    report$table("statistics_summary", "Statistics Summary", columns = cols, rows = rows)

    if (isTRUE(opts$explanatory_texts)) {
      txt <- "Pearson correlation coefficient \u03C1 measures the linear relationship between two continuous variables. Rules of thumb: Small = 0.10, Medium = 0.30, Large = 0.50."
      if (isTRUE(opts$rho_shared_variance)) txt <- paste0(txt, "\n- **Shared variance (R\u00B2)**: proportion of variance shared between the two variables.")
      report$text("explanatory_text", txt, title = "Interpretation")
    }
    return(report)
  }

  # ── 3. Contingency coefficient phi ─────────────────────────────────────────
  if (isTRUE(opts$input_population)) {
    sum_p <- opts$p_x1_y1 + opts$p_x1_y0 + opts$p_x0_y1 + opts$p_x0_y0
    if (!is.finite(sum_p) || sum_p <= 0.0) {
      report$callout("invalid_phi", "Population cell probabilities must sum to a positive number.", level = "warning", title = "Invalid Probabilities")
      return(report)
    }
    a <- opts$p_x1_y1 / sum_p
    b <- opts$p_x1_y0 / sum_p
    c_val <- opts$p_x0_y1 / sum_p
    d <- opts$p_x0_y0 / sum_p
    p_x <- a + b
    p_y <- a + c_val
    denom <- sqrt(p_x * (1.0 - p_x) * p_y * (1.0 - p_y))
    if (!is.finite(denom) || denom <= 0.0) {
      report$callout("invalid_phi", "Marginal probabilities P(X=1) and P(Y=1) must be strictly between 0 and 1.", level = "warning", title = "Invalid Probabilities")
      return(report)
    }
    phi_pop <- (a * d - b * c_val) / denom
    freqs_pop <- c(A = a, B = b, C = c_val, D = d)
  } else {
    phi_pop <- opts$effect_size_value_phi
    p_x <- opts$p_x
    p_y <- opts$p_y
    freqs_pop <- .es_phi_to_freqs(phi_pop, p_x, p_y)
    if (is.null(freqs_pop)) {
      report$callout(
        "invalid_phi",
        "The specified phi, P(X), and P(Y) do not yield a valid contingency table. One of the frequencies would need to be negative.",
        level = "warning",
        title = "Invalid Contingency Table"
      )
      return(report)
    }
  }

  sim_res <- if (isTRUE(opts$simulate_data) && opts$simulate_data_n >= 1L) {
    .step_es_sim_phi(freqs_pop, opts$simulate_data_n, opts$set_seed, opts$seed)
  } else {
    NULL
  }
  has_sim <- !is.null(sim_res)

  if (has_sim && isTRUE(opts$plot_combine)) {
    report$plot(
      "plots/phi_combined",
      "Population and Simulation Distribution",
      .es_phi_plot(freqs_pop, mosaic = isTRUE(opts$plot_phi_mosaic),
                   show_props = isTRUE(opts$plot_phi_proportions), freqs_sim = sim_res$props),
      width = 460L, height = 420L
    )
  } else {
    report$plot(
      "plots/phi_population",
      "Population Distribution",
      .es_phi_plot(freqs_pop, mosaic = isTRUE(opts$plot_phi_mosaic),
                   show_props = isTRUE(opts$plot_phi_proportions)),
      width = 460L, height = 420L
    )
    if (has_sim) {
      report$plot(
        "plots/phi_simulation",
        "Simulation Distribution",
        .es_phi_plot(sim_res$props, mosaic = isTRUE(opts$plot_phi_mosaic),
                     show_props = isTRUE(opts$plot_phi_proportions)),
        width = 460L, height = 420L
      )
    }
  }

  # Frequencies 2x2 table
  f_cols <- list(
    jaspNg::jasp_col("x",            "",       "string"),
    jaspNg::jasp_col("populationY1", "P(Y=1)", "number", overtitle = "Population"),
    jaspNg::jasp_col("populationY0", "P(Y=0)", "number", overtitle = "Population")
  )
  fr1 <- list(x = "P(X=1)", populationY1 = freqs_pop[["A"]], populationY0 = freqs_pop[["B"]])
  fr2 <- list(x = "P(X=0)", populationY1 = freqs_pop[["C"]], populationY0 = freqs_pop[["D"]])
  if (has_sim) {
    f_cols <- c(f_cols, list(
      jaspNg::jasp_col("simulationY1", "P(Y=1)", "number", overtitle = "Simulation"),
      jaspNg::jasp_col("simulationY0", "P(Y=0)", "number", overtitle = "Simulation")
    ))
    fr1$simulationY1 <- sim_res$props[["A"]]
    fr1$simulationY0 <- sim_res$props[["B"]]
    fr2$simulationY1 <- sim_res$props[["C"]]
    fr2$simulationY0 <- sim_res$props[["D"]]
  }
  report$table("frequencies_table", "Frequencies", columns = f_cols, rows = list(fr1, fr2))

  # Statistics summary table
  s_cols <- list(
    jaspNg::jasp_col("variable",   "",           "string"),
    jaspNg::jasp_col("population", "Population", "number")
  )
  if (has_sim) {
    s_cols <- c(s_cols, list(
      jaspNg::jasp_col("simulation", "Simulation", "number"),
      jaspNg::jasp_col("lower",      "Lower",      "number", overtitle = "95% CI"),
      jaspNg::jasp_col("upper",      "Upper",      "number", overtitle = "95% CI")
    ))
  }
  mk_phi_row <- function(lbl, pop_v, sim_vec = NULL) {
    r <- list(variable = lbl, population = as.numeric(pop_v))
    if (has_sim) {
      r$simulation <- as.numeric(sim_vec[["est"]])
      r$lower <- as.numeric(sim_vec[["lo"]])
      r$upper <- as.numeric(sim_vec[["hi"]])
    }
    r
  }
  a <- freqs_pop[["A"]]; b <- freqs_pop[["B"]]; c_val <- freqs_pop[["C"]]; d <- freqs_pop[["D"]]
  s_rows <- list(
    mk_phi_row("P(X=1)",          p_x,     if (has_sim) sim_res$px else NULL),
    mk_phi_row("P(Y=1)",          p_y,     if (has_sim) sim_res$py else NULL),
    mk_phi_row("Phi coefficient", phi_pop, if (has_sim) sim_res$phi else NULL)
  )
  if (isTRUE(opts$phi_or)) {
    pop_or <- (a * d) / (b * c_val)
    s_rows[[length(s_rows) + 1L]] <- mk_phi_row("Odds ratio", pop_or, if (has_sim) sim_res$or else NULL)
  }
  if (isTRUE(opts$phi_rr)) {
    pop_rr <- (a / (a + b)) / (c_val / (c_val + d))
    s_rows[[length(s_rows) + 1L]] <- mk_phi_row("Risk ratio", pop_rr, if (has_sim) sim_res$rr else NULL)
  }
  if (isTRUE(opts$phi_rd)) {
    pop_rd <- (a / (a + b)) - (c_val / (c_val + d))
    s_rows[[length(s_rows) + 1L]] <- mk_phi_row("Risk difference", pop_rd, if (has_sim) sim_res$rd else NULL)
  }
  report$table("statistics_summary", "Statistics Summary", columns = s_cols, rows = s_rows)

  if (isTRUE(opts$explanatory_texts)) {
    txt <- "Contingency coefficient \u03C6 measures association between two binary variables. Rules of thumb: Weak = 0.20, Moderate = 0.30, Strong = 0.40, Very Strong = 0.70."
    if (isTRUE(opts$phi_or)) txt <- paste0(txt, "\n- **Odds ratio**: ratio of event odds between groups.")
    if (isTRUE(opts$phi_rr)) txt <- paste0(txt, "\n- **Risk ratio**: ratio of event probabilities between groups.")
    if (isTRUE(opts$phi_rd)) txt <- paste0(txt, "\n- **Risk difference**: difference in event probabilities between groups.")
    report$text("explanatory_text", txt, title = "Interpretation")
  }

  report
}
