# Shared utilities, statistical engines, normality GOF tests, and D11 helpers
# for `jaspLearnStatsNg` (NEO R NG SDK).

`%||%` <- function(a, b) if (is.null(a)) b else a

.lst_null_or_empty <- function(x) {
  is.null(x) || length(x) == 0L || (is.character(x) && all(is.na(x) | !nzchar(trimws(x))))
}

# Extract finite numeric values (and optional `__row_id`) from a projected `jasp_dataset_view`.
.lst_view_finite_numeric <- function(view, col, include_row_id = FALSE) {
  df <- view$to_data_frame(include_row_id = isTRUE(include_row_id))
  if (nrow(df) == 0L) {
    return(if (isTRUE(include_row_id)) list(values = numeric(0), row_ids = integer(0)) else numeric(0))
  }
  vals <- jaspNg::jasp_to_numeric(df[[col]])
  keep <- is.finite(vals)
  vals <- as.numeric(vals[keep])
  if (!isTRUE(include_row_id)) return(vals)
  list(values = vals, row_ids = as.integer(df[["__row_id"]][keep]))
}

# Resolve Classic QML RadioButtonGroup payloads where either the group holds a choice string
# OR an individual child RadioButton boolean flag was set to TRUE.
.lst_resolve_radio <- function(group_val, choices, flag_values = list(), default = choices[1L]) {
  if (is.character(group_val) && length(group_val) >= 1L && !is.na(group_val[1L]) &&
      nzchar(group_val[1L]) && (group_val[1L] %in% choices)) {
    return(group_val[1L])
  }
  for (nm in names(flag_values)) {
    if (isTRUE(flag_values[[nm]]) && (nm %in% choices)) return(nm)
  }
  default
}

# Exact Azzalini (1985) skew-normal random draw SN(xi, omega, alpha) using pure base `stats`.
.lst_rsn <- function(n, xi = 0.0, omega = 1.0, alpha = 0.0) {
  n <- as.integer(n)
  if (n <= 0L) return(numeric(0))
  delta <- alpha / sqrt(1.0 + alpha * alpha)
  z <- delta * abs(stats::rnorm(n)) + sqrt(max(0.0, 1.0 - delta * delta)) * stats::rnorm(n)
  as.numeric(xi + omega * z)
}

# Exact Azzalini (1985) skew-normal probability density function.
.lst_dsn <- function(x, xi = 0.0, omega = 1.0, alpha = 0.0) {
  if (!is.finite(omega) || omega <= 0.0) return(rep(NA_real_, length(x)))
  z <- (x - xi) / omega
  (2.0 / omega) * stats::dnorm(z) * stats::pnorm(alpha * z)
}

# Rescaled skew-normal sample with exact mean = xi and sd = omega (matches Classic `.scaledSkewedNormal`).
.lst_scaled_skew_normal <- function(n, xi = 0.0, omega = 1.0, alpha = 0.0) {
  y <- .lst_rsn(n, xi = xi, omega = omega, alpha = alpha)
  if (length(y) < 2L) return(y)
  ms <- jaspStatsNg::js_safe_mean_and_std(y)
  if (!is.finite(ms$sd) || ms$sd <= 0.0) return(rep(xi, length(y)))
  as.numeric(xi + omega * (y - ms$mean) / ms$sd)
}

# Safe sample display window [from, to] inside 1..max_samples.
.lst_sample_window <- function(type, max_samples, single_val = 7L, start_val = 1L, stop_val = 7L) {
  max_samples <- max(1L, as.integer(max_samples))
  clamp <- function(v) max(1L, min(max_samples, as.integer(v)))
  single_val <- clamp(single_val)
  start_val <- clamp(start_val)
  stop_val <- clamp(stop_val)
  if (identical(type, "first")) {
    c(from = 1L, to = single_val)
  } else if (identical(type, "last")) {
    c(from = max(1L, max_samples - single_val + 1L), to = max_samples)
  } else if (identical(type, "range")) {
    c(from = min(start_val, stop_val), to = max(start_val, stop_val))
  } else {
    c(from = 1L, to = max_samples)
  }
}

# Exact analytic Beta(shape1, shape2) HPD credible interval via pure-stats 1D optimization
# (bit-for-bit parity with `HDInterval::hdi(stats::qbeta, credMass = cred_mass, ...)`).
.lst_beta_hpd <- function(shape1, shape2, cred_mass = 0.95, tol = 1e-8) {
  tryCatch({
    opt <- stats::optimize(
      function(p) stats::qbeta(cred_mass + p, shape1 = shape1, shape2 = shape2) -
                  stats::qbeta(p, shape1 = shape1, shape2 = shape2),
      c(0.0, 1.0 - cred_mass),
      tol = tol
    )
    p0 <- opt$minimum
    c(
      stats::qbeta(p0, shape1 = shape1, shape2 = shape2),
      stats::qbeta(cred_mass + p0, shape1 = shape1, shape2 = shape2)
    )
  }, error = function(e) {
    a <- (1.0 - cred_mass) / 2.0
    stats::qbeta(c(a, 1.0 - a), shape1 = shape1, shape2 = shape2)
  })
}

# Pure base-R device-free histogram binning backed by `jaspGraphsNg::jg_histogram_bin_edges()`.
.lst_hist_df <- function(x,
                         edges = NULL,
                         bin_width_type = "sturges",
                         manual_bins = 30L,
                         use_pretty = TRUE,
                         mode = c("count", "density", "rel_freq"),
                         right = FALSE) {
  mode <- match.arg(mode)
  arr <- as.numeric(x)
  arr <- arr[is.finite(arr)]
  if (length(arr) == 0L) stop("Cannot build histogram from empty values.", call. = FALSE)

  if (is.null(edges)) {
    if (identical(tolower(as.character(bin_width_type)[1L]), "manual") && as.integer(manual_bins) < 3L) {
      rng <- range(arr)
      edges <- if (rng[1L] == rng[2L]) {
        pad <- if (rng[1L] == 0.0) 0.5 else abs(rng[1L]) * 0.1
        c(rng[1L] - pad, rng[2L] + pad)
      } else {
        seq(rng[1L], rng[2L], length.out = max(1L, as.integer(manual_bins)) + 1L)
      }
    } else {
      edges <- jaspGraphsNg::jg_histogram_bin_edges(
        arr,
        bin_width_type = bin_width_type,
        manual_bins    = max(1L, min(10000L, as.integer(manual_bins))),
        use_pretty     = isTRUE(use_pretty)
      )$edges
    }
  }
  edges <- as.numeric(edges)
  k <- length(edges) - 1L
  idx <- findInterval(arr, edges, rightmost.closed = TRUE, all.inside = TRUE, left.open = isTRUE(right))
  counts <- tabulate(idx, nbins = k)
  widths <- pmax(diff(edges), 1e-12)
  n <- length(arr)
  y_vals <- switch(
    mode,
    count    = as.numeric(counts),
    density  = as.numeric(counts) / (n * widths),
    rel_freq = as.numeric(counts) / n
  )
  data.frame(
    bin_start = edges[-length(edges)],
    bin_end   = edges[-1L],
    count     = as.integer(counts),
    y         = y_vals
  )
}

# Stacked integer y-positions for theme-free VL6 dotplots (supports `_row_id` brushing).
.lst_stacked_dotplot_df <- function(values, n_bins = 30L, row_ids = NULL) {
  arr <- as.numeric(values)
  n <- length(arr)
  if (n == 0L) {
    df <- data.frame(x = numeric(0), raw_x = numeric(0), y = integer(0), idx = integer(0))
    if (!is.null(row_ids)) df[["_row_id"]] <- integer(0)
    return(df)
  }
  lo <- min(arr)
  hi <- max(arr)
  if (lo == hi) {
    bin_idx <- rep(1L, n)
    centers <- lo
  } else {
    eff_bins <- max(5L, min(60L, as.integer(n_bins)))
    edges <- seq(lo, hi, length.out = eff_bins + 1L)
    bin_idx <- pmax(1L, pmin(eff_bins, findInterval(arr, edges, rightmost.closed = TRUE, all.inside = TRUE)))
    centers <- 0.5 * (edges[-length(edges)] + edges[-1L])
  }
  ord <- order(arr, method = "radix")
  counts <- integer(length(centers))
  x_out <- numeric(n)
  raw_out <- numeric(n)
  y_out <- integer(n)
  rid_out <- if (!is.null(row_ids)) integer(n) else NULL
  for (pos in seq_len(n)) {
    oi <- ord[pos]
    b <- bin_idx[oi]
    counts[b] <- counts[b] + 1L
    x_out[pos] <- centers[b]
    raw_out[pos] <- arr[oi]
    y_out[pos] <- counts[b]
    if (!is.null(rid_out)) rid_out[pos] <- as.integer(row_ids[oi])
  }
  out <- data.frame(x = x_out, raw_x = raw_out, y = y_out, idx = ord)
  if (!is.null(rid_out)) out[["_row_id"]] <- rid_out
  out
}

# ── Pure-R Normality Goodness-of-Fit Tests (exact nortest / goftest parity) ──

.lst_ad_inf <- function(z) {
  if (!is.finite(z) || z <= 0.0) return(0.0)
  if (z >= 100.0) return(1.0)
  if (z < 2.0) {
    return(
      exp(-1.2337141 / z) / sqrt(z) * (
        2.00012 + (
          0.247105 - (0.0649821 - (0.0347962 - (0.0116720 - 0.00168691 * z) * z) * z) * z
        ) * z
      )
    )
  }
  exp(-exp(
    1.0776 - (2.30695 - (0.43424 - (0.082433 - (0.008056 - 0.0003146 * z) * z) * z) * z) * z
  ))
}

.lst_ad_errfix <- function(n, x) {
  c_val <- 0.01265 + 0.1757 / n
  if (x >= 0.8) {
    return(
      x + (-130.2137 + (745.2337 - (1705.091 - (1950.646 - (1116.360 - 255.7844 * x) * x) * x) * x) * x) / n
    )
  }
  if (x < c_val) {
    t_val <- x / c_val
    t_val <- sqrt(max(0.0, t_val)) * (1.0 - t_val) * (49.0 * t_val - 102.0)
    return(x + t_val * (0.0037 / (n * n) + 0.00078 / n + 0.00006) / n)
  }
  t_val <- (x - c_val) / (0.8 - c_val)
  t_val <- -0.00022633 + (6.54034 - (14.6538 - (14.458 - (8.259 - 1.91864 * t_val) * t_val) * t_val) * t_val) * t_val
  x + t_val * (0.04213 + 0.01365 / n) / n
}

# Asymptotic simple-null Cramer-von Mises CDF (Csorgo & Faraway, 1996)
.lst_cvm_simple_cdf <- function(x) {
  if (!is.finite(x) || x <= 0.0) return(0.0)
  if (x >= 10.0) return(1.0)
  total <- 0.0
  for (j in 0L:8L) {
    coef_j <- exp(lgamma(j + 0.5) - lgamma(0.5) - lfactorial(j))
    arg <- (4.0 * j + 1.0)^2 / (16.0 * x)
    if (arg > 700.0) next
    term <- coef_j * sqrt(4.0 * j + 1.0) * exp(-arg) * besselK(arg, nu = 0.25)
    if (is.finite(term)) total <- total + term
  }
  max(0.0, min(1.0, total / (pi^(1.5) * sqrt(x))))
}

.lst_cvm_simple_u <- function(u) {
  u <- pmax(0.0, pmin(1.0, sort(as.numeric(u))))
  n <- length(u)
  if (n < 2L || any(!is.finite(u))) return(c(statistic = NaN, p.value = NaN))
  i <- seq_len(n)
  w2 <- 1.0 / (12.0 * n) + sum((u - (2.0 * i - 1.0) / (2.0 * n))^2)
  c(statistic = as.numeric(w2), p.value = max(0.0, min(1.0, 1.0 - .lst_cvm_simple_cdf(w2))))
}

.lst_ad_simple_z <- function(z) {
  n <- length(z)
  if (n < 2L || any(!is.finite(z))) return(c(statistic = NaN, p.value = NaN))
  zs <- sort(as.numeric(z))
  i <- seq_len(n)
  a2 <- -n - mean((2.0 * i - 1.0) * (stats::pnorm(zs, log.p = TRUE) + rev(stats::pnorm(zs, lower.tail = FALSE, log.p = TRUE))))
  if (!is.finite(a2)) return(c(statistic = Inf, p.value = 0.0))
  cdf <- .lst_ad_errfix(n, .lst_ad_inf(a2))
  c(statistic = as.numeric(a2), p.value = max(0.0, min(1.0, 1.0 - cdf)))
}

# Braun (1980) deterministic group-split small-sample GOF combination (n <= 7).
.lst_braun_split <- function(vals, simple_fn) {
  n <- length(vals)
  if (n <= 4L) return(simple_fn(vals))
  m <- max(1L, as.integer(round(sqrt(n))))
  groups <- jaspNg::jasp_with_seed(1L, sample((seq_len(n) - 1L) %% m))
  s_vec <- numeric(0)
  p_vec <- numeric(0)
  for (g in seq.int(0L, m - 1L)) {
    vg <- vals[groups == g]
    if (length(vg) < 2L) next
    res_g <- simple_fn(vg)
    s_vec <- c(s_vec, res_g[["statistic"]])
    p_vec <- c(p_vec, res_g[["p.value"]])
  }
  if (length(s_vec) == 0L) return(simple_fn(vals))
  p_comb <- 1.0 - (1.0 - min(p_vec))^length(p_vec)
  c(statistic = max(s_vec), p.value = max(0.0, min(1.0, p_comb)))
}

.lst_shapiro_francia <- function(x) {
  arr <- as.numeric(x)
  arr <- arr[is.finite(arr)]
  n <- length(arr)
  if (n < 5L || n > 5000L || all(arr == arr[1L])) {
    return(c(statistic = NaN, p.value = NaN))
  }
  y <- stats::qnorm(jaspStatsNg::js_plotting_positions(n, method = "blom"))
  r <- jaspStatsNg::js_safe_cor(sort(arr), y)
  w <- r * r
  u <- log(n)
  v <- log(u)
  mu <- -1.2725 + 1.0521 * (v - u)
  sig <- 1.0308 - 0.26758 * (v + 2.0 / u)
  pval <- stats::pnorm((log(max(1.0 - w, 1e-16)) - mu) / sig, lower.tail = FALSE)
  c(statistic = as.numeric(w), p.value = max(0.0, min(1.0, as.numeric(pval))))
}

.lst_lilliefors <- function(x) {
  arr <- as.numeric(x)
  arr <- arr[is.finite(arr)]
  n <- length(arr)
  if (n < 5L || all(arr == arr[1L])) return(c(statistic = NaN, p.value = NaN))
  ms <- jaspStatsNg::js_safe_mean_and_std(arr)
  if (!is.finite(ms$sd) || ms$sd <= 0.0) return(c(statistic = NaN, p.value = NaN))
  p <- stats::pnorm(sort((arr - ms$mean) / ms$sd))
  d_stat <- max(max(seq_len(n) / n - p), max(p - (seq_len(n) - 1L) / n))
  kd <- if (n > 100L) d_stat * ((n / 100.0)^0.49) else d_stat
  nd <- if (n > 100L) 100.0 else as.numeric(n)
  pval <- exp(
    -7.01256 * kd^2 * (nd + 2.78019) + 2.99587 * kd * sqrt(nd + 2.78019) -
      0.122119 + 0.974598 / sqrt(nd) + 1.67997 / nd
  )
  if (pval > 0.1) {
    kk <- (sqrt(n) - 0.01 + 0.85 / sqrt(n)) * d_stat
    pval <- if (kk <= 0.302) {
      1.0
    } else if (kk <= 0.5) {
      2.76773 - 19.828315 * kk + 80.709644 * kk^2 - 138.55152 * kk^3 + 81.218052 * kk^4
    } else if (kk <= 0.9) {
      -4.901232 + 40.662806 * kk - 97.490286 * kk^2 + 94.029866 * kk^3 - 32.355711 * kk^4
    } else if (kk <= 1.31) {
      6.198765 - 19.558097 * kk + 23.186922 * kk^2 - 12.234627 * kk^3 + 2.423045 * kk^4
    } else {
      0.0
    }
  }
  c(statistic = as.numeric(d_stat), p.value = max(0.0, min(1.0, as.numeric(pval))))
}

.lst_cvm_norm_test <- function(x, mu_est = NULL, sd_est = NULL) {
  arr <- as.numeric(x)
  arr <- arr[is.finite(arr)]
  n <- length(arr)
  if (n < 2L || all(arr == arr[1L])) return(c(statistic = NaN, p.value = NaN))
  ms <- jaspStatsNg::js_safe_mean_and_std(arr)
  if (!is.finite(ms$sd) || ms$sd <= 0.0) return(c(statistic = NaN, p.value = NaN))

  if (n <= 7L) {
    loc <- if (!is.null(mu_est) && is.finite(mu_est)) mu_est else ms$mean
    sc <- if (!is.null(sd_est) && is.finite(sd_est) && sd_est > 0.0) sd_est else ms$sd
    return(.lst_braun_split(stats::pnorm((arr - loc) / sc), .lst_cvm_simple_u))
  }
  p <- stats::pnorm(sort((arr - ms$mean) / ms$sd))
  i <- seq_len(n)
  w <- 1.0 / (12.0 * n) + sum((p - (2.0 * i - 1.0) / (2.0 * n))^2)
  ww <- (1.0 + 0.5 / n) * w
  pval <- if (ww < 0.0275) {
    1.0 - exp(-13.953 + 775.5 * ww - 12542.61 * ww^2)
  } else if (ww < 0.051) {
    1.0 - exp(-5.903 + 179.546 * ww - 1515.29 * ww^2)
  } else if (ww < 0.092) {
    exp(0.886 - 31.62 * ww + 10.897 * ww^2)
  } else if (ww < 1.1) {
    exp(1.111 - 34.242 * ww + 12.832 * ww^2)
  } else {
    7.37e-10
  }
  c(statistic = as.numeric(w), p.value = max(0.0, min(1.0, as.numeric(pval))))
}

.lst_ad_norm_test <- function(x, mu_est = NULL, sd_est = NULL) {
  arr <- as.numeric(x)
  arr <- arr[is.finite(arr)]
  n <- length(arr)
  if (n < 2L || all(arr == arr[1L])) return(c(statistic = NaN, p.value = NaN))
  ms <- jaspStatsNg::js_safe_mean_and_std(arr)
  if (!is.finite(ms$sd) || ms$sd <= 0.0) return(c(statistic = NaN, p.value = NaN))

  if (n <= 7L) {
    loc <- if (!is.null(mu_est) && is.finite(mu_est)) mu_est else ms$mean
    sc <- if (!is.null(sd_est) && is.finite(sd_est) && sd_est > 0.0) sd_est else ms$sd
    return(.lst_braun_split((arr - loc) / sc, .lst_ad_simple_z))
  }
  z <- sort((arr - ms$mean) / ms$sd)
  i <- seq_len(n)
  a2 <- -n - mean((2.0 * i - 1.0) * (stats::pnorm(z, log.p = TRUE) + rev(stats::pnorm(z, lower.tail = FALSE, log.p = TRUE))))
  aa <- (1.0 + 0.75 / n + 2.25 / (n * n)) * a2
  pval <- if (aa < 0.2) {
    1.0 - exp(-13.436 + 101.14 * aa - 223.73 * aa^2)
  } else if (aa < 0.34) {
    1.0 - exp(-8.318 + 42.796 * aa - 59.938 * aa^2)
  } else if (aa < 0.6) {
    exp(0.9177 - 4.279 * aa - 1.38 * aa^2)
  } else if (aa < 10.0) {
    exp(1.2937 - 5.709 * aa + 0.0186 * aa^2)
  } else {
    3.7e-24
  }
  c(statistic = as.numeric(a2), p.value = max(0.0, min(1.0, as.numeric(pval))))
}

.lst_ks_norm_test <- function(x, mu_hat, sd_hat) {
  arr <- as.numeric(x)
  arr <- arr[is.finite(arr)]
  if (length(arr) < 2L || !is.finite(sd_hat) || sd_hat <= 0.0) {
    return(c(statistic = NaN, p.value = NaN))
  }
  res <- suppressWarnings(tryCatch(
    stats::ks.test(arr, "pnorm", mean = mu_hat, sd = sd_hat),
    error = function(e) NULL
  ))
  if (is.null(res)) return(c(statistic = NaN, p.value = NaN))
  c(statistic = unname(as.numeric(res$statistic)), p.value = unname(as.numeric(res$p.value)))
}

# Asymptotic CI for contingency coefficient phi (matches Classic `.tsPhiCi` / `statpsych::ci.phi`).
.lst_phi_ci <- function(f00, f01, f10, f11, ci_level = 0.95) {
  n <- f00 + f01 + f10 + f11
  if (!is.finite(n) || n <= 0.0) return(c(phi = NaN, lower = NaN, upper = NaN))
  p00 <- f00 / n; p01 <- f01 / n; p10 <- f10 / n; p11 <- f11 / n
  p0x <- p00 + p01; p1x <- p10 + p11; px0 <- p00 + p10; px1 <- p01 + p11
  denom <- sqrt(max(0.0, p1x * p0x * px1 * px0))
  if (!is.finite(denom) || denom <= 0.0) return(c(phi = NaN, lower = NaN, upper = NaN))
  phi <- (p11 * p00 - p10 * p01) / denom
  v1 <- 1.0 - phi^2
  v2 <- phi + 0.5 * phi^3
  v3 <- (p0x - p1x) * (px0 - px1) / denom
  v4 <- (0.75 * phi^2) * (((p0x - p1x)^2) / (p0x * p1x) + ((px0 - px1)^2) / (px0 * px1))
  se <- sqrt(max(0.0, (v1 + v2 * v3 + v4) / n))
  ci <- jaspStatsNg::js_z_ci(phi, se, ci_level = ci_level)
  c(phi = as.numeric(phi), lower = max(-1.0, ci[1L]), upper = min(1.0, ci[2L]))
}
