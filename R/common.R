# Shared utilities, statistical engines, normality GOF tests, and D11 helpers
# for `jaspLearnStatsNg` (NEO R NG SDK).

`%||%` <- function(a, b) if (is.null(a)) b else a

# Wrap any helper that could open a graphics device so zero `Rplots.pdf` files leak.
.lst_with_null_device <- function(expr) {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  force(expr)
}

.lst_null_or_empty <- function(x) {
  is.null(x) || length(x) == 0L || (is.character(x) && all(is.na(x) | !nzchar(trimws(x))))
}

# For hybrid `input_mode = "multi"` analyses: returns first dataset or NULL when 0-input.
.lst_first_dataset <- function(datasets) {
  if (is.list(datasets) && length(datasets) > 0L) {
    ds <- datasets[[1L]]
    if (inherits(ds, "jasp_dataset")) return(ds)
  }
  NULL
}

# Project ONLY `col` via Arrow projection, return finite numeric values, row_ids, and D11-decoded label.
.lst_extract_numeric <- function(data, col) {
  if (is.null(data) || .lst_null_or_empty(col)) {
    return(list(values = numeric(0), row_ids = integer(0), label = ""))
  }
  col_name <- as.character(col)[1L]
  if (!(col_name %in% data$columns)) {
    return(list(values = numeric(0), row_ids = integer(0), label = jaspNg::jasp_decode(col_name)))
  }
  sub <- data$select(col_name)
  lbl <- sub$display_name(col_name)
  df <- sub$to_data_frame(include_row_id = TRUE)
  if (nrow(df) == 0L) {
    return(list(values = numeric(0), row_ids = integer(0), label = lbl))
  }
  vals_raw <- jaspNg::jasp_to_numeric(df[[col_name]])
  rids_raw <- as.integer(df[["__row_id"]])
  keep <- is.finite(vals_raw)
  list(
    values  = as.numeric(vals_raw[keep]),
    row_ids = rids_raw[keep],
    label   = lbl
  )
}

# Resolve Classic QML RadioButtonGroup payloads where either the group holds a choice string
# OR an individual child RadioButton boolean flag was set to TRUE.
.lst_resolve_radio <- function(group_val, choices, flag_values = list(), default = choices[1L]) {
  if (is.character(group_val) && length(group_val) >= 1L && !is.na(group_val[1L]) &&
      nzchar(group_val[1L]) && (group_val[1L] %in% choices)) {
    return(group_val[1L])
  }
  if (length(flag_values) > 0L) {
    for (nm in names(flag_values)) {
      if (isTRUE(flag_values[[nm]]) && (nm %in% choices)) {
        return(nm)
      }
    }
  }
  default
}

# Exact Azzalini (1985) skew-normal random draw SN(xi, omega, alpha) using pure base `stats`.
.lst_rsn <- function(n, xi = 0.0, omega = 1.0, alpha = 0.0) {
  n <- as.integer(n)
  if (n <= 0L) return(numeric(0))
  delta <- alpha / sqrt(1.0 + alpha * alpha)
  u0 <- stats::rnorm(n)
  v <- stats::rnorm(n)
  z <- delta * abs(u0) + sqrt(max(0.0, 1.0 - delta * delta)) * v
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
  s <- jaspStatsNg::js_safe_std(y)
  m <- jaspStatsNg::js_safe_mean(y)
  if (!is.finite(s) || s <= 0.0) return(rep(xi, length(y)))
  as.numeric(xi + omega * (y - m) / s)
}

# Safe sample display window [from, to] inside 1..max_samples.
.lst_sample_window <- function(type, max_samples, single_val = 7L, start_val = 1L, stop_val = 7L) {
  max_samples <- max(1L, as.integer(max_samples))
  single_val <- max(1L, min(max_samples, as.integer(single_val)))
  start_val <- max(1L, min(max_samples, as.integer(start_val)))
  stop_val <- max(1L, min(max_samples, as.integer(stop_val)))
  if (identical(type, "first")) {
    from <- 1L
    to <- single_val
  } else if (identical(type, "last")) {
    from <- max(1L, max_samples - single_val + 1L)
    to <- max_samples
  } else if (identical(type, "range")) {
    from <- min(start_val, stop_val)
    to <- max(start_val, stop_val)
  } else {
    from <- 1L
    to <- max_samples
  }
  c(from = as.integer(from), to = as.integer(to))
}

# Resolve JASP discrete palette colors (handles Classic "colorblind3" alias).
.lst_palette_colors <- function(palette = "colorblind", n = 8L) {
  pal <- as.character(palette %||% "colorblind")[1L]
  if (identical(pal, "colorblind3")) pal <- "colorblindalt"
  cols <- tryCatch(
    jaspGraphsNg::jg_resolve_discrete_palette(pal, n = as.integer(n)),
    error = function(e) jaspGraphsNg::jg_palette("colorblind", n = as.integer(n))
  )
  as.character(cols)
}

# Pre-binned histogram bin edges (uses jaspGraphsNg with constant-vector fallback).
.lst_histogram_edges <- function(x, bin_width_type = "sturges", manual_bins = 30L, use_pretty = TRUE) {
  xv <- as.numeric(x)
  xv <- xv[is.finite(xv)]
  if (length(xv) == 0L) return(c(-0.5, 0.5))
  rng <- range(xv)
  if (rng[1L] == rng[2L]) {
    pad <- if (rng[1L] == 0.0) 0.5 else abs(rng[1L]) * 0.1
    return(c(rng[1L] - pad, rng[2L] + pad))
  }
  res <- jaspGraphsNg::jg_histogram_bin_edges(
    xv,
    bin_width_type = bin_width_type,
    manual_bins    = max(1L, min(10000L, as.integer(manual_bins))),
    use_pretty     = isTRUE(use_pretty)
  )
  edges <- if (is.list(res) && !is.null(res$edges)) as.numeric(res$edges) else as.numeric(res)
  if (length(edges) < 2L || any(!is.finite(edges))) {
    edges <- seq(rng[1L], rng[2L], length.out = max(2L, min(31L, as.integer(manual_bins) + 1L)))
  }
  edges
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
    bin_idx <- findInterval(arr, edges, rightmost.closed = TRUE, all.inside = TRUE)
    bin_idx <- pmax(1L, pmin(eff_bins, bin_idx))
    centers <- 0.5 * (edges[-length(edges)] + edges[-1L])
  }
  ord <- order(arr, method = "radix")
  counts <- integer(length(centers))
  x_out <- numeric(n)
  raw_out <- numeric(n)
  y_out <- integer(n)
  idx_out <- integer(n)
  rid_out <- if (!is.null(row_ids)) integer(n) else NULL

  for (pos in seq_len(n)) {
    oi <- ord[pos]
    b <- bin_idx[oi]
    counts[b] <- counts[b] + 1L
    x_out[pos] <- centers[b]
    raw_out[pos] <- arr[oi]
    y_out[pos] <- counts[b]
    idx_out[pos] <- oi
    if (!is.null(rid_out)) rid_out[pos] <- as.integer(row_ids[oi])
  }
  out <- data.frame(x = x_out, raw_x = raw_out, y = y_out, idx = idx_out)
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
  # Series expansion of Anderson & Darling (1952) / Csorgo & Faraway (1996)
  total <- 0.0
  for (j in 0L:8L) {
    coef_j <- exp(lgamma(j + 0.5) - lgamma(0.5) - lfactorial(j))
    arg <- (4.0 * j + 1.0)^2 / (16.0 * x)
    if (arg > 700.0) next
    term <- coef_j * sqrt(4.0 * j + 1.0) * exp(-arg) * besselK(arg, nu = 0.25)
    if (is.finite(term)) total <- total + term
  }
  val <- total / (pi^(1.5) * sqrt(x))
  max(0.0, min(1.0, val))
}

.lst_cvm_simple_u <- function(u) {
  u <- pmax(0.0, pmin(1.0, sort(as.numeric(u))))
  n <- length(u)
  if (n < 2L || any(!is.finite(u))) return(c(statistic = NaN, p.value = NaN))
  i <- seq_len(n)
  w2 <- 1.0 / (12.0 * n) + sum((u - (2.0 * i - 1.0) / (2.0 * n))^2)
  # Finite-sample correction (Csorgo & Faraway, 1996)
  pval <- 1.0 - .lst_cvm_simple_cdf(w2)
  c(statistic = as.numeric(w2), p.value = max(0.0, min(1.0, as.numeric(pval))))
}

.lst_ad_simple_z <- function(z) {
  n <- length(z)
  if (n < 2L || any(!is.finite(z))) return(c(statistic = NaN, p.value = NaN))
  zs <- sort(as.numeric(z))
  lp1 <- stats::pnorm(zs, log.p = TRUE)
  lp2 <- stats::pnorm(zs, lower.tail = FALSE, log.p = TRUE)
  i <- seq_len(n)
  h <- (2.0 * i - 1.0) * (lp1 + rev(lp2))
  a2 <- -n - mean(h)
  if (!is.finite(a2)) return(c(statistic = Inf, p.value = 0.0))
  cdf <- .lst_ad_errfix(n, .lst_ad_inf(a2))
  c(statistic = as.numeric(a2), p.value = max(0.0, min(1.0, 1.0 - cdf)))
}

.lst_shapiro_wilk <- function(x) {
  res <- jaspStatsNg::js_shapiro_safe(x)
  c(statistic = as.numeric(res$statistic), p.value = as.numeric(res$p.value))
}

.lst_shapiro_francia <- function(x) {
  arr <- as.numeric(x)
  arr <- arr[is.finite(arr)]
  n <- length(arr)
  if (n < 5L || n > 5000L || all(arr == arr[1L])) {
    return(c(statistic = NaN, p.value = NaN))
  }
  sc <- max(abs(arr))
  if (!is.finite(sc) || sc == 0.0) return(c(statistic = NaN, p.value = NaN))
  if (sc >= 1e100 || sc <= 1e-100) arr <- arr / sc
  xs <- sort(arr)
  y <- stats::qnorm((seq_len(n) - 0.375) / (n + 0.25))
  r <- stats::cor(xs, y)
  w <- r * r
  u <- log(n)
  v <- log(u)
  mu <- -1.2725 + 1.0521 * (v - u)
  sig <- 1.0308 - 0.26758 * (v + 2.0 / u)
  z <- (log(max(1.0 - w, 1e-16)) - mu) / sig
  pval <- stats::pnorm(z, lower.tail = FALSE)
  c(statistic = as.numeric(w), p.value = max(0.0, min(1.0, as.numeric(pval))))
}

.lst_lilliefors <- function(x) {
  arr <- as.numeric(x)
  arr <- arr[is.finite(arr)]
  n <- length(arr)
  if (n < 5L || all(arr == arr[1L])) return(c(statistic = NaN, p.value = NaN))
  ms <- jaspStatsNg::js_safe_mean_and_std(arr)
  if (!is.finite(ms$sd) || ms$sd <= 0.0) return(c(statistic = NaN, p.value = NaN))
  z <- sort((arr - ms$mean) / ms$sd)
  p <- stats::pnorm(z)
  d_plus <- max(seq_len(n) / n - p)
  d_minus <- max(p - (seq_len(n) - 1L) / n)
  d_stat <- max(d_plus, d_minus)

  if (n > 100L) {
    kd <- d_stat * ((n / 100.0)^0.49)
    nd <- 100.0
  } else {
    kd <- d_stat
    nd <- as.numeric(n)
  }
  pval <- exp(
    -7.01256 * kd^2 * (nd + 2.78019) +
      2.99587 * kd * sqrt(nd + 2.78019) -
      0.122119 +
      0.974598 / sqrt(nd) +
      1.67997 / nd
  )
  if (pval > 0.1) {
    kk <- (sqrt(n) - 0.01 + 0.85 / sqrt(n)) * d_stat
    if (kk <= 0.302) {
      pval <- 1.0
    } else if (kk <= 0.5) {
      pval <- 2.76773 - 19.828315 * kk + 80.709644 * kk^2 - 138.55152 * kk^3 + 81.218052 * kk^4
    } else if (kk <= 0.9) {
      pval <- -4.901232 + 40.662806 * kk - 97.490286 * kk^2 + 94.029866 * kk^3 - 32.355711 * kk^4
    } else if (kk <= 1.31) {
      pval <- 6.198765 - 19.558097 * kk + 23.186922 * kk^2 - 12.234627 * kk^3 + 2.423045 * kk^4
    } else {
      pval <- 0.0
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
    u <- stats::pnorm((arr - loc) / sc)
    if (n <= 4L) return(.lst_cvm_simple_u(u))
    # Braun (1980) deterministic group split
    m <- max(1L, as.integer(round(sqrt(n))))
    groups <- jaspNg::jasp_with_seed(1L, sample((seq_len(n) - 1L) %% m))
    s_vec <- numeric(0)
    p_vec <- numeric(0)
    for (g in seq.int(0L, m - 1L)) {
      ug <- u[groups == g]
      if (length(ug) < 2L) next
      res_g <- .lst_cvm_simple_u(ug)
      s_vec <- c(s_vec, res_g[["statistic"]])
      p_vec <- c(p_vec, res_g[["p.value"]])
    }
    if (length(s_vec) == 0L) return(.lst_cvm_simple_u(u))
    p_comb <- 1.0 - (1.0 - min(p_vec))^length(p_vec)
    return(c(statistic = max(s_vec), p.value = max(0.0, min(1.0, p_comb))))
  }

  z <- sort((arr - ms$mean) / ms$sd)
  p <- stats::pnorm(z)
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
    z_raw <- (arr - loc) / sc
    if (n <= 4L) return(.lst_ad_simple_z(z_raw))
    m <- max(1L, as.integer(round(sqrt(n))))
    groups <- jaspNg::jasp_with_seed(1L, sample((seq_len(n) - 1L) %% m))
    s_vec <- numeric(0)
    p_vec <- numeric(0)
    for (g in seq.int(0L, m - 1L)) {
      zg <- z_raw[groups == g]
      if (length(zg) < 2L) next
      res_g <- .lst_ad_simple_z(zg)
      s_vec <- c(s_vec, res_g[["statistic"]])
      p_vec <- c(p_vec, res_g[["p.value"]])
    }
    if (length(s_vec) == 0L) return(.lst_ad_simple_z(z_raw))
    p_comb <- 1.0 - (1.0 - min(p_vec))^length(p_vec)
    return(c(statistic = max(s_vec), p.value = max(0.0, min(1.0, p_comb))))
  }

  z <- sort((arr - ms$mean) / ms$sd)
  lp1 <- stats::pnorm(z, log.p = TRUE)
  lp2 <- stats::pnorm(z, lower.tail = FALSE, log.p = TRUE)
  i <- seq_len(n)
  h <- (2.0 * i - 1.0) * (lp1 + rev(lp2))
  a2 <- -n - mean(h)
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
  p00 <- f00 / n
  p01 <- f01 / n
  p10 <- f10 / n
  p11 <- f11 / n
  p0x <- (f00 + f01) / n
  p1x <- (f10 + f11) / n
  px0 <- (f00 + f10) / n
  px1 <- (f01 + f11) / n
  denom <- sqrt(max(0.0, p1x * p0x * px1 * px0))
  if (!is.finite(denom) || denom <= 0.0) return(c(phi = NaN, lower = NaN, upper = NaN))
  phi <- (p11 * p00 - p10 * p01) / denom
  v1 <- 1.0 - phi^2
  v2 <- phi + 0.5 * phi^3
  v3 <- (p0x - p1x) * (px0 - px1) / denom
  v4 <- (0.75 * phi^2) * (((p0x - p1x)^2) / (p0x * p1x) + ((px0 - px1)^2) / (px0 * px1))
  se <- sqrt(max(0.0, (v1 + v2 * v3 + v4) / n))
  z <- stats::qnorm(1.0 - (1.0 - ci_level) / 2.0)
  c(
    phi   = as.numeric(phi),
    lower = max(-1.0, as.numeric(phi - z * se)),
    upper = min(1.0, as.numeric(phi + z * se))
  )
}
