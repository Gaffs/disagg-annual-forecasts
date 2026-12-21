# ==============================================================================
# Standalone Annual-to-Quarterly GDP Growth Disaggregation (Upgraded tau-KKT)
# ==============================================================================
# Purpose:
#   Converts 1-5+ years of annual-average GDP growth forecasts into smooth,
#   economically coherent quarterly growth paths when k in {0, 1, 2, 3}
#   quarters of the first forecast year are already observed.
#
# Core architectural features:
#   1. Unified Dual-Regularized Saddle-Point KKT System:
#      Solves [P, J_f'; J_f, -Sigma_rho] [r_f; mu] = [p0; g_rhs] with symmetric
#      diagonal equilibration. Eliminates 1/rho primal inversion and hard/soft
#      branching, remains uniformly well-conditioned across tau in [0, Inf)
#      (including tau -> 0+), and computes r_f, dual shadow prices mu, and
#      effective degrees of freedom tr(J_f M_12) in a single matrix solve.
#   2. Full Cross-Year Error Covariance:
#      Models Sigma_rho = tau * W_active W_active' + diag(rho_floor), capturing
#      the cross-year error correlation (~0.48 at k = 2, 3) induced by observed
#      quarters shared across adjacent 7-quarter annual windows.
#   3. Exact Arithmetic Level-Sum Reconciliation (Gauss-Newton SQP):
#      Uses the Mariano-Murasawa (2003) geometric-mean solution as the initial
#      iterate, then runs 2-4 analytical-Jacobian Gauss-Newton KKT steps on
#      true 4-quarter arithmetic level sums, eliminating the AM-GM linearization
#      bias to machine precision (< 1e-11 pp).
#   4. Kalman-Filtered Boundary Continuity & Tension-Curvature Penalty:
#      Combines unit first-difference tension ||D1 r_f||_2^2, second-difference
#      curvature penalty lambda_d2 * ||D2 r_f||_2^2 (default 1.0, preventing
#      terminal-year flattening), and a local-level Kalman-filtered boundary
#      anchor anchor_weight * (r_{f,1} - r_anchor)^2 (default 0.35, preserving
#      cyclical momentum, preventing H = 1 degeneracy, and damping noisy
#      single-quarter blips).
#   5. Vintage-Free Calibration & Diagnostics:
#      Provides deterministic shock-absorption calibration, 1D Kalman profile
#      MLE quarterly irregular-to-trend variance estimation (handling excluded
#      crisis years natively as missing data), and persistence-adaptive
#      parameter recommendations requiring zero historical vintage metadata.
#
# Prerequisites:
#   library(tidyverse)  # base R solve(), stats::optimise(), stats::uniroot()
# ==============================================================================

library(tidyverse)


# ==============================================================================
# 1. FISCAL-YEAR ALIGNMENT, WEIGHT MATRICES & EXACT LEVEL-SUM JACOBIAN
# ==============================================================================

#' Build Mariano-Murasawa (2003) triangle-weight matrix for H forecast years
#'
#' Columns span `(Y_1 - 1)FQ2` through `Y_H FQ4`, total length `3 + 4 * H`.
build_mariano_murasawa_weights <- function(n_years) {
  n_years <- as.integer(n_years)
  if (is.na(n_years) || n_years < 1L) {
    stop("n_years must be a positive integer.", call. = FALSE)
  }

  tri_w <- c(0.25, 0.50, 0.75, 1.00, 0.75, 0.50, 0.25)
  n_cols <- 3L + 4L * n_years
  W <- matrix(0, nrow = n_years, ncol = n_cols)

  for (i in seq_len(n_years)) {
    start_col <- 4L * (i - 1L) + 1L
    W[i, start_col:(start_col + 6L)] <- tri_w
  }

  W
}


#' Evaluate exact arithmetic annual-average log-growth and analytical Jacobian
#'
#' Computes `R_true_h = 100 * ln(sum_{q=1}^4 L_{h,q} / sum_{q=1}^4 L_{h-1,q})`
#' and exact partial derivatives `d(R_true) / d(r_f)` for Gauss-Newton SQP.
#' At constant quarterly levels, the analytical Jacobian reduces identically
#' to the Mariano-Murasawa (2003) `[0.25, 0.50, 0.75, 1.00, 0.75, 0.50, 0.25]`
#' triangle weights.
eval_exact_annual_log_growth <- function(r_obs, r_f, n_years) {
  n_years <- as.integer(n_years)
  r_all <- c(as.numeric(r_obs), as.numeric(r_f))
  cum_log <- c(0, cumsum(r_all) / 100)

  if (any(!is.finite(cum_log)) || max(abs(cum_log)) > 60) {
    return(list(valid = FALSE, R_true = rep(NA_real_, n_years), J_obs = NULL, J_f = NULL))
  }

  L <- exp(cum_log)
  S <- numeric(n_years + 1L)
  for (y in 0:n_years) {
    S[y + 1L] <- sum(L[(4L * y + 1L):(4L * y + 4L)])
  }
  if (any(!is.finite(S)) || any(S <= 0)) {
    return(list(valid = FALSE, R_true = rep(NA_real_, n_years), J_obs = NULL, J_f = NULL))
  }

  R_true <- 100 * log(S[2:(n_years + 1L)] / S[1:n_years])
  n_all <- length(r_all)
  J_all <- matrix(0, nrow = n_years, ncol = n_all)

  for (h in seq_len(n_years)) {
    sh_prev <- L[(4L * (h - 1L) + 1L):(4L * (h - 1L) + 4L)] / S[h]
    sh_curr <- L[(4L * h + 1L):(4L * h + 4L)] / S[h + 1L]

    m_prev <- (4L * (h - 1L) + 1L):(4L * (h - 1L) + 3L)
    J_all[h, m_prev[1L]] <- sh_prev[1L]
    J_all[h, m_prev[2L]] <- sh_prev[1L] + sh_prev[2L]
    J_all[h, m_prev[3L]] <- sh_prev[1L] + sh_prev[2L] + sh_prev[3L]

    m_curr <- (4L * h):(4L * h + 3L)
    J_all[h, m_curr[1L]] <- 1.0
    J_all[h, m_curr[2L]] <- sum(sh_curr[2:4])
    J_all[h, m_curr[3L]] <- sum(sh_curr[3:4])
    J_all[h, m_curr[4L]] <- sh_curr[4L]
  }

  n_obs <- length(r_obs)
  list(
    valid  = TRUE,
    R_true = R_true,
    J_obs  = J_all[, seq_len(n_obs), drop = FALSE],
    J_f    = J_all[, seq.int(n_obs + 1L, n_all), drop = FALSE]
  )
}


#' Validate financial/fiscal year alignment arguments
validate_fy_args <- function(fy_start_quarter = 1L, fy_label_by = c("end", "start")) {
  fy_label_by <- match.arg(fy_label_by)
  if (!is.numeric(fy_start_quarter) ||
      length(fy_start_quarter) != 1L ||
      !is.finite(fy_start_quarter) ||
      fy_start_quarter != floor(fy_start_quarter) ||
      !(as.integer(fy_start_quarter) %in% 1:4)) {
    stop(
      "fy_start_quarter must be a single integer in 1:4 (1=Jan-Dec, 2=Apr-Mar, 3=Jul-Jun, 4=Oct-Sep).",
      call. = FALSE
    )
  }
  list(fy_start_quarter = as.integer(fy_start_quarter), fy_label_by = fy_label_by)
}


#' Calendar quarter index (`4 * year + quarter`) of fiscal quarter 1 (FQ1)
fy_start_q_idx <- function(fy_year, fy_start_quarter = 1L, fy_label_by = c("end", "start")) {
  fy <- validate_fy_args(fy_start_quarter, fy_label_by)
  fy_year <- as.integer(fy_year)
  start_cal_yr <- if (fy$fy_start_quarter == 1L || fy$fy_label_by == "start") {
    fy_year
  } else {
    fy_year - 1L
  }
  4L * start_cal_yr + fy$fy_start_quarter
}


#' Map calendar `(year, quarter)` vectors to `(fiscal_year, fiscal_quarter)`
cal_to_fiscal <- function(year, quarter, fy_start_quarter = 1L, fy_label_by = c("end", "start")) {
  fy <- validate_fy_args(fy_start_quarter, fy_label_by)
  yr <- as.integer(year)
  qt <- as.integer(quarter)
  fy_q <- as.integer(((qt - fy$fy_start_quarter) %% 4L) + 1L)
  fy_start_yr <- yr - as.integer(qt < fy$fy_start_quarter)
  fy_yr <- if (fy$fy_start_quarter == 1L || fy$fy_label_by == "start") {
    fy_start_yr
  } else {
    fy_start_yr + 1L
  }
  list(fiscal_year = fy_yr, fiscal_quarter = fy_q)
}


#' Format human-readable fiscal year label (`"2026"` for CY, `"FY2026-27"` for Apr-Mar)
format_fy_label <- function(fy_year, fy_start_quarter = 1L, fy_label_by = c("end", "start")) {
  fy <- validate_fy_args(fy_start_quarter, fy_label_by)
  fy_year <- as.integer(fy_year)
  if (fy$fy_start_quarter == 1L) {
    return(as.character(fy_year))
  }
  start_cal_yr <- if (fy$fy_label_by == "start") fy_year else fy_year - 1L
  sprintf("FY%d-%02d", start_cal_yr, (start_cal_yr + 1L) %% 100L)
}


#' Convert calendar quarter index (`4 * year + quarter`) to `"YYYY-Q[1-4]"`
q_idx_to_period <- function(q_idx) {
  q_idx <- as.integer(q_idx)
  sprintf("%d-Q%d", (q_idx - 1L) %/% 4L, (q_idx - 1L) %% 4L + 1L)
}


# ==============================================================================
# 2. INPUT STANDARDIZATION, SEASONALITY GUARDRAIL & BOUNDARY KALMAN FILTER
# ==============================================================================

#' Check observed quarterly growth series for residual seasonality (NSA warning)
check_residual_seasonality <- function(r_vec, quarter_vec) {
  ok <- is.finite(r_vec) & !is.na(quarter_vec)
  r <- r_vec[ok]
  q <- as.integer(quarter_vec[ok])
  n <- length(r)
  if (n < 12L || stats::sd(r) <= 1e-8) {
    return(list(is_seasonal = FALSE, acf4 = NA_real_, seasonal_r2 = NA_real_))
  }

  acf1 <- stats::cor(r[-1L], r[-n])
  acf4 <- stats::cor(r[5:n], r[1:(n - 4L)])

  # Quarter-of-year variance share (one-way seasonal R^2 on detrended growth)
  r_detrend <- r - stats::ave(r, seq_along(r) %/% 4L, FUN = mean)
  tot_ss <- sum((r_detrend - mean(r_detrend))^2)
  seasonal_r2 <- if (tot_ss > 0 && length(unique(q)) == 4L) {
    q_means <- stats::ave(r_detrend, q, FUN = mean)
    sum((q_means - mean(r_detrend))^2) / tot_ss
  } else {
    0
  }

  is_seasonal <- is.finite(acf4) && is.finite(acf1) && (acf4 > 0.55) && (acf4 > acf1 + 0.25) && (seasonal_r2 > 0.50)
  list(is_seasonal = is_seasonal, acf4 = acf4, seasonal_r2 = seasonal_r2)
}


#' Validate and standardize observed quarterly levels or growth rates
#'
#' Validates strictly positive levels (`value > 0`) or valid growth rates
#' (`qoq_pct > -100`), automatically retains the latest contiguous valid run
#' covering `(first_forecast_year - 1)FQ1` through the forecast cutoff (so
#' ancient gaps decades earlier do not break long historical series), checks
#' for residual seasonality, and constructs `level_index`.
standardize_observed_quarterly <- function(
  observed_q,
  first_forecast_year,
  input_type       = c("auto", "level", "growth"),
  annualized       = FALSE,
  fy_start_quarter = 1L,
  fy_label_by      = c("end", "start"),
  warn_seasonality = TRUE
) {
  input_type <- match.arg(input_type)
  fy <- validate_fy_args(fy_start_quarter, fy_label_by)
  first_forecast_year <- as.integer(first_forecast_year)
  first_fy_lbl <- format_fy_label(first_forecast_year, fy$fy_start_quarter, fy$fy_label_by)
  next_fy_lbl  <- format_fy_label(first_forecast_year + 1L, fy$fy_start_quarter, fy$fy_label_by)

  if (!all(c("year", "quarter") %in% names(observed_q))) {
    stop("observed_q must contain 'year' and 'quarter' columns.", call. = FALSE)
  }

  has_level  <- "value" %in% names(observed_q)
  has_growth <- "qoq_pct" %in% names(observed_q)

  if (input_type == "auto") {
    if (has_level) {
      input_type <- "level"
    } else if (has_growth) {
      input_type <- "growth"
    } else {
      stop(
        "observed_q must contain either 'value' (quarterly level) or 'qoq_pct' (quarterly growth %).",
        call. = FALSE
      )
    }
  } else if (input_type == "level" && !has_level) {
    stop("input_type = 'level' requires a 'value' column in observed_q.", call. = FALSE)
  } else if (input_type == "growth" && !has_growth) {
    stop("input_type = 'growth' requires a 'qoq_pct' column in observed_q.", call. = FALSE)
  }

  obs <- observed_q |>
    dplyr::mutate(
      year    = as.integer(year),
      quarter = as.integer(quarter),
      q_idx   = 4L * year + quarter
    ) |>
    dplyr::arrange(q_idx)

  if (nrow(obs) == 0L) {
    stop("observed_q must contain at least one row.", call. = FALSE)
  }
  if (any(is.na(obs$year)) || any(is.na(obs$quarter)) || any(!(obs$quarter %in% 1:4))) {
    stop("observed_q 'year' must be integer and 'quarter' must be in 1:4.", call. = FALSE)
  }
  if (any(duplicated(obs$q_idx))) {
    stop("observed_q contains duplicate year-quarter entries.", call. = FALSE)
  }

  first_fy_fq1_idx     <- fy_start_q_idx(first_forecast_year, fy$fy_start_quarter, fy$fy_label_by)
  prev_fy_fq4_idx      <- first_fy_fq1_idx - 1L
  prev_fy_fq1_idx      <- first_fy_fq1_idx - 4L
  req_growth_start_idx <- first_fy_fq1_idx - 3L
  max_allowed_idx      <- first_fy_fq1_idx + 3L

  last_obs_idx <- max(obs$q_idx)
  if (last_obs_idx >= max_allowed_idx) {
    stop(
      sprintf(
        "First forecast year %s already has all 4 quarters observed (k = 4). Start annual_forecasts at %s (%d) instead.",
        first_fy_lbl, next_fy_lbl, first_forecast_year + 1L
      ),
      call. = FALSE
    )
  }
  if (last_obs_idx < prev_fy_fq4_idx) {
    stop(
      sprintf(
        "observed_q must extend at least through %s (no gap before first forecast year %s).",
        q_idx_to_period(prev_fy_fq4_idx), first_fy_lbl
      ),
      call. = FALSE
    )
  }

  # Validate values in required window and isolate latest contiguous valid run
  if (input_type == "level") {
    obs$value <- as.numeric(obs$value)
    in_req <- obs$q_idx >= prev_fy_fq1_idx
    if (any(!is.finite(obs$value[in_req]) | obs$value[in_req] <= 0)) {
      stop(
        sprintf(
          "observed_q 'value' must be finite and strictly positive (> 0) across %s..%s.",
          q_idx_to_period(prev_fy_fq1_idx), q_idx_to_period(last_obs_idx)
        ),
        call. = FALSE
      )
    }
    valid_row <- is.finite(obs$value) & (obs$value > 0)
  } else {
    obs$raw_g <- as.numeric(obs$qoq_pct)
    in_req <- obs$q_idx >= req_growth_start_idx
    if (any(!is.finite(obs$raw_g[in_req]) | obs$raw_g[in_req] <= -100)) {
      stop(
        sprintf(
          "observed_q 'qoq_pct' must be finite and > -100 across %s..%s.",
          q_idx_to_period(req_growth_start_idx), q_idx_to_period(last_obs_idx)
        ),
        call. = FALSE
      )
    }
    valid_row <- (obs$q_idx == prev_fy_fq1_idx & is.na(obs$raw_g)) |
      (is.finite(obs$raw_g) & obs$raw_g > -100)
  }

  # Identify contiguous valid run ending at last_obs_idx
  is_step1 <- c(TRUE, diff(obs$q_idx) == 1L)
  run_id <- cumsum(!is_step1 | !valid_row)
  obs <- obs[run_id == run_id[nrow(obs)] & valid_row, , drop = FALSE]

  min_needed_idx <- if (input_type == "level") prev_fy_fq1_idx else req_growth_start_idx
  if (nrow(obs) == 0L || min(obs$q_idx) > min_needed_idx || max(obs$q_idx) != last_obs_idx) {
    stop(
      sprintf(
        "observed_q must be contiguous with no gaps or missing values from %s through %s.",
        q_idx_to_period(min_needed_idx), q_idx_to_period(last_obs_idx)
      ),
      call. = FALSE
    )
  }

  k_obs <- as.integer(last_obs_idx - prev_fy_fq4_idx)

  if (input_type == "level") {
    obs <- obs |>
      dplyr::mutate(
        qoq_pct     = 100 * (value / dplyr::lag(value, 1L) - 1),
        r_log       = 100 * log(value / dplyr::lag(value, 1L)),
        level_index = value
      )
  } else {
    obs <- obs |>
      dplyr::mutate(
        qoq_pct = if (isTRUE(annualized)) {
          100 * ((1 + raw_g / 100)^(1 / 4) - 1)
        } else {
          raw_g
        },
        r_log   = 100 * log(1 + qoq_pct / 100)
      ) |>
      dplyr::select(-raw_g)

    if (!(prev_fy_fq1_idx %in% obs$q_idx)) {
      obs <- dplyr::bind_rows(
        tibble::tibble(
          year    = as.integer((prev_fy_fq1_idx - 1L) %/% 4L),
          quarter = as.integer((prev_fy_fq1_idx - 1L) %% 4L + 1L),
          q_idx   = prev_fy_fq1_idx,
          qoq_pct = NA_real_,
          r_log   = NA_real_
        ),
        obs
      ) |>
        dplyr::arrange(q_idx)
    }

    base_pos <- which(obs$q_idx == prev_fy_fq1_idx)[[1L]]
    lvl <- numeric(nrow(obs))
    lvl[base_pos] <- 100
    if (base_pos < nrow(obs)) {
      for (i in seq.int(base_pos + 1L, nrow(obs))) {
        lvl[i] <- if (is.na(obs$r_log[[i]])) NA_real_ else lvl[i - 1L] * exp(obs$r_log[[i]] / 100)
      }
    }
    if (base_pos > 1L) {
      for (i in seq.int(base_pos - 1L, 1L, by = -1L)) {
        lvl[i] <- if (is.na(obs$r_log[[i + 1L]])) NA_real_ else lvl[i + 1L] / exp(obs$r_log[[i + 1L]] / 100)
      }
    }
    obs$level_index <- lvl
  }

  req_idx_seq <- seq.int(req_growth_start_idx, last_obs_idx)
  if (any(!(req_idx_seq %in% obs$q_idx[is.finite(obs$r_log)]))) {
    stop(
      sprintf(
        "observed_q lacks valid growth rates across %s..%s.",
        q_idx_to_period(req_growth_start_idx), q_idx_to_period(last_obs_idx)
      ),
      call. = FALSE
    )
  }

  seas_chk <- check_residual_seasonality(obs$r_log, obs$quarter)
  if (isTRUE(warn_seasonality) && isTRUE(seas_chk$is_seasonal)) {
    warning(
      sprintf(
        paste0(
          "observed_q exhibits strong residual seasonality (lag-4 ACF = %.2f, seasonal R^2 = %.2f). ",
          "Seasonally adjust quarterly series prior to disaggregation to avoid distorting carryover and forecast smoothing."
        ),
        seas_chk$acf4, seas_chk$seasonal_r2
      ),
      call. = FALSE
    )
  }

  r_hist_valid <- obs$r_log[is.finite(obs$r_log)]

  list(
    obs_tbl      = obs |> dplyr::select(year, quarter, q_idx, qoq_pct, r_log, level_index),
    k_obs        = k_obs,
    r_obs        = obs$r_log[match(req_idx_seq, obs$q_idx)],
    r_hist_valid = r_hist_valid,
    r_last       = obs$r_log[obs$q_idx == last_obs_idx][[1L]],
    r_carry_3q   = obs$r_log[match(seq.int(req_growth_start_idx, prev_fy_fq4_idx), obs$q_idx)],
    last_obs_idx = last_obs_idx,
    input_type   = input_type,
    seasonality  = seas_chk
  )
}


#' Filter historical log-growth rates for a noise-damped boundary anchor
#'
#' Runs a 1D diffuse-initialized local-level Kalman filter over observed
#' log-growth history `r_hist` with observation-to-state variance ratio
#' `eta_anchor`. At `eta_anchor = 0` (`tau = 0`), returns `r_last` exactly
#' (classic Cholette 1984 boundary continuity). At `eta_anchor > 0`, damps
#' isolated last-quarter blips before anchoring `r_{f,1}`.
compute_filtered_anchor <- function(r_hist, tau = 0, filter_anchor = TRUE, filter_scale = 4.0) {
  r_hist <- r_hist[is.finite(r_hist)]
  n <- length(r_hist)
  if (n == 0L) {
    return(list(r_anchor = 0, pred_var_ratio = 1.0))
  }
  r_last <- r_hist[[n]]
  eta <- if (isTRUE(filter_anchor)) as.numeric(filter_scale) * as.numeric(tau) else 0

  if (eta <= 0 || n == 1L) {
    return(list(r_anchor = r_last, pred_var_ratio = 1.0 + eta))
  }

  est <- r_hist[[1L]]
  p_var <- eta
  for (i in 2:n) {
    p_pred <- p_var + 1.0
    K <- p_pred / (p_pred + eta)
    est <- (1.0 - K) * est + K * r_hist[[i]]
    p_var <- (1.0 - K) * p_pred
  }

  list(r_anchor = est, pred_var_ratio = p_var + 1.0)
}


# ==============================================================================
# 3. UNIFIED DUAL-REGULARIZED SADDLE-POINT KKT & EXACT GAUSS-NEWTON SQP SOLVER
# ==============================================================================

#' Build smoothness penalty matrix P and boundary vector p0
#'
#' `P = D1' D1 + anchor_weight * e_1 e_1' + lambda_d2 * D2' D2`
#' `p0 = anchor_weight * r_anchor * e_1`
build_smoothness_penalty <- function(n_f, r_anchor = 0, anchor_weight = 0.35, lambda_d2 = 1.0) {
  P <- matrix(0, nrow = n_f, ncol = n_f)
  p0 <- numeric(n_f)

  if (n_f >= 2L) {
    D1 <- diff(diag(n_f), differences = 1L)
    P <- P + crossprod(D1)
  }
  if (anchor_weight > 0) {
    P[1L, 1L] <- P[1L, 1L] + anchor_weight
    p0[1L] <- p0[1L] + anchor_weight * r_anchor
  }
  if (lambda_d2 > 0 && n_f >= 3L) {
    D2 <- diff(diag(n_f), differences = 2L)
    P <- P + lambda_d2 * crossprod(D2)
  }

  list(P = P, p0 = p0)
}


#' Build annual tracking noise covariance matrix Sigma_rho
#'
#' By default (`full_covariance = TRUE`, `k_pub = NULL`), constructs the full
#' symmetric positive semi-definite matrix `tau * W_obs W_obs' + diag(rho_floor)`,
#' preserving cross-year error covariance when Year 1 and Year 2 share observed
#' quarters (`k >= 2`). If optional `k_pub` (`0..3`) is supplied, quarters
#' already published at forecast time receive relative variance weight
#' `pre_pub_var_weight` while post-publication quarters receive weight `1.0`.
build_annual_noise_covariance <- function(
  W_obs,
  tau                = 0.05,
  full_covariance    = TRUE,
  rho_floor          = 0,
  k_pub              = NULL,
  pre_pub_var_weight = 0.15
) {
  n_h <- nrow(W_obs)
  n_obs <- ncol(W_obs)

  q_var_weights <- rep(1.0, n_obs)
  if (!is.null(k_pub)) {
    n_known <- min(n_obs, 3L + as.integer(k_pub))
    if (n_known >= 1L) {
      q_var_weights[seq_len(n_known)] <- as.numeric(pre_pub_var_weight)
    }
  }

  W_scaled <- sweep(W_obs, 2L, sqrt(q_var_weights), `*`)
  Sigma_obs <- if (isTRUE(full_covariance)) {
    as.numeric(tau) * tcrossprod(W_scaled)
  } else {
    diag(as.numeric(tau) * as.numeric(rowSums(W_scaled^2)), nrow = n_h, ncol = n_h)
  }

  if (rho_floor > 0) {
    Sigma_obs <- Sigma_obs + diag(as.numeric(rho_floor), nrow = n_h, ncol = n_h)
  }

  0.5 * (Sigma_obs + t(Sigma_obs))
}


#' Solve a single unified dual-regularized saddle-point KKT linear system
#'
#' Solves `[P, J_f'; J_f, -Sigma_rho] [r_f; mu] = [p0; g_rhs]` with symmetric
#' diagonal equilibration, simultaneously extracting `r_f`, dual shadow prices
#' `mu`, and exact effective degrees of freedom `tr(J_f M_12)` in one solve.
solve_unified_kkt_linear <- function(P, p0, J_f, g_rhs, Sigma_rho) {
  n_f <- ncol(J_f)
  n_h <- nrow(J_f)

  KKT <- rbind(
    cbind(P, t(J_f)),
    cbind(J_f, -Sigma_rho)
  )

  d_scale <- c(
    1 / sqrt(pmax(diag(P), 1)),
    1 / sqrt(1 + pmax(diag(Sigma_rho), 0))
  )
  KKT_eq <- sweep(d_scale * KKT, 2L, d_scale, `*`)

  dual_ident <- rbind(
    matrix(0, nrow = n_f, ncol = n_h),
    diag(d_scale[(n_f + 1L):(n_f + n_h)], nrow = n_h, ncol = n_h)
  )
  B_mat <- cbind(d_scale * c(p0, g_rhs), dual_ident)

  sol_eq <- solve(KKT_eq, B_mat)
  sol <- d_scale * sol_eq

  r_f <- as.numeric(sol[seq_len(n_f), 1L])
  mu  <- as.numeric(sol[(n_f + 1L):(n_f + n_h), 1L])
  M12 <- sol[seq_len(n_f), 2:(n_h + 1L), drop = FALSE]
  hat_mat <- J_f %*% M12

  list(
    r_f          = r_f,
    mu           = mu,
    hat_matrix   = hat_mat,
    effective_df = sum(diag(hat_mat))
  )
}


#' Solve linear or exact nonlinear arithmetic level-sum tau-KKT disaggregation
solve_tau_kkt <- function(
  r_obs,
  R_target,
  r_anchor,
  Sigma_rho,
  anchor_weight = 0.35,
  lambda_d2     = 1.0,
  exact_annual  = TRUE,
  max_sqp_iter  = 10L,
  sqp_tol       = 1e-11
) {
  n_h <- length(R_target)
  n_obs <- length(r_obs)
  W_mm <- build_mariano_murasawa_weights(n_h)
  W_obs <- W_mm[, seq_len(n_obs), drop = FALSE]
  W_f   <- W_mm[, seq.int(n_obs + 1L, ncol(W_mm)), drop = FALSE]
  n_f   <- ncol(W_f)

  pen <- build_smoothness_penalty(
    n_f           = n_f,
    r_anchor      = r_anchor,
    anchor_weight = anchor_weight,
    lambda_d2     = lambda_d2
  )

  # Step 0: Closed-form Mariano-Murasawa linear KKT solve
  R_tilde_mm <- R_target - as.numeric(W_obs %*% r_obs)
  lin_sol <- solve_unified_kkt_linear(pen$P, pen$p0, W_f, R_tilde_mm, Sigma_rho)

  if (!isTRUE(exact_annual)) {
    return(list(
      r_f            = lin_sol$r_f,
      mu             = lin_sol$mu,
      hat_matrix     = lin_sol$hat_matrix,
      effective_df   = lin_sol$effective_df,
      sqp_iterations = 0L,
      sqp_converged  = TRUE
    ))
  }

  # Steps 1..max_sqp_iter: Damped Gauss-Newton SQP on exact 4-quarter level sums
  r_f <- lin_sol$r_f
  mu  <- lin_sol$mu
  hat_mat <- lin_sol$hat_matrix
  eff_df  <- lin_sol$effective_df
  converged <- FALSE
  iter_used <- 0L

  kkt_residual_norm <- function(rf_cand, mu_cand) {
    ex_c <- eval_exact_annual_log_growth(r_obs, rf_cand, n_h)
    if (!ex_c$valid) return(Inf)
    stat_res <- as.numeric(pen$P %*% rf_cand) - pen$p0 + as.numeric(t(ex_c$J_f) %*% mu_cand)
    feas_res <- ex_c$R_true - as.numeric(Sigma_rho %*% mu_cand) - R_target
    max(abs(c(stat_res, feas_res)))
  }

  curr_res <- kkt_residual_norm(r_f, mu)
  if (curr_res < sqp_tol) {
    return(list(
      r_f            = r_f,
      mu             = mu,
      hat_matrix     = hat_mat,
      effective_df   = eff_df,
      sqp_iterations = 0L,
      sqp_converged  = TRUE
    ))
  }

  for (it in seq_len(as.integer(max_sqp_iter))) {
    iter_used <- it
    ex <- eval_exact_annual_log_growth(r_obs, r_f, n_h)
    if (!ex$valid) break

    g_rhs <- R_target - ex$R_true + as.numeric(ex$J_f %*% r_f)
    cand <- solve_unified_kkt_linear(pen$P, pen$p0, ex$J_f, g_rhs, Sigma_rho)

    dr <- cand$r_f - r_f
    dmu <- cand$mu - mu

    # Backtracking guard ensures global stability even on extreme growth swings
    alpha <- 1.0
    accepted <- FALSE
    for (bt in 0:8) {
      rf_try <- r_f + alpha * dr
      mu_try <- mu + alpha * dmu
      try_res <- kkt_residual_norm(rf_try, mu_try)
      if (is.finite(try_res) && (try_res <= curr_res * (1 + 1e-6) || try_res < sqp_tol)) {
        r_f <- rf_try
        mu  <- mu_try
        curr_res <- try_res
        hat_mat <- cand$hat_matrix
        eff_df  <- cand$effective_df
        accepted <- TRUE
        break
      }
      alpha <- 0.5 * alpha
    }

    if (!accepted) break
    if (curr_res < sqp_tol || (alpha == 1.0 && max(abs(dr)) < sqp_tol)) {
      ex_fin <- eval_exact_annual_log_growth(r_obs, r_f, n_h)
      if (ex_fin$valid) {
        g_rhs_fin <- R_target - ex_fin$R_true + as.numeric(ex_fin$J_f %*% r_f)
        fin <- solve_unified_kkt_linear(pen$P, pen$p0, ex_fin$J_f, g_rhs_fin, Sigma_rho)
        hat_mat <- fin$hat_matrix
        eff_df  <- fin$effective_df
      }
      converged <- TRUE
      break
    }
  }

  list(
    r_f            = r_f,
    mu             = mu,
    hat_matrix     = hat_mat,
    effective_df   = eff_df,
    sqp_iterations = iter_used,
    sqp_converged  = converged || (curr_res < 1e-8)
  )
}


#' Compound forecast log-growth rates forward and reconcile against annual targets
reconcile_annual_growth <- function(
  obs_tbl,
  r_f,
  annual_forecasts,
  W_obs,
  W_f,
  r_obs,
  fy_start_quarter = 1L,
  fy_label_by      = c("end", "start")
) {
  fy <- validate_fy_args(fy_start_quarter, fy_label_by)
  n_f <- length(r_f)
  last_obs_idx <- max(obs_tbl$q_idx)
  f_idx_seq <- seq.int(last_obs_idx + 1L, last_obs_idx + n_f)
  f_years <- (f_idx_seq - 1L) %/% 4L
  f_qtrs  <- (f_idx_seq - 1L) %% 4L + 1L

  last_lvl <- obs_tbl$level_index[obs_tbl$q_idx == last_obs_idx][[1L]]
  f_lvl <- last_lvl * exp(cumsum(r_f) / 100)

  full_tbl <- dplyr::bind_rows(
    obs_tbl |>
      dplyr::transmute(
        year        = year,
        quarter     = quarter,
        status      = "observed",
        r_log       = r_log,
        qoq_pct     = qoq_pct,
        level_index = level_index
      ),
    tibble::tibble(
      year        = as.integer(f_years),
      quarter     = as.integer(f_qtrs),
      status      = "forecast",
      r_log       = r_f,
      qoq_pct     = 100 * (exp(r_f / 100) - 1),
      level_index = f_lvl
    )
  ) |>
    dplyr::arrange(year, quarter)

  fy_map <- cal_to_fiscal(full_tbl$year, full_tbl$quarter, fy$fy_start_quarter, fy$fy_label_by)
  full_tbl <- full_tbl |>
    dplyr::mutate(
      period         = sprintf("%d-Q%d", year, quarter),
      date           = as.Date(sprintf("%04d-%02d-01", year, (quarter - 1L) * 3L + 1L)),
      fiscal_year    = fy_map$fiscal_year,
      fiscal_quarter = fy_map$fiscal_quarter,
      fy_period      = if (fy$fy_start_quarter == 1L) {
        period
      } else {
        sprintf("%s Q%d", format_fy_label(fiscal_year, fy$fy_start_quarter, fy$fy_label_by), fiscal_quarter)
      },
      qoq_saar_pct   = 100 * ((1 + qoq_pct / 100)^4 - 1),
      yoy_pct        = 100 * (level_index / dplyr::lag(level_index, 4L) - 1)
    )

  ann_lvls <- full_tbl |>
    dplyr::group_by(fiscal_year) |>
    dplyr::summarise(n_q = dplyr::n(), ann_sum = sum(level_index), .groups = "drop") |>
    dplyr::filter(n_q == 4L) |>
    dplyr::arrange(fiscal_year)

  R_mm_approx <- as.numeric(W_obs %*% r_obs + W_f %*% r_f)

  annual_check <- annual_forecasts |>
    dplyr::arrange(year) |>
    dplyr::mutate(mm_approx_ann_pct = 100 * (exp(R_mm_approx / 100) - 1)) |>
    dplyr::left_join(ann_lvls |> dplyr::select(fiscal_year, curr_sum = ann_sum), by = c("year" = "fiscal_year")) |>
    dplyr::left_join(ann_lvls |> dplyr::transmute(year = fiscal_year + 1L, prev_sum = ann_sum), by = "year") |>
    dplyr::transmute(
      year              = as.integer(year),
      fy_label          = format_fy_label(year, fy$fy_start_quarter, fy$fy_label_by),
      target_ann_pct    = as.numeric(ann_growth_pct),
      true_ann_pct      = 100 * (curr_sum / prev_sum - 1),
      mm_approx_ann_pct = mm_approx_ann_pct,
      mm_wedge_pp       = true_ann_pct - mm_approx_ann_pct,
      total_error_pp    = true_ann_pct - target_ann_pct
    )

  list(quarterly = full_tbl, annual_check = annual_check)
}


# ==============================================================================
# 4. PRIMARY USER-FACING DISAGGREGATION FUNCTION
# ==============================================================================

#' Disaggregate annual GDP growth forecasts to quarterly frequency (tau-KKT)
#'
#' @param observed_q Data frame/tibble with `year`, `quarter`, and either
#'   `value` (strictly positive quarterly levels) or `qoq_pct` (quarterly
#'   growth % > -100). Must be contiguous across at least
#'   `(min(annual_forecasts$year) - 1)FQ1` through the last observed quarter
#'   (`k in 0:3` quarters of the first forecast year).
#' @param annual_forecasts Data frame/tibble with consecutive integer `year`
#'   and numeric `ann_growth_pct` (% annual-average growth targets > -100).
#' @param tau Single finite non-negative observed-quarter noise-to-signal
#'   variance ratio `sigma_e^2 / sigma_{Delta q}^2`, or `"auto"` to calibrate
#'   directly from `observed_q` via `calibrate_disagg_params()`. Defaults to
#'   `0.05` (~85% late-year `k = 3` shock absorption). Set `tau = 0` for exact
#'   annual target matching across all years.
#' @param anchor_weight Non-negative boundary link weight on
#'   `(r_{f,1} - r_anchor)^2`, or `"auto"` to calibrate from historical
#'   quarterly persistence via `calibrate_disagg_params()`. Defaults to `0.35`.
#' @param lambda_d2 Non-negative second-difference curvature penalty weight
#'   relative to unit first-difference tension. Defaults to `1.0` (preventing
#'   terminal-year Q4 flattening on trending forecasts).
#' @param filter_anchor Logical; if `TRUE` (default), filters historical
#'   log-growth rates via a 1D local-level Kalman filter (`eta = 4 * tau`) to
#'   obtain `r_anchor`, damping isolated single-quarter blips when `tau > 0`
#'   while reducing to raw `r_last` at `tau = 0`.
#' @param exact_annual Logical; if `TRUE` (default), refines the initial
#'   Mariano-Murasawa solution via 2-4 Gauss-Newton SQP steps on exact
#'   4-quarter arithmetic level sums, eliminating AM-GM linearization bias.
#' @param full_covariance Logical; if `TRUE` (default), uses the full cross-year
#'   covariance `tau * W_obs W_obs'` rather than only its diagonal.
#' @param rho_floor Non-negative diagonal variance-ratio floor added to all
#'   forecast years (e.g., to allow minor outer-year rounding or SA-vs-NSA
#'   slack). Defaults to `0` (exact outer constraints on Year 3+).
#' @param k_pub Optional integer in `0:3` indicating how many quarters of Year 1
#'   were already published when `annual_forecasts` was produced. Defaults to
#'   `NULL` (no vintage tracking required).
#' @param input_type `"auto"` (default), `"level"`, or `"growth"`.
#' @param annualized Logical; if `TRUE` and input is growth rates, interprets
#'   `qoq_pct` as annualized SAAR %.
#' @param fy_start_quarter Calendar quarter in `1:4` starting each financial
#'   year (`1 = Jan-Dec` default, `2 = Apr-Mar`, `3 = Jul-Jun`, `4 = Oct-Sep`).
#' @param fy_label_by Labeling convention for `annual_forecasts$year`: `"end"`
#'   (default) or `"start"`. Ignored when `fy_start_quarter == 1L`.
#' @param warn_seasonality Logical; if `TRUE` (default), warns when `observed_q`
#'   exhibits strong residual seasonality suggesting non-seasonally adjusted data.
#' @return A named list with elements `quarterly`, `annual_check`, and
#'   `diagnostics`.
disaggregate_growth_tau_kkt <- function(
  observed_q,
  annual_forecasts,
  tau              = 0.05,
  anchor_weight    = 0.35,
  lambda_d2        = 1.0,
  filter_anchor    = TRUE,
  exact_annual     = TRUE,
  full_covariance  = TRUE,
  rho_floor        = 0,
  k_pub            = NULL,
  input_type       = c("auto", "level", "growth"),
  annualized       = FALSE,
  fy_start_quarter = 1L,
  fy_label_by      = c("end", "start"),
  warn_seasonality = TRUE
) {
  input_type <- match.arg(input_type)
  fy <- validate_fy_args(fy_start_quarter, fy_label_by)

  auto_tau <- identical(tau, "auto")
  auto_w0  <- identical(anchor_weight, "auto")

  if (!auto_tau && (!is.numeric(tau) || length(tau) != 1L || !is.finite(tau) || tau < 0)) {
    stop("tau must be a single finite non-negative number or 'auto'.", call. = FALSE)
  }
  if (!auto_w0 && (!is.numeric(anchor_weight) || length(anchor_weight) != 1L || !is.finite(anchor_weight) || anchor_weight < 0)) {
    stop("anchor_weight must be a single finite non-negative number or 'auto'.", call. = FALSE)
  }
  for (nm in c("lambda_d2", "rho_floor")) {
    val <- get(nm)
    if (!is.numeric(val) || length(val) != 1L || !is.finite(val) || val < 0) {
      stop(sprintf("%s must be a single finite non-negative number.", nm), call. = FALSE)
    }
  }
  for (nm in c("filter_anchor", "exact_annual", "full_covariance", "annualized", "warn_seasonality")) {
    val <- get(nm)
    if (!is.logical(val) || length(val) != 1L || is.na(val)) {
      stop(sprintf("%s must be a single non-NA logical value.", nm), call. = FALSE)
    }
  }
  if (!is.null(k_pub)) {
    if (!is.numeric(k_pub) || length(k_pub) != 1L || !is.finite(k_pub) ||
        k_pub != floor(k_pub) || !(as.integer(k_pub) %in% 0:3)) {
      stop("k_pub must be NULL or a single integer in 0:3.", call. = FALSE)
    }
    k_pub <- as.integer(k_pub)
  }

  if (!all(c("year", "ann_growth_pct") %in% names(annual_forecasts))) {
    stop("annual_forecasts must contain 'year' and 'ann_growth_pct' columns.", call. = FALSE)
  }

  annual_forecasts <- annual_forecasts |>
    dplyr::mutate(year = as.integer(year), ann_growth_pct = as.numeric(ann_growth_pct)) |>
    dplyr::arrange(year)

  if (nrow(annual_forecasts) < 1L ||
      any(is.na(annual_forecasts$year)) ||
      any(!is.finite(annual_forecasts$ann_growth_pct)) ||
      any(annual_forecasts$ann_growth_pct <= -100)) {
    stop("annual_forecasts must contain at least 1 finite row with ann_growth_pct > -100.", call. = FALSE)
  }
  if (nrow(annual_forecasts) >= 2L && any(diff(annual_forecasts$year) != 1L)) {
    stop("annual_forecasts years must be consecutive integers.", call. = FALSE)
  }

  first_fy <- min(annual_forecasts$year)
  n_h <- nrow(annual_forecasts)

  if (auto_tau || auto_w0) {
    auto_cal <- calibrate_disagg_params(
      quarterly_history = observed_q,
      economy_col       = NULL,
      lambda_d2         = lambda_d2,
      input_type        = input_type,
      annualized        = annualized
    )
    if (auto_tau) tau <- auto_cal$tau[[1L]]
    if (auto_w0)  anchor_weight <- auto_cal$anchor_weight[[1L]]
  }

  if (n_h == 1L && tau > 0 && anchor_weight == 0) {
    warning(
      paste0(
        "Single-year forecast (H = 1) with anchor_weight = 0 leaves the constant growth vector ",
        "unpenalized, making tau mathematically inert (effective_df = 1). Set anchor_weight > 0 ",
        "(e.g., default 0.35) to regularize H = 1 forecasts."
      ),
      call. = FALSE
    )
  }

  obs_std <- standardize_observed_quarterly(
    observed_q          = observed_q,
    first_forecast_year = first_fy,
    input_type          = input_type,
    annualized          = annualized,
    fy_start_quarter    = fy$fy_start_quarter,
    fy_label_by         = fy$fy_label_by,
    warn_seasonality    = warn_seasonality
  )

  W_full <- build_mariano_murasawa_weights(n_h)
  n_obs_mm <- 3L + obs_std$k_obs
  W_obs <- W_full[, seq_len(n_obs_mm), drop = FALSE]
  W_f   <- W_full[, seq.int(n_obs_mm + 1L, ncol(W_full)), drop = FALSE]

  Sigma_rho <- build_annual_noise_covariance(
    W_obs           = W_obs,
    tau             = tau,
    full_covariance = full_covariance,
    rho_floor       = rho_floor,
    k_pub           = k_pub
  )
  rho_vec <- as.numeric(diag(Sigma_rho))
  obs_weight_energy <- as.numeric(rowSums(W_obs^2))

  anc <- compute_filtered_anchor(
    r_hist        = obs_std$r_hist_valid,
    tau           = tau,
    filter_anchor = filter_anchor
  )

  R_target <- 100 * log(1 + annual_forecasts$ann_growth_pct / 100)

  sol <- solve_tau_kkt(
    r_obs         = obs_std$r_obs,
    R_target      = R_target,
    r_anchor      = anc$r_anchor,
    Sigma_rho     = Sigma_rho,
    anchor_weight = anchor_weight,
    lambda_d2     = lambda_d2,
    exact_annual  = exact_annual
  )

  recon <- reconcile_annual_growth(
    obs_tbl          = obs_std$obs_tbl,
    r_f              = sol$r_f,
    annual_forecasts = annual_forecasts,
    W_obs            = W_obs,
    W_f              = W_f,
    r_obs            = obs_std$r_obs,
    fy_start_quarter = fy$fy_start_quarter,
    fy_label_by      = fy$fy_label_by
  )

  last_obs_qoq <- 100 * (exp(obs_std$r_last / 100) - 1)
  anchor_qoq   <- 100 * (exp(anc$r_anchor / 100) - 1)
  f_qoq <- recon$quarterly |>
    dplyr::filter(status == "forecast") |>
    dplyr::pull(qoq_pct)

  full_deltas     <- diff(c(last_obs_qoq, f_qoq))
  interior_deltas <- if (length(f_qoq) >= 2L) diff(f_qoq) else numeric()
  carryover_y1_pct <- 100 * (exp(sum(c(0.25, 0.50, 0.75) * obs_std$r_carry_3q) / 100) - 1)

  quarterly_out <- recon$quarterly |>
    dplyr::select(
      year, quarter, period, date, fiscal_year, fiscal_quarter, fy_period,
      status, qoq_pct, qoq_saar_pct, yoy_pct, level_index
    )

  diagnostics <- list(
    method                    = "tau_kkt_sqp",
    tau                       = as.numeric(tau),
    rho                       = rho_vec,
    Sigma_rho                 = Sigma_rho,
    obs_weight_energy         = obs_weight_energy,
    exact_years               = (rho_vec == 0),
    effective_df              = sol$effective_df,
    anchor_weight             = as.numeric(anchor_weight),
    lambda_d2                 = as.numeric(lambda_d2),
    filter_anchor             = isTRUE(filter_anchor),
    anchor_qoq_pct            = anchor_qoq,
    exact_annual              = isTRUE(exact_annual),
    full_covariance           = isTRUE(full_covariance),
    rho_floor                 = as.numeric(rho_floor),
    k_pub                     = k_pub,
    sqp_iterations            = sol$sqp_iterations,
    sqp_converged             = sol$sqp_converged,
    input_type                = obs_std$input_type,
    fy_start_quarter          = fy$fy_start_quarter,
    fy_label_by               = fy$fy_label_by,
    k_observed                = obs_std$k_obs,
    n_forecast_quarters       = ncol(W_f),
    n_forecast_years          = n_h,
    carryover_y1_pct          = carryover_y1_pct,
    sd_delta_qoq              = if (length(full_deltas) >= 2L) stats::sd(full_deltas) else abs(full_deltas),
    sd_delta_qoq_interior     = if (length(interior_deltas) >= 2L) stats::sd(interior_deltas) else if (length(interior_deltas) == 1L) abs(interior_deltas) else 0,
    max_abs_delta_qoq         = max(abs(full_deltas)),
    max_abs_delta_qoq_interior = if (length(interior_deltas) >= 1L) max(abs(interior_deltas)) else 0,
    first_jump_pp             = abs(f_qoq[[1L]] - last_obs_qoq),
    max_abs_total_err_pp      = max(abs(recon$annual_check$total_error_pp)),
    max_abs_mm_wedge_pp       = max(abs(recon$annual_check$mm_wedge_pp))
  )

  list(
    quarterly    = quarterly_out,
    annual_check = recon$annual_check,
    diagnostics  = diagnostics
  )
}


# ==============================================================================
# 5. VINTAGE-FREE CALIBRATION & DIAGNOSTIC HELPERS
# ==============================================================================

#' Sweep tau across a grid to inspect the full-path smoothness vs. tracking L-curve
sweep_tau_tradeoff <- function(
  observed_q,
  annual_forecasts,
  tau_grid         = c(0, 10^seq(-3, 0.5, length.out = 30L)),
  anchor_weight    = 0.35,
  lambda_d2        = 1.0,
  filter_anchor    = TRUE,
  exact_annual     = TRUE,
  full_covariance  = TRUE,
  rho_floor        = 0,
  k_pub            = NULL,
  input_type       = c("auto", "level", "growth"),
  annualized       = FALSE,
  fy_start_quarter = 1L,
  fy_label_by      = c("end", "start")
) {
  input_type <- match.arg(input_type)
  fy <- validate_fy_args(fy_start_quarter, fy_label_by)
  if (!is.numeric(tau_grid) || length(tau_grid) < 1L || any(!is.finite(tau_grid)) || any(tau_grid < 0)) {
    stop("tau_grid must be a non-empty numeric vector of finite non-negative values.", call. = FALSE)
  }

  purrr::map_dfr(tau_grid, function(t_val) {
    fit <- disaggregate_growth_tau_kkt(
      observed_q       = observed_q,
      annual_forecasts = annual_forecasts,
      tau              = t_val,
      anchor_weight    = anchor_weight,
      lambda_d2        = lambda_d2,
      filter_anchor    = filter_anchor,
      exact_annual     = exact_annual,
      full_covariance  = full_covariance,
      rho_floor        = rho_floor,
      k_pub            = k_pub,
      input_type       = input_type,
      annualized       = annualized,
      fy_start_quarter = fy$fy_start_quarter,
      fy_label_by      = fy$fy_label_by,
      warn_seasonality = FALSE
    )
    ac <- fit$annual_check
    d  <- fit$diagnostics
    tibble::tibble(
      tau                   = as.numeric(t_val),
      rho_y1                = d$rho[[1L]],
      rho_y2                = if (length(d$rho) >= 2L) d$rho[[2L]] else NA_real_,
      effective_df          = d$effective_df,
      sd_delta_qoq          = d$sd_delta_qoq,
      sd_delta_qoq_interior = d$sd_delta_qoq_interior,
      max_abs_delta_qoq     = d$max_abs_delta_qoq,
      first_jump_pp         = d$first_jump_pp,
      y1_error_pp           = ac$total_error_pp[[1L]],
      max_outer_error_pp    = if (nrow(ac) >= 2L) max(abs(ac$total_error_pp[-1L])) else 0,
      max_abs_total_err_pp  = d$max_abs_total_err_pp
    )
  })
}


#' Deterministically calibrate tau by target late-year shock absorption or Q4 leverage
#'
#' Solves for the structural `tau` at which the KKT hat matrix absorbs a chosen
#' fraction `target_absorption` in `(0, 1)` of a pure Year-1 late-year target
#' discrepancy (default `target_absorption = 0.85` at `k = 3`, corresponding to
#' cutting the `4.0x` exact `FQ4` whipsaw multiplier down to `0.6x`). Because
#' this calibration depends strictly on the linear operator geometry rather
#' than a single empirical forecast residual, it is strictly monotone, requires
#' zero vintage history, and never fails when actuals align with forecasts.
calibrate_tau_by_shock_absorption <- function(
  target_absorption = 0.85,
  n_years           = 3L,
  k_ref             = 3L,
  anchor_weight     = 0.35,
  lambda_d2         = 1.0,
  full_covariance   = TRUE,
  interval          = c(1e-6, 100)
) {
  if (!is.numeric(target_absorption) || length(target_absorption) != 1L ||
      !is.finite(target_absorption) || target_absorption <= 0 || target_absorption >= 1) {
    stop("target_absorption must be a single number strictly in (0, 1).", call. = FALSE)
  }
  n_years <- as.integer(n_years)
  k_ref   <- as.integer(k_ref)
  if (is.na(n_years) || n_years < 1L) stop("n_years must be >= 1.", call. = FALSE)
  if (is.na(k_ref) || !(k_ref %in% 0:3)) stop("k_ref must be in 0:3.", call. = FALSE)
  if (n_years == 1L && anchor_weight <= 0) {
    stop("n_years = 1 requires anchor_weight > 0 for shock absorption > 0.", call. = FALSE)
  }

  W_mm <- build_mariano_murasawa_weights(n_years)
  n_obs <- 3L + k_ref
  W_obs <- W_mm[, seq_len(n_obs), drop = FALSE]
  W_f   <- W_mm[, seq.int(n_obs + 1L, ncol(W_mm)), drop = FALSE]
  n_f   <- ncol(W_f)
  pen   <- build_smoothness_penalty(n_f, r_anchor = 0, anchor_weight = anchor_weight, lambda_d2 = lambda_d2)

  eval_at_tau <- function(t_val) {
    Sig <- build_annual_noise_covariance(W_obs, tau = t_val, full_covariance = full_covariance)
    unit_y1 <- c(1, rep(0, n_years - 1L))
    sol <- solve_unified_kkt_linear(pen$P, pen$p0, W_f, unit_y1, Sig)
    list(
      absorption   = 1 - sol$hat_matrix[1L, 1L],
      fq_first_lev = sol$r_f[[1L]],
      y2_spillover = if (n_years >= 2L) sol$hat_matrix[2L, 1L] else 0,
      effective_df = sol$effective_df
    )
  }

  f_root <- function(t_val) eval_at_tau(t_val)$absorption - target_absorption
  rt <- stats::uniroot(f_root, interval = interval, extendInt = "upX", tol = 1e-8)$root
  info <- eval_at_tau(rt)

  list(
    tau               = rt,
    target_absorption = target_absorption,
    achieved_abs      = info$absorption,
    first_fq_leverage = info$fq_first_lev,
    y2_spillover      = info$y2_spillover,
    effective_df      = info$effective_df,
    n_years           = n_years,
    k_ref             = k_ref,
    anchor_weight     = anchor_weight,
    lambda_d2         = lambda_d2
  )
}


#' Estimate cyclical irregular-to-signal variance ratio via 1D Kalman profile MLE
#'
#' Decomposes observed quarterly log-growth `r_t = mu + x_t + e_t` into a
#' persistent multi-quarter business-cycle component `x_t = phi * x_{t-1} + u_t`
#' (`phi in [0.65, 0.98]`, half-life >= 1.6 quarters) and sub-annual irregular
#' noise `e_t ~ (0, sigma_irreg^2)`. Returns `eta = Var(e_t) / Var(Delta x_t)`
#' on the true squared variance scale. Excluded crisis quarters (e.g.,
#' `2020-2021`) are masked as `NA` inside the exact Kalman innovations
#' likelihood so no adjacent fiscal years are lost.
estimate_local_level_kalman <- function(
  r_vec,
  is_excluded = rep(FALSE, length(r_vec)),
  huber_mult  = 3.5
) {
  y <- as.numeric(r_vec)
  y[is_excluded] <- NA_real_

  y_fin <- y[is.finite(y)]
  if (length(y_fin) < 10L) {
    return(list(eta = NA_real_, phi_cycle = NA_real_, sigma_dq = NA_real_, sigma_irreg = NA_real_, n_innov = length(y_fin)))
  }

  med_y <- stats::median(y_fin)
  mad_y <- stats::mad(y_fin, constant = 1.4826)
  if (is.finite(mad_y) && mad_y > 0) {
    cap <- huber_mult * mad_y
    y <- pmin(pmax(y, med_y - cap), med_y + cap)
  }
  y <- y - med_y

  first_obs <- which(is.finite(y))[[1L]]
  y_sub <- y[first_obs:length(y)]

  run_kf <- function(phi, q_rat) {
    m <- 0.0
    p <- 1.0 / (1.0 - phi^2)
    v_norm_sq <- numeric(0)
    f_vec <- numeric(0)

    for (t in seq_along(y_sub)) {
      p_pred <- (phi^2) * p + 1.0
      m_pred <- phi * m
      yt <- y_sub[[t]]
      if (is.finite(yt)) {
        f_t <- p_pred + q_rat
        v_t <- yt - m_pred
        K_t <- p_pred / f_t
        m <- m_pred + K_t * v_t
        p <- (1.0 - K_t) * p_pred
        v_norm_sq <- c(v_norm_sq, (v_t^2) / f_t)
        f_vec <- c(f_vec, f_t)
      } else {
        m <- m_pred
        p <- p_pred
      }
    }
    list(v_norm_sq = v_norm_sq, f_vec = f_vec)
  }

  neg_loglik <- function(par) {
    phi <- par[[1L]]
    log_q <- par[[2L]]
    kf <- run_kf(phi, exp(log_q))
    n_eff <- length(kf$v_norm_sq)
    if (n_eff < 4L) return(1e12)
    su2 <- max(mean(kf$v_norm_sq), 1e-12)
    0.5 * (n_eff * log(su2) + sum(log(kf$f_vec))) + 0.15 * (log_q^2)
  }

  # Coarse 2D grid initialization prevents local-optimum trapping before L-BFGS-B
  grid_pts <- expand.grid(
    phi   = c(0.65, 0.75, 0.85, 0.93),
    log_q = seq(-3.0, 3.0, by = 0.75)
  )
  grid_vals <- apply(grid_pts, 1L, neg_loglik)
  start_par <- as.numeric(grid_pts[which.min(grid_vals), ])

  opt <- stats::optim(
    par    = start_par,
    fn     = neg_loglik,
    method = "L-BFGS-B",
    lower  = c(0.65, -3.5),
    upper  = c(0.97,  3.5)
  )
  phi_hat <- opt$par[[1L]]
  q_hat   <- exp(opt$par[[2L]])
  kf_opt  <- run_kf(phi_hat, q_hat)

  sigma_u     <- sqrt(max(mean(kf_opt$v_norm_sq), 0))
  sigma_dq    <- sigma_u * sqrt(2.0 / (1.0 + phi_hat))
  sigma_irreg <- sigma_u * sqrt(q_hat)
  eta_hat     <- q_hat * (1.0 + phi_hat) / 2.0

  list(
    eta         = eta_hat,
    phi_cycle   = phi_hat,
    sigma_dq    = sigma_dq,
    sigma_irreg = sigma_irreg,
    n_innov     = length(kf_opt$v_norm_sq)
  )
}


#' Estimate vintage-free quarterly noise, persistence, and seasonality statistics
#'
#' Computes each economy's structural irregular-to-trend variance ratio
#' `eta_irreg = sigma_irreg^2 / sigma_{Delta q}^2` (on the true squared variance
#' scale), robust Spearman lag-1 persistence `acf1_q`, and lag-4 seasonal ACF
#' from historical quarterly levels or growth rates alone.
estimate_quarterly_noise_stats <- function(
  quarterly_history,
  economy_col   = NULL,
  exclude_years = c(2020L, 2021L),
  min_quarters  = 12L,
  input_type    = c("auto", "level", "growth"),
  annualized    = FALSE,
  acf_method    = c("spearman", "pearson")
) {
  input_type <- match.arg(input_type)
  acf_method <- match.arg(acf_method)

  if (is.null(economy_col) && "country_code" %in% names(quarterly_history)) {
    economy_col <- "country_code"
  }
  if (!is.null(economy_col) && !(economy_col %in% names(quarterly_history))) {
    stop(sprintf("Column '%s' not found in quarterly_history.", economy_col), call. = FALSE)
  }

  compute_one <- function(q_tbl) {
    if (!all(c("year", "quarter") %in% names(q_tbl))) {
      stop("quarterly_history must contain 'year' and 'quarter' columns.", call. = FALSE)
    }
    has_lvl <- "value" %in% names(q_tbl)
    has_gr  <- "qoq_pct" %in% names(q_tbl)
    it <- if (input_type == "auto") {
      if (has_lvl) "level" else if (has_gr) "growth" else stop("quarterly_history needs 'value' or 'qoq_pct'.", call. = FALSE)
    } else {
      input_type
    }

    q_ord <- q_tbl |>
      dplyr::mutate(year = as.integer(year), quarter = as.integer(quarter), q_idx = 4L * year + quarter) |>
      dplyr::arrange(q_idx)
    if (any(duplicated(q_ord$q_idx))) {
      stop("quarterly_history contains duplicate year-quarter rows within an economy.", call. = FALSE)
    }

    if (it == "level") {
      if (!has_lvl) stop("input_type = 'level' requires 'value' column.", call. = FALSE)
      q_proc <- q_ord |>
        dplyr::mutate(
          val_pos   = dplyr::if_else(is.finite(as.numeric(value)) & as.numeric(value) > 0, as.numeric(value), NA_real_),
          is_contig = dplyr::coalesce(q_idx - dplyr::lag(q_idx, 1L) == 1L, FALSE),
          r_q       = dplyr::if_else(is_contig & is.finite(val_pos) & is.finite(dplyr::lag(val_pos, 1L)),
                                     100 * log(val_pos / dplyr::lag(val_pos, 1L)), NA_real_)
        )
    } else {
      if (!has_gr) stop("input_type = 'growth' requires 'qoq_pct' column.", call. = FALSE)
      q_proc <- q_ord |>
        dplyr::mutate(
          raw_g = as.numeric(qoq_pct),
          q_pct = if (isTRUE(annualized)) 100 * ((1 + raw_g / 100)^(1 / 4) - 1) else raw_g,
          r_q   = dplyr::if_else(is.finite(q_pct) & q_pct > -100, 100 * log(1 + q_pct / 100), NA_real_)
        )
    }

    # Expand onto full regular quarterly grid so missing gaps propagate cleanly in Kalman MLE
    full_grid <- tibble::tibble(q_idx = seq.int(min(q_proc$q_idx), max(q_proc$q_idx))) |>
      dplyr::mutate(
        year    = as.integer((q_idx - 1L) %/% 4L),
        quarter = as.integer((q_idx - 1L) %% 4L + 1L)
      ) |>
      dplyr::left_join(q_proc |> dplyr::select(q_idx, r_q), by = "q_idx")

    ex_mask <- if (!is.null(exclude_years) && length(exclude_years) > 0L) {
      full_grid$year %in% as.integer(exclude_years)
    } else {
      rep(FALSE, nrow(full_grid))
    }

    r_clean <- dplyr::if_else(ex_mask, NA_real_, full_grid$r_q)
    n_valid <- sum(is.finite(r_clean))

      kf <- if (n_valid >= as.integer(min_quarters)) {
      estimate_local_level_kalman(full_grid$r_q, is_excluded = ex_mask)
    } else {
      list(eta = NA_real_, phi_cycle = NA_real_, sigma_dq = NA_real_, sigma_irreg = NA_real_, n_innov = n_valid)
    }

    pairs1 <- tibble::tibble(r_curr = r_clean, r_lag1 = dplyr::lag(r_clean, 1L)) |>
      dplyr::filter(is.finite(r_curr), is.finite(r_lag1))
    acf1 <- if (nrow(pairs1) >= as.integer(min_quarters) && stats::sd(pairs1$r_curr) > 0 && stats::sd(pairs1$r_lag1) > 0) {
      as.numeric(stats::cor(pairs1$r_curr, pairs1$r_lag1, method = acf_method))
    } else {
      NA_real_
    }

    seas <- check_residual_seasonality(r_clean, full_grid$quarter)

    tibble::tibble(
      n_q_obs     = as.integer(n_valid),
      phi_cycle   = kf$phi_cycle,
      sigma_dq    = kf$sigma_dq,
      sigma_irreg = kf$sigma_irreg,
      eta_irreg   = kf$eta,
      acf1_q      = acf1,
      acf4_q      = seas$acf4,
      is_seasonal = seas$is_seasonal
    )
  }

  if (is.null(economy_col)) {
    return(compute_one(quarterly_history))
  }

  econs <- unique(quarterly_history[[economy_col]])
  purrr::map_dfr(econs, function(ec) {
    sub <- quarterly_history[quarterly_history[[economy_col]] == ec, , drop = FALSE]
    dplyr::bind_cols(tibble::tibble(!!economy_col := ec), compute_one(sub))
  })
}


#' Recommend disaggregation parameters (`tau`, `anchor_weight`, `lambda_d2`) without vintages
#'
#' Estimates each economy's structural irregular-to-cyclical variance ratio
#' `eta_irreg = sigma_irreg^2 / sigma_{Delta q}^2` and Spearman lag-1
#' persistence `acf1_q` directly from historical quarterly GDP:
#' - By default (`benchmark_economy = NULL`), performs order- and panel-invariant
#'   direct data-driven calibration for every economy:
#'   `tau_i = clamp(mismatch_share * eta_irreg_i, tau_bounds)` (falling back to
#'   `tau_base` from `target_absorption` only when `< min_quarters` observations
#'   exist) and `anchor_weight_i` mapped linearly from `acf1_q` onto `w0_range`.
#' - If `benchmark_economy` is supplied, anchors `tau_base` on the benchmark
#'   economy and scales `tau_i = tau_base * clamp(eta_i / eta_bench, multiplier_bounds)`.
calibrate_disagg_params <- function(
  quarterly_history,
  economy_col       = NULL,
  benchmark_economy = NULL,
  target_absorption = 0.85,
  tau_base          = NULL,
  mismatch_share    = 0.025,
  multiplier_bounds = c(0.25, 4.0),
  tau_bounds        = c(0.01, 0.25),
  w0_range          = c(0.15, 0.65),
  lambda_d2         = 1.0,
  exclude_years     = c(2020L, 2021L),
  min_quarters      = 12L,
  input_type        = c("auto", "level", "growth"),
  annualized        = FALSE
) {
  input_type <- match.arg(input_type)
  if (!is.numeric(w0_range) || length(w0_range) != 2L || any(!is.finite(w0_range)) ||
      w0_range[[1L]] <= 0 || w0_range[[2L]] < w0_range[[1L]] || w0_range[[2L]] > 1.5) {
    stop("w0_range must be c(min, max) with 0 < min <= max <= 1.5.", call. = FALSE)
  }
  if (!is.numeric(multiplier_bounds) || length(multiplier_bounds) != 2L ||
      any(!is.finite(multiplier_bounds)) || multiplier_bounds[[1L]] <= 0 ||
      multiplier_bounds[[1L]] > 1 || multiplier_bounds[[2L]] < 1) {
    stop("multiplier_bounds must be c(min, max) with 0 < min <= 1 <= max.", call. = FALSE)
  }
  if (!is.numeric(tau_bounds) || length(tau_bounds) != 2L ||
      any(!is.finite(tau_bounds)) || tau_bounds[[1L]] <= 0 || tau_bounds[[2L]] < tau_bounds[[1L]]) {
    stop("tau_bounds must be c(min, max) with 0 < min <= max.", call. = FALSE)
  }

  if (is.null(economy_col) && "country_code" %in% names(quarterly_history)) {
    economy_col <- "country_code"
  }

  stats_tbl <- estimate_quarterly_noise_stats(
    quarterly_history = quarterly_history,
    economy_col       = economy_col,
    exclude_years     = exclude_years,
    min_quarters      = min_quarters,
    input_type        = input_type,
    annualized        = annualized
  )

  w0_default <- mean(w0_range)
  w0_rec <- dplyr::if_else(
    is.finite(stats_tbl$acf1_q),
    w0_range[[1L]] + (w0_range[[2L]] - w0_range[[1L]]) * pmin(pmax(stats_tbl$acf1_q, 0), 1),
    w0_default
  )

  if (is.null(tau_base)) {
    tau_base <- calibrate_tau_by_shock_absorption(
      target_absorption = target_absorption,
      n_years           = 3L,
      k_ref             = 3L,
      anchor_weight     = stats::median(w0_rec, na.rm = TRUE),
      lambda_d2         = lambda_d2
    )$tau
  }

  if (is.null(benchmark_economy)) {
    # Order- and panel-invariant direct empirical calibration from mismatch_share * eta_irreg
    tau_raw <- as.numeric(mismatch_share) * stats_tbl$eta_irreg
    fallback <- !is.finite(tau_raw) | (tau_raw <= 0)
    tau_rec <- dplyr::if_else(
      fallback,
      as.numeric(tau_base),
      pmin(pmax(tau_raw, tau_bounds[[1L]]), tau_bounds[[2L]])
    )
    valid_etas <- stats_tbl$eta_irreg[is.finite(stats_tbl$eta_irreg) & stats_tbl$eta_irreg > 0]
    eta_med <- if (length(valid_etas) > 1L) stats::median(valid_etas) else NA_real_

    return(
      stats_tbl |>
        dplyr::mutate(
          fallback_used = fallback,
          rel_eta_ratio = if (is.finite(eta_med)) eta_irreg / eta_med else NA_real_,
          multiplier    = tau_rec / as.numeric(tau_base),
          was_clamped   = !fallback & (tau_raw < tau_bounds[[1L]] | tau_raw > tau_bounds[[2L]]),
          tau           = tau_rec,
          anchor_weight = w0_rec,
          lambda_d2     = as.numeric(lambda_d2)
        )
    )
  }

  # Optional benchmark-anchored panel scaling on eta_irreg / eta_bench
  if (is.null(economy_col) || !all(benchmark_economy %in% stats_tbl[[economy_col]])) {
    stop("benchmark_economy not found in quarterly_history.", call. = FALSE)
  }
  b_eta <- stats_tbl$eta_irreg[match(benchmark_economy, stats_tbl[[economy_col]])]
  if (any(!is.finite(b_eta) | b_eta <= 0)) {
    stop("Benchmark economy lacks a valid positive eta_irreg estimate.", call. = FALSE)
  }
  eta_ref <- exp(mean(log(b_eta)))

  lo_m <- multiplier_bounds[[1L]]
  hi_m <- multiplier_bounds[[2L]]

  stats_tbl |>
    dplyr::mutate(
      fallback_used = !is.finite(eta_irreg) | eta_irreg <= 0 | !is.finite(eta_ref),
      rel_eta_ratio = dplyr::if_else(fallback_used, NA_real_, eta_irreg / eta_ref),
      multiplier    = dplyr::if_else(fallback_used, 1.0, pmin(pmax(rel_eta_ratio, lo_m), hi_m)),
      was_clamped   = !fallback_used & (rel_eta_ratio < lo_m | rel_eta_ratio > hi_m),
      tau           = as.numeric(tau_base) * multiplier,
      anchor_weight = w0_rec,
      lambda_d2     = as.numeric(lambda_d2)
    )
}
