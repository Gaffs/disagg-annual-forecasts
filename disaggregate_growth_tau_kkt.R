# ==============================================================================
# Standalone Annual-to-Quarterly GDP Growth Disaggregation (tau-KKT Method)
# ==============================================================================
# Purpose:
#   Converts 1-5+ years of annual-average GDP growth forecasts into smooth
#   quarterly growth forecasts when k in {0, 1, 2, 3} quarters of the first
#   forecast year are already observed, using the structural tau-KKT mixed
#   hard/soft linear solver and the Mariano-Murasawa (2003) triangle-weight
#   approximation.
#
# Default anchoring behavior:
#   Uses `anchor_weight = 0` (unanchored) by default, penalizing quarter-to-
#   quarter volatility strictly *within* the forecast horizon rather than
#   pulling the first forecast quarter toward the last observed quarter.
#   Set `anchor_weight > 0` only when you intentionally want a mild hand-off
#   from a persistent, low-noise last actual print.
#
# Mathematical formulation:
#   Work in log-growth points r_t = 100 * ln(1 + g_t / 100), where constant
#   growth satisfies the Mariano-Murasawa (2003) approximation with zero error:
#
#     R_Y  ~=  0.25 r_{Y-1,2} + 0.50 r_{Y-1,3} + 0.75 r_{Y-1,4}
#            + 1.00 r_{Y,1}   + 0.75 r_{Y,2}   + 0.50 r_{Y,3}   + 0.25 r_{Y,4}
#
#   Partitioning known observed quarters (r_obs) from unknown forecast quarters
#   (r_f) gives W_f r_f ~= R_tilde = R_target - W_obs r_obs. Define the
#   observed-weight energy of forecast year h as ||w_{h,obs}||_2^2 and set
#
#     rho_h(k) = tau * ||w_{h,obs}||_2^2,    tau = sigma_e^2 / sigma_{Delta q}^2
#
#   Rows with rho_h = 0 (always Year 3+, and Year 2 when k <= 1) form exact
#   equality constraints E; rows with rho_h > 0 form soft-penalized rows S
#   with weights omega_h = 1 / rho_h. We minimize:
#
#     sum_{h in S} (1 / rho_h) * (w_{h,f}' r_f - R_tilde_h)^2
#       + ||D1 r_f||_2^2 + anchor_weight * (r_{f,1} - r_last)^2
#       + lambda_d2 * ||D2 r_f||_2^2
#     subject to   w_{h,f}' r_f = R_tilde_h   for all h in E.
#
#   This is strictly convex and admits an exact closed-form KKT linear solve
#   (zero external QP solver packages required).
#
# Detailed documentation & worked examples:
#   - Guide: `disaggregate_growth_tau_kkt.md`
#   - IMF public API multi-economy example: `example_imf_public_weo_qnea_disaggregation.R`
#   - Non-calendar FY example (India / RBI): `example_india_rbi_fy_disaggregation.R`
#
# Prerequisites:
#   library(tidyverse)  # base R solve(), stats::uniroot(), stats::cor()
# ==============================================================================

library(tidyverse)


# ==============================================================================
# 1. CORE MATRIX, VALIDATION & MIXED HARD/SOFT KKT HELPERS
# ==============================================================================

#' Build Mariano-Murasawa (2003) triangle-weight matrix for H forecast years
#'
#' Columns span `(Y_1 - 1)Q2` through `Y_H Q4`, total length `3 + 4 * H`.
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


#' Validate financial/fiscal year alignment arguments
#'
#' @param fy_start_quarter Calendar quarter in `1:4` that begins each fiscal
#'   year (`1 = Jan-Dec`, `2 = Apr-Mar`, `3 = Jul-Jun`, `4 = Oct-Sep`).
#' @param fy_label_by Convention used to label `year` in `annual_forecasts`:
#'   `"end"` (default, e.g. `2027` = Apr 2026 - Mar 2027) or `"start"` (e.g.
#'   `2026` = Apr 2026 - Mar 2027). Ignored when `fy_start_quarter == 1L`.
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


#' Validate and standardize observed quarterly levels or growth rates
#'
#' Auto-detects `value` (levels) vs. `qoq_pct` (quarterly growth %), requires
#' contiguous quarters through `(first_forecast_year - 1)Q4` with `k in 0:3`
#' observed quarters inside `first_forecast_year`, converts to log-growth
#' points `r_log`, and constructs `level_index` for exact annual compounding.
standardize_observed_quarterly <- function(
  observed_q,
  first_forecast_year,
  input_type       = c("auto", "level", "growth"),
  annualized       = FALSE,
  fy_start_quarter = 1L,
  fy_label_by      = c("end", "start")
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
  if (nrow(obs) >= 2L && any(diff(obs$q_idx) != 1L)) {
    stop("observed_q must be a contiguous sequence of quarters with no gaps.", call. = FALSE)
  }

  first_fy_fq1_idx     <- fy_start_q_idx(first_forecast_year, fy$fy_start_quarter, fy$fy_label_by)
  prev_fy_fq4_idx      <- first_fy_fq1_idx - 1L
  prev_fy_fq1_idx      <- first_fy_fq1_idx - 4L
  req_growth_start_idx <- first_fy_fq1_idx - 3L
  max_allowed_idx      <- first_fy_fq1_idx + 3L

  if (max(obs$q_idx) >= max_allowed_idx) {
    stop(
      sprintf(
        "First forecast year %s already has all 4 quarters observed (k = 4). Start annual_forecasts at %s (%d) instead.",
        first_fy_lbl, next_fy_lbl, first_forecast_year + 1L
      ),
      call. = FALSE
    )
  }

  last_obs_idx <- max(obs$q_idx)
  if (last_obs_idx < prev_fy_fq4_idx) {
    stop(
      sprintf(
        "observed_q must extend at least through %s (no gap before first forecast year %s).",
        q_idx_to_period(prev_fy_fq4_idx), first_fy_lbl
      ),
      call. = FALSE
    )
  }

  k_obs <- as.integer(last_obs_idx - prev_fy_fq4_idx)

  if (input_type == "level") {
    obs <- obs |>
      dplyr::mutate(
        value       = as.numeric(value),
        qoq_pct     = 100 * (value / dplyr::lag(value, 1L) - 1),
        r_log       = 100 * log(1 + qoq_pct / 100),
        level_index = value
      )
  } else {
    obs <- obs |>
      dplyr::mutate(
        raw_g   = as.numeric(qoq_pct),
        qoq_pct = if (isTRUE(annualized)) {
          100 * ((1 + raw_g / 100)^(1 / 4) - 1)
        } else {
          raw_g
        },
        r_log   = 100 * log(1 + qoq_pct / 100)
      ) |>
      dplyr::select(-raw_g)

    # Ensure prior FY's FQ1 row exists so exact annual-average base level is defined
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

    # Build normalized level_index anchored at 100 in prior FY's FQ1
    base_pos <- which(obs$q_idx == prev_fy_fq1_idx)[[1]]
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
  missing_req <- setdiff(req_idx_seq, obs$q_idx[is.finite(obs$r_log)])
  if (length(missing_req) > 0L) {
    stop(
      sprintf(
        "observed_q lacks non-missing growth rates from %s through %s (note: level inputs also need %s).",
        q_idx_to_period(req_growth_start_idx),
        q_idx_to_period(last_obs_idx),
        q_idx_to_period(prev_fy_fq1_idx)
      ),
      call. = FALSE
    )
  }

  if (!(prev_fy_fq1_idx %in% obs$q_idx) || !is.finite(obs$level_index[obs$q_idx == prev_fy_fq1_idx])) {
    stop(
      sprintf(
        "observed_q must provide a valid level in %s to compute true annual-average growth for %s.",
        q_idx_to_period(prev_fy_fq1_idx), first_fy_lbl
      ),
      call. = FALSE
    )
  }

  list(
    obs_tbl      = obs |> dplyr::select(year, quarter, q_idx, qoq_pct, r_log, level_index),
    k_obs        = k_obs,
    r_obs        = obs$r_log[match(req_idx_seq, obs$q_idx)],
    r_last       = obs$r_log[obs$q_idx == last_obs_idx][[1]],
    r_carry_3q   = obs$r_log[match(seq.int(req_growth_start_idx, prev_fy_fq4_idx), obs$q_idx)],
    last_obs_idx = last_obs_idx,
    input_type   = input_type
  )
}


#' Build the unit smoothness penalty matrix P and linear anchor vector p0
#'
#' P = D1' D1 + anchor_weight * e_1 e_1' + lambda_d2 * D2' D2
#' p0 = anchor_weight * r_last * e_1
build_smoothness_penalty <- function(n_f, r_last = 0, anchor_weight = 0, lambda_d2 = 0) {
  P <- matrix(0, nrow = n_f, ncol = n_f)
  p0 <- numeric(n_f)

  if (n_f >= 2L) {
    D1 <- diff(diag(n_f), differences = 1L)
    P <- P + t(D1) %*% D1
  }
  if (anchor_weight > 0) {
    P[1L, 1L] <- P[1L, 1L] + anchor_weight
    p0[1L] <- p0[1L] + anchor_weight * r_last
  }
  if (lambda_d2 > 0 && n_f >= 3L) {
    D2 <- diff(diag(n_f), differences = 2L)
    P <- P + lambda_d2 * (t(D2) %*% D2)
  }

  list(P = P, p0 = p0)
}


#' Solve the closed-form mixed hard/soft tau-KKT system
#'
#' Rows with `rho == 0` are enforced as exact linear equalities; rows with
#' `rho > 0` enter with soft weight `1 / rho`.
solve_tau_kkt <- function(W_f, R_tilde, r_last, rho, anchor_weight = 0, lambda_d2 = 0) {
  n_h <- nrow(W_f)
  n_f <- ncol(W_f)
  hard <- (rho == 0)
  pen <- build_smoothness_penalty(n_f, r_last = r_last, anchor_weight = anchor_weight, lambda_d2 = lambda_d2)

  # Case 1: All constraints exact (e.g., tau == 0)
  if (all(hard)) {
    if (n_f == n_h) {
      return(as.numeric(solve(W_f, R_tilde)))
    }
    KKT <- rbind(
      cbind(pen$P, t(W_f)),
      cbind(W_f, matrix(0, nrow = n_h, ncol = n_h))
    )
    return(as.numeric(solve(KKT, c(pen$p0, R_tilde))[seq_len(n_f)]))
  }

  # Case 2: Mixed hard equality (E) + soft penalized (S) KKT saddle-point system
  if (any(hard) && any(!hard)) {
    W_hard <- W_f[hard, , drop = FALSE]
    g_hard <- R_tilde[hard]
    W_soft <- W_f[!hard, , drop = FALSE]
    g_soft <- R_tilde[!hard]
    w_soft <- 1 / as.numeric(rho[!hard])

    H_mat <- pen$P + crossprod(W_soft, w_soft * W_soft)
    rhs_x <- pen$p0 + as.numeric(crossprod(W_soft, w_soft * g_soft))
    n_hard <- nrow(W_hard)
    KKT <- rbind(
      cbind(H_mat, t(W_hard)),
      cbind(W_hard, matrix(0, nrow = n_hard, ncol = n_hard))
    )
    return(as.numeric(solve(KKT, c(rhs_x, g_hard))[seq_len(n_f)]))
  }

  # Case 3: Pure soft system (e.g., H = 1, or H = 2 with k >= 2)
  w_all <- 1 / as.numeric(rho)
  lhs <- crossprod(W_f, w_all * W_f) + pen$P
  rhs <- as.numeric(crossprod(W_f, w_all * R_tilde)) + pen$p0
  as.numeric(solve(lhs, rhs))
}


#' Compute effective degrees of freedom for the mixed hard/soft tau-KKT smoother
#'
#' Equals `H` when all years are exact (`tau = 0`), approaches `1` (or `0` when
#' `anchor_weight > 0` and all years are pure soft) as `tau -> Inf`, and equals
#' `|E| + tr(Omega_S W_S K_11 W_S')` in the mixed hard/soft KKT case.
compute_tau_kkt_df <- function(W_f, rho, anchor_weight = 0, lambda_d2 = 0) {
  n_h <- nrow(W_f)
  n_f <- ncol(W_f)
  hard <- (rho == 0)

  if (all(hard)) {
    return(as.numeric(n_h))
  }

  pen <- build_smoothness_penalty(n_f, r_last = 0, anchor_weight = anchor_weight, lambda_d2 = lambda_d2)

  if (any(hard) && any(!hard)) {
    W_hard <- W_f[hard, , drop = FALSE]
    W_soft <- W_f[!hard, , drop = FALSE]
    w_soft <- 1 / as.numeric(rho[!hard])
    H_mat <- pen$P + crossprod(W_soft, w_soft * W_soft)
    n_hard <- nrow(W_hard)
    KKT <- rbind(
      cbind(H_mat, t(W_hard)),
      cbind(W_hard, matrix(0, nrow = n_hard, ncol = n_hard))
    )
    K11 <- solve(KKT)[seq_len(n_f), seq_len(n_f), drop = FALSE]
    return(as.numeric(n_hard) + sum(w_soft * diag(W_soft %*% K11 %*% t(W_soft))))
  }

  w_all <- 1 / as.numeric(rho)
  Omega <- diag(w_all, nrow = n_h, ncol = n_h)
  hat_mat <- W_f %*% solve(t(W_f) %*% Omega %*% W_f + pen$P, t(W_f) %*% Omega)
  sum(diag(hat_mat))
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

  last_lvl <- obs_tbl$level_index[obs_tbl$q_idx == last_obs_idx][[1]]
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
      date           = as.Date(sprintf("%d-%02d-01", year, (quarter - 1L) * 3L + 1L)),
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

  R_approx <- as.numeric(W_obs %*% r_obs + W_f %*% r_f)

  annual_check <- annual_forecasts |>
    dplyr::arrange(year) |>
    dplyr::mutate(approx_ann_pct = 100 * (exp(R_approx / 100) - 1)) |>
    dplyr::left_join(ann_lvls |> dplyr::select(fiscal_year, curr_sum = ann_sum), by = c("year" = "fiscal_year")) |>
    dplyr::left_join(ann_lvls |> dplyr::transmute(year = fiscal_year + 1L, prev_sum = ann_sum), by = "year") |>
    dplyr::transmute(
      year            = as.integer(year),
      fy_label        = format_fy_label(year, fy$fy_start_quarter, fy$fy_label_by),
      target_ann_pct  = as.numeric(ann_growth_pct),
      approx_ann_pct  = approx_ann_pct,
      true_ann_pct    = 100 * (curr_sum / prev_sum - 1),
      approx_error_pp = true_ann_pct - approx_ann_pct,
      total_error_pp  = true_ann_pct - target_ann_pct
    )

  list(quarterly = full_tbl, annual_check = annual_check)
}


# ==============================================================================
# 2. PRIMARY USER-FACING FUNCTION
# ==============================================================================

#' Disaggregate annual GDP growth forecasts to quarterly frequency (tau-KKT)
#'
#' Uses the Mariano-Murasawa (2003) approximation in log-growth points with
#' observed-weight variance ratios `rho_h(k) = tau * ||w_{h,obs}||_2^2`.
#' Forecast years with no observed quarters inside their 7-quarter triangle
#' window (always Year 3+, and Year 2 when `k <= 1`) are enforced as exact
#' linear equality constraints via a mixed hard/soft KKT system.
#'
#' @param observed_q Data frame/tibble with `year`, `quarter`, and either
#'   `value` (quarterly levels) or `qoq_pct` (quarterly growth %). Must be
#'   contiguous through at least `(min(annual_forecasts$year) - 1)Q4`, and
#'   provide a valid base level in `(min(annual_forecasts$year) - 1)Q1` (for
#'   level inputs) or growth rates from `Q2` onward (for growth inputs).
#' @param annual_forecasts Data frame/tibble with consecutive integer `year`
#'   and numeric `ann_growth_pct` (% annual-average growth targets).
#' @param tau Single finite non-negative structural noise-to-signal ratio
#'   `sigma_e^2 / sigma_{Delta q}^2`. Defaults to `0.10`. Set `tau = 0` for the
#'   exact linear Mariano-Murasawa KKT solution across all years.
#' @param anchor_weight Non-negative weight on `(r_{f,1} - r_last)^2` tying the
#'   first forecast quarter to the last observed quarter. Defaults to `0`
#'   (unanchored: penalizes volatility strictly within the forecast horizon).
#' @param lambda_d2 Non-negative optional second-difference (curvature) penalty
#'   relative to the first-difference penalty. Defaults to `0`.
#' @param input_type `"auto"` (default), `"level"`, or `"growth"`.
#' @param annualized Logical; if `TRUE` and input is growth rates, interprets
#'   `qoq_pct` as annualized SAAR %.
#' @param fy_start_quarter Calendar quarter in `1:4` starting each financial
#'   year (`1 = Jan-Dec` default, `2 = Apr-Mar`, `3 = Jul-Jun`, `4 = Oct-Sep`).
#' @param fy_label_by Convention for `annual_forecasts$year`: `"end"` (default,
#'   e.g. `2027` = Apr 2026 - Mar 2027) or `"start"` (e.g. `2026` = Apr 2026 -
#'   Mar 2027). Ignored when `fy_start_quarter == 1L`.
#' @return A named list with three elements:
#'   - `quarterly`: tibble of observed + forecast quarters (`year`, `quarter`,
#'     `period`, `date`, `fiscal_year`, `fiscal_quarter`, `fy_period`, `status`,
#'     `qoq_pct`, `qoq_saar_pct`, `yoy_pct`, `level_index`).
#'   - `annual_check`: tibble reconciling `target_ann_pct`, `approx_ann_pct`,
#'     and true compounded `true_ann_pct` (`year`, `fy_label`, ...,
#'     `approx_error_pp`, `total_error_pp`).
#'   - `diagnostics`: list containing `method`, `tau`, `rho`,
#'     `obs_weight_energy`, `exact_years`, `effective_df`, `anchor_weight`,
#'     `lambda_d2`, `input_type`, `fy_start_quarter`, `fy_label_by`,
#'     `k_observed`, `n_forecast_quarters`, `n_forecast_years`,
#'     `carryover_y1_pct`, `sd_delta_qoq`, `max_abs_delta_qoq`,
#'     `first_jump_pp`, `max_abs_total_err_pp`, and `max_abs_approx_err_pp`.
disaggregate_growth_tau_kkt <- function(
  observed_q,
  annual_forecasts,
  tau              = 0.10,
  anchor_weight    = 0,
  lambda_d2        = 0,
  input_type       = c("auto", "level", "growth"),
  annualized       = FALSE,
  fy_start_quarter = 1L,
  fy_label_by      = c("end", "start")
) {
  input_type <- match.arg(input_type)
  fy <- validate_fy_args(fy_start_quarter, fy_label_by)

  if (!is.numeric(tau) || length(tau) != 1L || !is.finite(tau) || tau < 0) {
    stop("tau must be a single finite non-negative number.", call. = FALSE)
  }
  if (!is.numeric(anchor_weight) || length(anchor_weight) != 1L || !is.finite(anchor_weight) || anchor_weight < 0) {
    stop("anchor_weight must be a single finite non-negative number.", call. = FALSE)
  }
  if (!is.numeric(lambda_d2) || length(lambda_d2) != 1L || !is.finite(lambda_d2) || lambda_d2 < 0) {
    stop("lambda_d2 must be a single finite non-negative number.", call. = FALSE)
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

  obs_std <- standardize_observed_quarterly(
    observed_q          = observed_q,
    first_forecast_year = first_fy,
    input_type          = input_type,
    annualized          = annualized,
    fy_start_quarter    = fy$fy_start_quarter,
    fy_label_by         = fy$fy_label_by
  )

  W_full <- build_mariano_murasawa_weights(n_h)
  n_obs_mm <- 3L + obs_std$k_obs
  W_obs <- W_full[, seq_len(n_obs_mm), drop = FALSE]
  W_f   <- W_full[, seq.int(n_obs_mm + 1L, ncol(W_full)), drop = FALSE]

  R_target <- 100 * log(1 + annual_forecasts$ann_growth_pct / 100)
  R_tilde  <- R_target - as.numeric(W_obs %*% obs_std$r_obs)

  # Observed-weight variance ratios: scale tau by ||w_{h,obs}||_2^2
  obs_weight_energy <- as.numeric(rowSums(W_obs^2))
  rho_vec <- as.numeric(tau) * obs_weight_energy

  r_f <- solve_tau_kkt(
    W_f           = W_f,
    R_tilde       = R_tilde,
    r_last        = obs_std$r_last,
    rho           = rho_vec,
    anchor_weight = anchor_weight,
    lambda_d2     = lambda_d2
  )

  recon <- reconcile_annual_growth(
    obs_tbl          = obs_std$obs_tbl,
    r_f              = r_f,
    annual_forecasts = annual_forecasts,
    W_obs            = W_obs,
    W_f              = W_f,
    r_obs            = obs_std$r_obs,
    fy_start_quarter = fy$fy_start_quarter,
    fy_label_by      = fy$fy_label_by
  )

  eff_df <- compute_tau_kkt_df(
    W_f           = W_f,
    rho           = rho_vec,
    anchor_weight = anchor_weight,
    lambda_d2     = lambda_d2
  )

  f_qoq <- recon$quarterly |>
    dplyr::filter(status == "forecast") |>
    dplyr::pull(qoq_pct)
  f_deltas <- if (length(f_qoq) >= 2L) diff(f_qoq) else numeric()
  carryover_y1_pct <- 100 * (exp(sum(c(0.25, 0.50, 0.75) * obs_std$r_carry_3q) / 100) - 1)

  quarterly_out <- recon$quarterly |>
    dplyr::select(
      year, quarter, period, date, fiscal_year, fiscal_quarter, fy_period,
      status, qoq_pct, qoq_saar_pct, yoy_pct, level_index
    )

  diagnostics <- list(
    method                = "tau_kkt",
    tau                   = as.numeric(tau),
    rho                   = rho_vec,
    obs_weight_energy     = obs_weight_energy,
    exact_years           = (rho_vec == 0),
    effective_df          = eff_df,
    anchor_weight         = as.numeric(anchor_weight),
    lambda_d2             = as.numeric(lambda_d2),
    input_type            = obs_std$input_type,
    fy_start_quarter      = fy$fy_start_quarter,
    fy_label_by           = fy$fy_label_by,
    k_observed            = obs_std$k_obs,
    n_forecast_quarters   = ncol(W_f),
    n_forecast_years      = n_h,
    carryover_y1_pct      = carryover_y1_pct,
    sd_delta_qoq          = if (length(f_deltas) >= 2L) stats::sd(f_deltas) else if (length(f_deltas) == 1L) abs(f_deltas) else 0,
    max_abs_delta_qoq     = if (length(f_deltas) >= 1L) max(abs(f_deltas)) else 0,
    first_jump_pp         = abs(f_qoq[[1]] - 100 * (exp(obs_std$r_last / 100) - 1)),
    max_abs_total_err_pp  = max(abs(recon$annual_check$total_error_pp)),
    max_abs_approx_err_pp = max(abs(recon$annual_check$approx_ann_pct - recon$annual_check$target_ann_pct))
  )

  list(
    quarterly    = quarterly_out,
    annual_check = recon$annual_check,
    diagnostics  = diagnostics
  )
}


# ==============================================================================
# 3. CALIBRATION & DIAGNOSTIC HELPERS
# ==============================================================================

#' Sweep tau across a grid to inspect the smoothness vs. annual-fidelity L-curve
sweep_tau_tradeoff <- function(
  observed_q,
  annual_forecasts,
  tau_grid         = c(0, 10^seq(-3, 0.5, length.out = 30L)),
  anchor_weight    = 0,
  lambda_d2        = 0,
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
      input_type       = input_type,
      annualized       = annualized,
      fy_start_quarter = fy$fy_start_quarter,
      fy_label_by      = fy$fy_label_by
    )
    ac <- fit$annual_check
    tibble::tibble(
      tau                  = as.numeric(t_val),
      rho_y1               = fit$diagnostics$rho[[1]],
      rho_y2               = if (length(fit$diagnostics$rho) >= 2L) fit$diagnostics$rho[[2]] else NA_real_,
      effective_df         = fit$diagnostics$effective_df,
      sd_delta_qoq         = fit$diagnostics$sd_delta_qoq,
      max_abs_delta_qoq    = fit$diagnostics$max_abs_delta_qoq,
      first_jump_pp        = fit$diagnostics$first_jump_pp,
      y1_error_pp          = ac$total_error_pp[[1]],
      max_outer_error_pp   = if (nrow(ac) >= 2L) max(abs(ac$total_error_pp[-1L])) else 0,
      max_abs_total_err_pp = fit$diagnostics$max_abs_total_err_pp
    )
  })
}


#' Calibrate a benchmark economy's tau to hit a target max |Year-1 error| across k = 0..k_obs
#'
#' Raises an informative error when `target_y1_err_pp` lies outside the
#' achievable range on `interval` (for example, above the flat-path ceiling at
#' `k = 3`, where `Q4` only carries Mariano-Murasawa weight `0.25`).
calibrate_benchmark_tau_by_y1_error <- function(
  observed_q,
  annual_forecasts,
  target_y1_err_pp,
  anchor_weight    = 0,
  lambda_d2        = 0,
  interval         = c(1e-4, 5),
  input_type       = c("auto", "level", "growth"),
  annualized       = FALSE,
  fy_start_quarter = 1L,
  fy_label_by      = c("end", "start")
) {
  input_type <- match.arg(input_type)
  fy <- validate_fy_args(fy_start_quarter, fy_label_by)
  if (!is.numeric(target_y1_err_pp) || length(target_y1_err_pp) != 1L ||
      !is.finite(target_y1_err_pp) || target_y1_err_pp <= 0) {
    stop("target_y1_err_pp must be a single finite strictly positive number.", call. = FALSE)
  }
  if (!is.numeric(interval) || length(interval) != 2L ||
      any(!is.finite(interval)) || interval[[1]] <= 0 || interval[[2]] <= interval[[1]]) {
    stop("interval must be c(lo, hi) with 0 < lo < hi.", call. = FALSE)
  }

  annual_forecasts <- annual_forecasts |>
    dplyr::mutate(year = as.integer(year), ann_growth_pct = as.numeric(ann_growth_pct)) |>
    dplyr::arrange(year)
  first_fy <- min(annual_forecasts$year)
  prev_fy_fq4_idx <- fy_start_q_idx(first_fy, fy$fy_start_quarter, fy$fy_label_by) - 1L
  q_idx_vec <- 4L * as.integer(observed_q$year) + as.integer(observed_q$quarter)
  k_max <- max(q_idx_vec) - prev_fy_fq4_idx
  if (k_max < 0L || k_max > 3L) {
    stop(sprintf("observed_q implies invalid k_obs = %d (expected 0..3).", k_max), call. = FALSE)
  }

  err_by_k <- function(t_val) {
    vapply(0:k_max, function(k_val) {
      sub_q <- observed_q[q_idx_vec <= (prev_fy_fq4_idx + k_val), , drop = FALSE]
      fit <- disaggregate_growth_tau_kkt(
        observed_q       = sub_q,
        annual_forecasts = annual_forecasts,
        tau              = t_val,
        anchor_weight    = anchor_weight,
        lambda_d2        = lambda_d2,
        input_type       = input_type,
        annualized       = annualized,
        fy_start_quarter = fy$fy_start_quarter,
        fy_label_by      = fy$fy_label_by
      )
      abs(fit$annual_check$total_error_pp[[1]])
    }, numeric(1))
  }

  lo_err <- max(err_by_k(interval[[1]]))
  hi_err <- max(err_by_k(interval[[2]]))
  f_obj <- function(t_val) max(err_by_k(t_val)) - target_y1_err_pp
  f_lo <- lo_err - target_y1_err_pp
  f_hi <- hi_err - target_y1_err_pp

  if (f_lo * f_hi > 0) {
    stop(
      sprintf(
        paste0(
          "target_y1_err_pp = %.4f pp is not bracketed on tau in [%.4g, %.4g] ",
          "(max |Y1 err| at lo = %.4f pp, at hi = %.4f pp). ",
          "Note: at k = 3, Q4 has weight 0.25, so the flat-path ceiling limits the achievable Year-1 error."
        ),
        target_y1_err_pp, interval[[1]], interval[[2]], lo_err, hi_err
      ),
      call. = FALSE
    )
  }

  rt <- stats::uniroot(f_obj, interval = interval, tol = 1e-6)$root
  errs_final <- err_by_k(rt)
  worst_k <- which.max(errs_final) - 1L

  list(
    tau_bench        = rt,
    anchor_weight    = as.numeric(anchor_weight),
    target_y1_err_pp = as.numeric(target_y1_err_pp),
    worst_k          = as.integer(worst_k),
    max_y1_err_pp    = max(errs_final),
    y1_err_by_k      = stats::setNames(errs_final, paste0("k", 0:k_max))
  )
}


#' Internal dispersion estimator aligned with Gaussian SD
compute_scale_est <- function(x, scale_method = c("mad", "iqr", "sd")) {
  scale_method <- match.arg(scale_method)
  x <- x[is.finite(x)]
  if (length(x) < 2L) return(NA_real_)
  if (scale_method == "mad") {
    stats::mad(x, constant = 1.4826, na.rm = TRUE)
  } else if (scale_method == "iqr") {
    as.numeric(stats::IQR(x, na.rm = TRUE)) * 0.7413
  } else {
    stats::sd(x, na.rm = TRUE)
  }
}


#' Compute scale-free relative volatility V = vol(Delta q) / vol(Delta G) and acf1
#'
#' Excludes abnormal years (default 2020-2021) *after* computing growth rates
#' and *before* taking first differences or lag-1 pairs so rebound jumps never
#' leak into volatility or autocorrelation estimates.
compute_economy_volatility_stats <- function(
  quarterly_history,
  economy_col      = NULL,
  scale_method     = c("mad", "iqr", "sd"),
  exclude_years    = c(2020L, 2021L),
  min_quarters     = 12L,
  min_years        = 4L,
  input_type       = c("auto", "level", "growth"),
  annualized       = FALSE,
  acf_method       = c("auto", "spearman", "pearson"),
  fy_start_quarter = 1L,
  fy_label_by      = c("end", "start")
) {
  scale_method <- match.arg(scale_method)
  input_type   <- match.arg(input_type)
  acf_method   <- match.arg(acf_method)
  fy           <- validate_fy_args(fy_start_quarter, fy_label_by)
  acf_used <- if (acf_method == "auto") {
    if (scale_method == "sd") "pearson" else "spearman"
  } else {
    acf_method
  }

  if (is.null(economy_col) && "country_code" %in% names(quarterly_history)) {
    economy_col <- "country_code"
  }
  if (!is.null(economy_col) && !(economy_col %in% names(quarterly_history))) {
    stop(sprintf("Column '%s' not found in quarterly_history.", economy_col), call. = FALSE)
  }

  compute_single <- function(q_tbl) {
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
          value       = as.numeric(value),
          level_index = dplyr::if_else(is.finite(value) & value > 0, value, NA_real_),
          is_contig   = dplyr::coalesce(q_idx - dplyr::lag(q_idx, 1L) == 1L, FALSE),
          r_q         = dplyr::if_else(
            is_contig & is.finite(level_index) & is.finite(dplyr::lag(level_index, 1L)),
            100 * log(level_index / dplyr::lag(level_index, 1L)),
            NA_real_
          ),
          run_id      = cumsum(!is_contig | !is.finite(level_index))
        )
    } else {
      if (!has_gr) stop("input_type = 'growth' requires 'qoq_pct' column.", call. = FALSE)
      q_proc <- q_ord |>
        dplyr::mutate(
          raw_g     = as.numeric(qoq_pct),
          q_pct     = if (isTRUE(annualized)) 100 * ((1 + raw_g / 100)^(1 / 4) - 1) else raw_g,
          r_q       = dplyr::if_else(is.finite(q_pct) & q_pct > -100, 100 * log(1 + q_pct / 100), NA_real_),
          is_contig = dplyr::coalesce(q_idx - dplyr::lag(q_idx, 1L) == 1L, FALSE),
          run_id    = cumsum(!is_contig | !is.finite(r_q))
        ) |>
        dplyr::group_by(run_id) |>
        dplyr::mutate(level_index = 100 * exp(cumsum(dplyr::coalesce(r_q, 0)) / 100)) |>
        dplyr::ungroup()
    }

    # Attach fiscal_year and derive annual growth from complete 4-quarter FY sums
    fy_map <- cal_to_fiscal(q_proc$year, q_proc$quarter, fy$fy_start_quarter, fy$fy_label_by)
    q_proc$fiscal_year <- fy_map$fiscal_year

    a_proc <- q_proc |>
      dplyr::filter(is.finite(level_index)) |>
      dplyr::group_by(run_id, fiscal_year) |>
      dplyr::summarise(n_q = dplyr::n(), ann_sum = sum(level_index), .groups = "drop") |>
      dplyr::filter(n_q == 4L, is.finite(ann_sum), ann_sum > 0) |>
      dplyr::arrange(run_id, fiscal_year) |>
      dplyr::group_by(run_id) |>
      dplyr::mutate(
        r_ann = dplyr::if_else(
          fiscal_year - dplyr::lag(fiscal_year, 1L) == 1L,
          100 * log(ann_sum / dplyr::lag(ann_sum, 1L)),
          NA_real_
        )
      ) |>
      dplyr::ungroup() |>
      dplyr::select(fiscal_year, r_ann)

    q_valid <- q_proc |> dplyr::filter(is.finite(r_q)) |> dplyr::select(year, fiscal_year, q_idx, r_q)
    a_valid <- a_proc |> dplyr::filter(is.finite(r_ann))

    if (!is.null(exclude_years) && length(exclude_years) > 0L) {
      ex <- as.integer(exclude_years)
      ex_fys <- unique(q_proc$fiscal_year[q_proc$year %in% ex])
      q_valid <- q_valid |> dplyr::filter(!(year %in% ex))
      a_valid <- a_valid |> dplyr::filter(!(fiscal_year %in% ex_fys))
    }

    q_vals <- q_valid |>
      dplyr::arrange(q_idx) |>
      dplyr::mutate(val = dplyr::if_else(q_idx - dplyr::lag(q_idx, 1L) == 1L, r_q - dplyr::lag(r_q, 1L), NA_real_)) |>
      dplyr::filter(is.finite(val)) |>
      dplyr::pull(val)

    a_vals <- a_valid |>
      dplyr::arrange(fiscal_year) |>
      dplyr::mutate(val = dplyr::if_else(fiscal_year - dplyr::lag(fiscal_year, 1L) == 1L, r_ann - dplyr::lag(r_ann, 1L), NA_real_)) |>
      dplyr::filter(is.finite(val)) |>
      dplyr::pull(val)

    q_pairs <- q_valid |>
      dplyr::arrange(q_idx) |>
      dplyr::mutate(r_q_lag = dplyr::if_else(q_idx - dplyr::lag(q_idx, 1L) == 1L, dplyr::lag(r_q, 1L), NA_real_)) |>
      dplyr::filter(is.finite(r_q), is.finite(r_q_lag))

    vol_q   <- if (length(q_vals) >= as.integer(min_quarters)) compute_scale_est(q_vals, scale_method) else NA_real_
    vol_ann <- if (length(a_vals) >= as.integer(min_years)) compute_scale_est(a_vals, scale_method) else NA_real_
    vol_ratio <- if (is.finite(vol_q) && is.finite(vol_ann) && vol_ann > 0) vol_q / vol_ann else NA_real_
    acf1_q <- if (
      nrow(q_pairs) >= as.integer(min_quarters) &&
        stats::sd(q_pairs$r_q) > 0 &&
        stats::sd(q_pairs$r_q_lag) > 0
    ) {
      as.numeric(stats::cor(q_pairs$r_q, q_pairs$r_q_lag, method = acf_used))
    } else {
      NA_real_
    }

    tibble::tibble(
      n_q_obs   = as.integer(length(q_vals)),
      n_ann_obs = as.integer(length(a_vals)),
      vol_q     = vol_q,
      vol_ann   = vol_ann,
      vol_ratio = vol_ratio,
      acf1_q    = acf1_q
    )
  }

  if (is.null(economy_col)) {
    return(compute_single(quarterly_history))
  }

  econs <- unique(quarterly_history[[economy_col]])
  purrr::map_dfr(econs, function(ec) {
    sub <- quarterly_history[quarterly_history[[economy_col]] == ec, , drop = FALSE]
    dplyr::bind_cols(tibble::tibble(!!economy_col := ec), compute_single(sub))
  })
}


#' Scale benchmark tau across economies by relative volatility V_i / V_bench
#'
#' Defaults to unanchored (`w0_bench = 0`). If `w0_bench > 0` is supplied, also
#' computes inverse-volatility odds-ratio anchor weights gated to `0` when
#' `acf1_q <= 0` (when `gate_w0_by_acf1 = TRUE`).
calibrate_tau_cross_country <- function(
  quarterly_history,
  benchmark_economy = "USA",
  tau_bench         = 0.0615,
  economy_col       = "country_code",
  power             = 1,
  multiplier_bounds = c(0.25, 4),
  scale_method      = c("mad", "iqr", "sd"),
  exclude_years     = c(2020L, 2021L),
  min_quarters      = 12L,
  min_years         = 4L,
  w0_bench          = 0,
  gate_w0_by_acf1   = TRUE,
  acf_method        = c("auto", "spearman", "pearson"),
  fy_start_quarter  = 1L,
  fy_label_by       = c("end", "start")
) {
  scale_method <- match.arg(scale_method)
  acf_method   <- match.arg(acf_method)
  fy           <- validate_fy_args(fy_start_quarter, fy_label_by)

  if (!is.numeric(tau_bench) || length(tau_bench) != 1L || !is.finite(tau_bench) || tau_bench <= 0) {
    stop("tau_bench must be a single finite strictly positive number.", call. = FALSE)
  }
  if (!is.numeric(power) || length(power) != 1L || !is.finite(power) || power <= 0) {
    stop("power must be a single finite strictly positive number.", call. = FALSE)
  }
  if (!is.numeric(multiplier_bounds) || length(multiplier_bounds) != 2L ||
      any(!is.finite(multiplier_bounds)) || multiplier_bounds[[1]] <= 0 ||
      multiplier_bounds[[1]] > 1 || multiplier_bounds[[2]] < 1) {
    stop("multiplier_bounds must be c(min, max) with 0 < min <= 1 <= max.", call. = FALSE)
  }
  if (!is.numeric(w0_bench) || length(w0_bench) != 1L || !is.finite(w0_bench) || w0_bench < 0 || w0_bench > 1) {
    stop("w0_bench must be a single finite number in [0, 1].", call. = FALSE)
  }
  if (!is.logical(gate_w0_by_acf1) || length(gate_w0_by_acf1) != 1L || is.na(gate_w0_by_acf1)) {
    stop("gate_w0_by_acf1 must be a single non-NA logical value.", call. = FALSE)
  }

  vol_tbl <- compute_economy_volatility_stats(
    quarterly_history = quarterly_history,
    economy_col       = economy_col,
    scale_method      = scale_method,
    exclude_years     = exclude_years,
    min_quarters      = min_quarters,
    min_years         = min_years,
    acf_method        = acf_method,
    fy_start_quarter  = fy$fy_start_quarter,
    fy_label_by       = fy$fy_label_by
  )

  missing_b <- setdiff(benchmark_economy, vol_tbl[[economy_col]])
  if (length(missing_b) > 0L) {
    stop(sprintf("Benchmark economy not found: %s.", paste(missing_b, collapse = ", ")), call. = FALSE)
  }

  bench_rows <- vol_tbl[match(benchmark_economy, vol_tbl[[economy_col]]), , drop = FALSE]
  if (any(!is.finite(bench_rows$vol_ratio) | bench_rows$vol_ratio <= 0)) {
    stop("Benchmark economy lacks a valid positive vol_ratio.", call. = FALSE)
  }

  v_bench <- exp(mean(log(bench_rows$vol_ratio)))
  lo_m <- as.numeric(multiplier_bounds[[1]])
  hi_m <- as.numeric(multiplier_bounds[[2]])
  w0_b <- as.numeric(w0_bench)

  vol_tbl |>
    dplyr::mutate(
      fallback_used  = !is.finite(vol_ratio) | vol_ratio <= 0,
      rel_ratio      = dplyr::if_else(fallback_used, NA_real_, vol_ratio / v_bench),
      raw_multiplier = dplyr::if_else(fallback_used, NA_real_, rel_ratio^power),
      multiplier     = dplyr::if_else(fallback_used, 1, pmin(pmax(raw_multiplier, lo_m), hi_m)),
      was_clamped    = !fallback_used & (raw_multiplier < lo_m | raw_multiplier > hi_m),
      tau            = as.numeric(tau_bench) * multiplier,
      w0_raw         = if (w0_b == 0) {
        rep(0, dplyr::n())
      } else if (w0_b == 1) {
        rep(1, dplyr::n())
      } else {
        dplyr::if_else(
          fallback_used,
          w0_b,
          1 / (1 + ((1 - w0_b) / w0_b) * (rel_ratio^power))
        )
      },
      w0_gated_out   = (w0_b > 0) & isTRUE(gate_w0_by_acf1) & !fallback_used & (!is.finite(acf1_q) | acf1_q <= 0),
      anchor_weight  = dplyr::case_when(
        fallback_used ~ w0_b,
        w0_gated_out  ~ 0,
        TRUE          ~ w0_raw
      )
    )
}
