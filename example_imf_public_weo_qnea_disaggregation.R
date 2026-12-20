# ==============================================================================
# Standalone Example: IMF Public WEO & QNEA Growth Forecast Disaggregation
# ==============================================================================
# Purpose:
#   Demonstrates `disaggregate_growth_tau_kkt()` end-to-end using only the
#   unauthenticated IMF SDMX 3.0 public API:
#     - Quarterly SA real GDP actuals: `IMF.STA/QNEA/+` (B1GQ.Q.SA.XDC.Q)
#     - Annual real GDP growth forecasts: `IMF.RES/WEO/+` (`NGDP_RPCH` default,
#       or `NGDP_R` level-derived growth; no authentication required)
#
#   Starts from a 20-economy sample with full seasonally adjusted quarterly GDP
#   history in IMF QNEA, retaining only those economies that have complete
#   public WEO forecast coverage and valid QNEA quarterly history.
#   Supports switching between:
#     - `"consistent_2026_09_30"`: QNEA snapshot `asOf = 2026-09-30T23:59:59Z`
#       (pre-October 2026 WEO cutoff, consistent with October 2026 WEO forecasts)
#     - `"current"`: latest live QNEA release (`asOf = NULL`)
#   Note: `asOf` is intentionally applied *only* to `IMF.STA/QNEA/+`, never to
#   `IMF.RES/WEO/+`, so both modes use the published October 2026 WEO forecasts.
#
# Outputs written to `output/imf_public_weo_example/`:
#   - 01_quarterly_paths_grid_<slug>.png
#   - 02_annual_reconciliation_grid_<slug>.png
#   - quarterly_growth_forecasts_<slug>.csv
#   - annual_reconciliation_<slug>.csv
#   - calibration_summary_<slug>.csv
#
# Prerequisites (run once in your R console):
#   install.packages(c("tidyverse", "httr", "scales"))  # optional: "ragg"
#
# Usage (from the repository root):
#   Rscript example_imf_public_weo_qnea_disaggregation.R
#   Rscript example_imf_public_weo_qnea_disaggregation.R consistent_2026_09_30
#   Rscript example_imf_public_weo_qnea_disaggregation.R current
# ==============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(httr)
  library(scales)
  library(grid)
})

source("disaggregate_growth_tau_kkt.R", local = TRUE)


# ==============================================================================
# 1. USER CONFIGURATION
# ==============================================================================

# Choose vintage mode:
#   "consistent_2026_09_30" -> QNEA asOf = "2026-09-30T23:59:59Z" (pre-Oct 2026 WEO)
#   "current"               -> QNEA latest live release (asOf = NULL)
VINTAGE_MODE <- "consistent_2026_09_30"

CONSISTENT_VINTAGE_AS_OF <- "2026-09-30T23:59:59Z"

# WEO forecast indicator:
#   "NGDP_RPCH" -> annual % change (covers all 20 economies including Euro Area G163;
#                  matches level-derived NGDP_R annual growth to < 1e-6 pp while
#                  also covering regional aggregates such as Euro Area (G163))
#   "NGDP_R"    -> constant-price levels (computes growth from 2025-2028 levels;
#                  drops G163 automatically via the dynamic availability filter)
WEO_INDICATOR <- "NGDP_RPCH"

FORECAST_YEARS    <- 2026:2028
QNEA_START_PERIOD <- "2000-Q1"
QNEA_END_PERIOD   <- "2026-Q4"
PLOT_START_YEAR   <- 2024L

# Structural tau-KKT calibration settings (unanchored default: anchor_weight = 0)
ANCHOR_WEIGHT           <- 0
BENCHMARK_ECONOMY       <- "USA"
US_TARGET_Y1_ERR_SD_MULT <- 0.20  # 0.20 * non-COVID SD(US q/q) ~= 0.11 pp
US_TAU_OVERRIDE         <- NULL   # Set numeric value to bypass USA root solve
TAU_POWER               <- 1
MULTIPLIER_BOUNDS       <- c(0.25, 4)
EXCLUDE_YEARS           <- c(2020L, 2021L)

# 20 full-history QNEA SA candidate economies
CANDIDATE_ECONOMIES <- c(
  AUS  = "Australia",
  CAN  = "Canada",
  DEU  = "Germany",
  FRA  = "France",
  G163 = "Euro Area",
  GBR  = "United Kingdom",
  IDN  = "Indonesia",
  IND  = "India",
  ITA  = "Italy",
  JPN  = "Japan",
  KOR  = "Republic of Korea",
  NOR  = "Norway",
  NZL  = "New Zealand",
  PHL  = "Philippines",
  SAU  = "Saudi Arabia",
  SGP  = "Singapore",
  SWE  = "Sweden",
  THA  = "Thailand",
  USA  = "United States",
  ZAF  = "South Africa"
)

# Non-calendar fiscal-year overrides for IMF WEO:
# Verified against live 2023-2025 QNEA vs. WEO growth: India reports April-March
# fiscal years labeled by start year (WEO 2026 = FY2026-27 = 2026-Q2..2027-Q1).
FISCAL_YEAR_SPECS <- tibble::tibble(
  country_code     = "IND",
  fy_start_quarter = 2L,
  fy_label_by      = "start"
)

OUTPUT_DIR <- file.path(getwd(), "output", "imf_public_weo_example")
PLOT_DPI   <- 180


# ==============================================================================
# 2. PUBLIC IMF SDMX 3.0 API FETCHERS & AVAILABILITY FILTERING
# ==============================================================================

#' Resolve vintage toggle to API `asOf`, file slug, and plot label
resolve_vintage_config <- function(vintage_mode, consistent_as_of = CONSISTENT_VINTAGE_AS_OF) {
  if (!is.character(vintage_mode) || length(vintage_mode) != 1L ||
      !(vintage_mode %in% c("consistent_2026_09_30", "current"))) {
    stop(
      "vintage_mode must be either 'consistent_2026_09_30' or 'current'.",
      call. = FALSE
    )
  }

  if (vintage_mode == "consistent_2026_09_30") {
    list(
      mode       = "consistent_2026_09_30",
      slug       = "2026_09_30",
      qnea_as_of = consistent_as_of,
      label      = "QNEA vintage: 2026-09-30 (pre-Oct 2026 WEO)"
    )
  } else {
    list(
      mode       = "current",
      slug       = "current",
      qnea_as_of = NULL,
      label      = "QNEA vintage: Current (latest)"
    )
  }
}


#' Look up fiscal-year alignment settings for an economy (calendar by default)
get_economy_fy_spec <- function(cc, fy_specs = FISCAL_YEAR_SPECS) {
  hit <- fy_specs[fy_specs$country_code == cc, , drop = FALSE]
  if (nrow(hit) == 0L) {
    return(list(fy_start_quarter = 1L, fy_label_by = "end"))
  }
  list(
    fy_start_quarter = as.integer(hit$fy_start_quarter[[1]]),
    fy_label_by      = as.character(hit$fy_label_by[[1]])
  )
}


#' Fetch quarterly SA real GDP levels from public IMF.STA/QNEA/+ SDMX 3.0 API
fetch_public_imf_qnea <- function(
  country_codes,
  start_period = QNEA_START_PERIOD,
  end_period   = QNEA_END_PERIOD,
  as_of        = NULL,
  timeout_sec  = 90
) {
  codes_key <- paste(unique(country_codes), collapse = "+")
  url <- sprintf(
    "https://api.imf.org/external/sdmx/3.0/data/dataflow/IMF.STA/QNEA/+/%s.B1GQ.Q.SA.XDC.Q",
    codes_key
  )
  q_params <- list(
    "c[TIME_PERIOD]" = sprintf("ge:%s+le:%s", start_period, end_period),
    attributes       = "dsd",
    detail           = "full"
  )
  if (!is.null(as_of)) {
    q_params[["asOf"]] <- as_of
  }

  resp <- httr::GET(
    url,
    query = q_params,
    httr::add_headers(Accept = "application/vnd.sdmx.data+csv;version=2.0.0;labels=id"),
    httr::timeout(timeout_sec)
  )
  if (httr::status_code(resp) != 200L) {
    stop(
      sprintf("IMF.STA/QNEA request failed with HTTP %d (%s).", httr::status_code(resp), url),
      call. = FALSE
    )
  }

  txt <- httr::content(resp, as = "text", encoding = "UTF-8")
  raw <- readr::read_csv(
    I(txt),
    show_col_types = FALSE,
    col_types      = readr::cols(.default = readr::col_character())
  )

  required_cols <- c("COUNTRY", "TIME_PERIOD", "OBS_VALUE")
  if (!all(required_cols %in% names(raw))) {
    stop("IMF.STA/QNEA response is missing expected SDMX CSV columns.", call. = FALSE)
  }

  raw |>
    dplyr::transmute(
      country_code = as.character(COUNTRY),
      period       = as.character(TIME_PERIOD),
      year         = suppressWarnings(as.integer(substr(period, 1L, 4L))),
      quarter      = suppressWarnings(as.integer(substr(period, 7L, 7L))),
      value        = suppressWarnings(as.numeric(OBS_VALUE))
    ) |>
    dplyr::filter(
      !is.na(year),
      quarter %in% 1:4,
      is.finite(value),
      value > 0
    ) |>
    dplyr::mutate(
      date = as.Date(sprintf("%04d-%02d-01", year, (quarter - 1L) * 3L + 1L))
    ) |>
    dplyr::arrange(country_code, year, quarter)
}


#' Fetch annual real GDP growth forecasts from public IMF.RES/WEO/+ SDMX 3.0 API
#'
#' Intentionally omits `asOf` so the published October 2026 WEO edition is
#' always retrieved regardless of which QNEA snapshot vintage is selected.
fetch_public_imf_weo <- function(
  country_codes,
  forecast_years = FORECAST_YEARS,
  indicator      = c("NGDP_RPCH", "NGDP_R"),
  timeout_sec    = 90
) {
  indicator <- match.arg(indicator)
  f_yrs <- sort(as.integer(forecast_years))
  query_start_yr <- if (indicator == "NGDP_R") min(f_yrs) - 1L else min(f_yrs)

  codes_key <- paste(unique(country_codes), collapse = "+")
  url <- sprintf(
    "https://api.imf.org/external/sdmx/3.0/data/dataflow/IMF.RES/WEO/+/%s.%s.A",
    codes_key, indicator
  )
  q_params <- list(
    "c[TIME_PERIOD]" = sprintf("ge:%d-01-01+le:%d-12-31", query_start_yr, max(f_yrs)),
    attributes       = "dsd",
    detail           = "full"
  )

  resp <- httr::GET(
    url,
    query = q_params,
    httr::add_headers(Accept = "application/vnd.sdmx.data+csv;version=2.0.0;labels=id"),
    httr::timeout(timeout_sec)
  )
  if (httr::status_code(resp) != 200L) {
    stop(
      sprintf("IMF.RES/WEO request failed with HTTP %d (%s).", httr::status_code(resp), url),
      call. = FALSE
    )
  }

  txt <- httr::content(resp, as = "text", encoding = "UTF-8")
  raw <- readr::read_csv(
    I(txt),
    show_col_types = FALSE,
    col_types      = readr::cols(.default = readr::col_character())
  )

  required_cols <- c("COUNTRY", "TIME_PERIOD", "OBS_VALUE")
  if (!all(required_cols %in% names(raw))) {
    stop("IMF.RES/WEO response is missing expected SDMX CSV columns.", call. = FALSE)
  }

  structure_id <- if ("STRUCTURE_ID" %in% names(raw) && nrow(raw) > 0L) {
    paste(unique(stats::na.omit(raw$STRUCTURE_ID)), collapse = ", ")
  } else {
    "IMF.RES:WEO"
  }

  parsed <- raw |>
    dplyr::transmute(
      country_code = as.character(COUNTRY),
      year         = suppressWarnings(as.integer(substr(TIME_PERIOD, 1L, 4L))),
      obs_value    = suppressWarnings(as.numeric(OBS_VALUE))
    ) |>
    dplyr::filter(!is.na(year), is.finite(obs_value)) |>
    dplyr::arrange(country_code, year)

  if (indicator == "NGDP_RPCH") {
    forecasts <- parsed |>
      dplyr::filter(year %in% f_yrs, obs_value > -100) |>
      dplyr::transmute(country_code, year, ann_growth_pct = obs_value)
  } else {
    forecasts <- parsed |>
      dplyr::filter(obs_value > 0) |>
      dplyr::group_by(country_code) |>
      dplyr::arrange(year, .by_group = TRUE) |>
      dplyr::mutate(
        ann_growth_pct = dplyr::if_else(
          year - dplyr::lag(year, 1L) == 1L,
          100 * (obs_value / dplyr::lag(obs_value, 1L) - 1),
          NA_real_
        )
      ) |>
      dplyr::ungroup() |>
      dplyr::filter(year %in% f_yrs, is.finite(ann_growth_pct), ann_growth_pct > -100) |>
      dplyr::select(country_code, year, ann_growth_pct)
  }

  list(
    forecasts    = forecasts,
    structure_id = structure_id,
    indicator    = indicator
  )
}


#' Retain only candidate economies with complete WEO forecasts and valid QNEA data
filter_available_economies <- function(
  candidate_economies,
  q_panel,
  weo_forecasts,
  forecast_years = FORECAST_YEARS,
  fy_specs       = FISCAL_YEAR_SPECS
) {
  f_yrs <- sort(as.integer(forecast_years))
  first_fy <- min(f_yrs)

  retained_rows <- list()
  dropped_rows  <- list()

  for (cc in names(candidate_economies)) {
    cname <- unname(candidate_economies[[cc]])
    fy <- get_economy_fy_spec(cc, fy_specs)

    w_sub <- weo_forecasts |>
      dplyr::filter(country_code == cc, year %in% f_yrs, is.finite(ann_growth_pct), ann_growth_pct > -100)
    missing_yrs <- setdiff(f_yrs, w_sub$year)
    if (length(missing_yrs) > 0L) {
      dropped_rows[[length(dropped_rows) + 1L]] <- tibble::tibble(
        country_code = cc,
        country_name = cname,
        reason       = sprintf("Missing public WEO forecast (%s)", paste(missing_yrs, collapse = ", "))
      )
      next
    }

    q_sub <- q_panel |>
      dplyr::filter(country_code == cc) |>
      dplyr::arrange(year, quarter)
    if (nrow(q_sub) == 0L) {
      dropped_rows[[length(dropped_rows) + 1L]] <- tibble::tibble(
        country_code = cc,
        country_name = cname,
        reason       = "Absent in IMF.STA/QNEA"
      )
      next
    }

    q_idx_vec <- 4L * as.integer(q_sub$year) + as.integer(q_sub$quarter)
    prev_fy_fq4_idx <- fy_start_q_idx(first_fy, fy$fy_start_quarter, fy$fy_label_by) - 1L
    base_fq1_idx <- prev_fy_fq4_idx - 3L

    if (!(base_fq1_idx %in% q_idx_vec) || max(q_idx_vec) < prev_fy_fq4_idx) {
      dropped_rows[[length(dropped_rows) + 1L]] <- tibble::tibble(
        country_code = cc,
        country_name = cname,
        reason       = sprintf(
          "QNEA lacks required base/cutoff window (%s to %s)",
          q_idx_to_period(base_fq1_idx),
          q_idx_to_period(prev_fy_fq4_idx)
        )
      )
      next
    }

    k_obs <- max(q_idx_vec) - prev_fy_fq4_idx
    if (k_obs < 0L || k_obs > 3L) {
      dropped_rows[[length(dropped_rows) + 1L]] <- tibble::tibble(
        country_code = cc,
        country_name = cname,
        reason       = sprintf("Unsupported k_obs = %d (expected 0..3)", k_obs)
      )
      next
    }

    win_idx <- q_idx_vec[q_idx_vec >= base_fq1_idx]
    if (length(win_idx) >= 2L && any(diff(win_idx) != 1L)) {
      dropped_rows[[length(dropped_rows) + 1L]] <- tibble::tibble(
        country_code = cc,
        country_name = cname,
        reason       = "Non-contiguous QNEA quarters in forecast-anchor window"
      )
      next
    }

    retained_rows[[length(retained_rows) + 1L]] <- tibble::tibble(
      country_code     = cc,
      country_name     = cname,
      fy_start_quarter = fy$fy_start_quarter,
      fy_label_by      = fy$fy_label_by,
      last_obs_period  = q_sub$period[[nrow(q_sub)]],
      k_obs            = as.integer(k_obs)
    )
  }

  retained <- if (length(retained_rows) > 0L) {
    dplyr::bind_rows(retained_rows)
  } else {
    tibble::tibble(
      country_code = character(), country_name = character(),
      fy_start_quarter = integer(), fy_label_by = character(),
      last_obs_period = character(), k_obs = integer()
    )
  }

  dropped <- if (length(dropped_rows) > 0L) {
    dplyr::bind_rows(dropped_rows)
  } else {
    tibble::tibble(country_code = character(), country_name = character(), reason = character())
  }

  list(
    retained      = retained,
    dropped       = dropped,
    q_panel       = q_panel |> dplyr::filter(country_code %in% retained$country_code),
    weo_forecasts = weo_forecasts |> dplyr::filter(country_code %in% retained$country_code)
  )
}


# ==============================================================================
# 3. BENCHMARK & CROSS-COUNTRY TAU CALIBRATION (FY-AWARE)
# ==============================================================================

#' Compute benchmark tau on USA and scale across all retained economies by V_i / V_bench
calibrate_panel_tau <- function(
  retained_meta,
  q_panel,
  weo_forecasts,
  benchmark_economy = BENCHMARK_ECONOMY,
  us_sd_mult        = US_TARGET_Y1_ERR_SD_MULT,
  us_tau_override   = US_TAU_OVERRIDE,
  anchor_weight     = ANCHOR_WEIGHT,
  power             = TAU_POWER,
  multiplier_bounds = MULTIPLIER_BOUNDS,
  exclude_years     = EXCLUDE_YEARS
) {
  if (!(benchmark_economy %in% retained_meta$country_code)) {
    stop(
      sprintf("Benchmark economy '%s' is not present in the retained panel.", benchmark_economy),
      call. = FALSE
    )
  }

  b_row <- retained_meta |> dplyr::filter(country_code == benchmark_economy)
  b_full <- q_panel |>
    dplyr::filter(country_code == benchmark_economy) |>
    dplyr::arrange(year, quarter)

  b_q_sd <- b_full |>
    dplyr::mutate(
      q_idx   = 4L * as.integer(year) + as.integer(quarter),
      qoq_pct = dplyr::if_else(q_idx - dplyr::lag(q_idx, 1L) == 1L, 100 * (value / dplyr::lag(value, 1L) - 1), NA_real_)
    ) |>
    dplyr::filter(is.finite(qoq_pct), !(year %in% as.integer(exclude_years))) |>
    dplyr::pull(qoq_pct) |>
    stats::sd()

  if (!is.finite(b_q_sd) || b_q_sd <= 0) {
    stop("Failed to compute positive non-COVID quarterly SD for benchmark economy.", call. = FALSE)
  }

  target_y1_err_pp <- us_sd_mult * b_q_sd
  b_ann <- weo_forecasts |>
    dplyr::filter(country_code == benchmark_economy) |>
    dplyr::arrange(year) |>
    dplyr::select(year, ann_growth_pct)

  first_fy_b <- min(b_ann$year)
  base_yr_b <- floor((fy_start_q_idx(first_fy_b, b_row$fy_start_quarter[[1]], b_row$fy_label_by[[1]]) - 4L) / 4L)
  b_obs <- b_full |>
    dplyr::filter(year >= min(base_yr_b - 1L, 2024L)) |>
    dplyr::select(year, quarter, value)

  if (is.null(us_tau_override)) {
    bench_fit <- calibrate_benchmark_tau_by_y1_error(
      observed_q       = b_obs,
      annual_forecasts = b_ann,
      target_y1_err_pp = target_y1_err_pp,
      anchor_weight    = anchor_weight,
      interval         = c(1e-4, 10),
      fy_start_quarter = b_row$fy_start_quarter[[1]],
      fy_label_by      = b_row$fy_label_by[[1]]
    )
    tau_bench <- bench_fit$tau_bench
  } else {
    bench_fit <- NULL
    tau_bench <- as.numeric(us_tau_override)
  }

  # Compute volatility statistics using each economy's own fiscal calendar
  vol_tbl <- purrr::pmap_dfr(
    retained_meta |> dplyr::select(country_code, country_name, fy_start_quarter, fy_label_by, last_obs_period, k_obs),
    function(country_code, country_name, fy_start_quarter, fy_label_by, last_obs_period, k_obs) {
      sub_q <- q_panel |>
        dplyr::filter(country_code == !!country_code) |>
        dplyr::arrange(year, quarter) |>
        dplyr::select(year, quarter, value)
      stats_row <- compute_economy_volatility_stats(
        quarterly_history = sub_q,
        economy_col       = NULL,
        scale_method      = "mad",
        exclude_years     = exclude_years,
        fy_start_quarter  = fy_start_quarter,
        fy_label_by       = fy_label_by
      )
      dplyr::bind_cols(
        tibble::tibble(
          country_code     = country_code,
          country_name     = country_name,
          fy_start_quarter = fy_start_quarter,
          fy_label_by      = fy_label_by,
          last_obs_period  = last_obs_period,
          k_obs            = k_obs
        ),
        stats_row
      )
    }
  )

  v_bench <- vol_tbl$vol_ratio[vol_tbl$country_code == benchmark_economy]
  if (length(v_bench) != 1L || !is.finite(v_bench) || v_bench <= 0) {
    stop("Benchmark economy lacks a valid positive vol_ratio.", call. = FALSE)
  }

  lo_m <- as.numeric(multiplier_bounds[[1]])
  hi_m <- as.numeric(multiplier_bounds[[2]])

  calibration_tbl <- vol_tbl |>
    dplyr::mutate(
      fallback_used  = !is.finite(vol_ratio) | vol_ratio <= 0,
      rel_ratio      = dplyr::if_else(fallback_used, NA_real_, vol_ratio / v_bench),
      raw_multiplier = dplyr::if_else(fallback_used, NA_real_, rel_ratio^power),
      multiplier     = dplyr::if_else(fallback_used, 1, pmin(pmax(raw_multiplier, lo_m), hi_m)),
      was_clamped    = !fallback_used & (raw_multiplier < lo_m | raw_multiplier > hi_m),
      tau            = as.numeric(tau_bench) * multiplier,
      anchor_weight  = as.numeric(anchor_weight)
    )

  list(
    calibration_tbl  = calibration_tbl,
    bench_fit        = bench_fit,
    tau_bench        = tau_bench,
    target_y1_err_pp = target_y1_err_pp,
    us_sd_q          = b_q_sd
  )
}


# ==============================================================================
# 4. DISAGGREGATION RUNNER & OVERVIEW GRID PLOTS
# ==============================================================================

#' Run exact (tau = 0) and calibrated tau-KKT disaggregation for every retained economy
run_panel_disaggregation <- function(
  cal_tbl,
  q_panel,
  weo_forecasts,
  plot_start_year = PLOT_START_YEAR
) {
  exact_label <- "Exact linear (tau = 0)"
  cal_label   <- "Calibrated tau (w0 = 0)"

  q_export_list <- list()
  q_plot_list   <- list()
  ann_list      <- list()
  diag_list     <- list()

  for (i in seq_len(nrow(cal_tbl))) {
    row <- cal_tbl[i, , drop = FALSE]
    cc  <- row$country_code[[1]]
    fsq <- row$fy_start_quarter[[1]]
    flb <- row$fy_label_by[[1]]

    ann_i <- weo_forecasts |>
      dplyr::filter(country_code == cc) |>
      dplyr::arrange(year) |>
      dplyr::select(year, ann_growth_pct)

    first_fy <- min(ann_i$year)
    prev_fy_fq4_idx <- fy_start_q_idx(first_fy, fsq, flb) - 1L
    min_q_idx <- min(4L * (as.integer(plot_start_year) - 1L) + 1L, prev_fy_fq4_idx - 3L)

    obs_i <- q_panel |>
      dplyr::filter(country_code == cc) |>
      dplyr::mutate(q_idx = 4L * as.integer(year) + as.integer(quarter)) |>
      dplyr::filter(q_idx >= min_q_idx) |>
      dplyr::arrange(year, quarter) |>
      dplyr::select(year, quarter, value)

    fit_exact <- disaggregate_growth_tau_kkt(
      observed_q       = obs_i,
      annual_forecasts = ann_i,
      tau              = 0,
      anchor_weight    = 0,
      fy_start_quarter = fsq,
      fy_label_by      = flb
    )
    fit_cal <- disaggregate_growth_tau_kkt(
      observed_q       = obs_i,
      annual_forecasts = ann_i,
      tau              = row$tau[[1]],
      anchor_weight    = row$anchor_weight[[1]],
      fy_start_quarter = fsq,
      fy_label_by      = flb
    )

    fits <- list(fit_exact, fit_cal)
    labels <- c(exact_label, cal_label)

    # Full CSV export rows for both scenarios
    q_export_list[[cc]] <- purrr::map2_dfr(fits, labels, function(ft, lbl) {
      ft$quarterly |>
        dplyr::mutate(
          country_code     = cc,
          country_name     = row$country_name[[1]],
          fy_start_quarter = fsq,
          fy_label_by      = flb,
          scenario         = lbl,
          .before          = 1L
        )
    })

    # Plot series with bridge point at last observed quarter for gap-free lines
    obs_plot <- fit_cal$quarterly |>
      dplyr::filter(status == "observed", year >= as.integer(plot_start_year)) |>
      dplyr::transmute(country_code = cc, date, qoq_pct, series = "Observed")

    last_obs_row <- fit_cal$quarterly |>
      dplyr::filter(status == "observed") |>
      dplyr::slice_tail(n = 1L)
    cutoff_date <- last_obs_row$date[[1]]

    fcast_plot <- purrr::map2_dfr(fits, labels, function(ft, lbl) {
      bridge <- last_obs_row |>
        dplyr::transmute(country_code = cc, date, qoq_pct, series = lbl)
      fc <- ft$quarterly |>
        dplyr::filter(status == "forecast") |>
        dplyr::transmute(country_code = cc, date, qoq_pct, series = lbl)
      dplyr::bind_rows(bridge, fc)
    })

    q_plot_list[[cc]] <- dplyr::bind_rows(obs_plot, fcast_plot) |>
      dplyr::mutate(cutoff_date = cutoff_date)

    # Annual reconciliation rows
    ann_list[[cc]] <- purrr::map2_dfr(fits, labels, function(ft, lbl) {
      ft$annual_check |>
        dplyr::mutate(
          country_code     = cc,
          country_name     = row$country_name[[1]],
          fy_start_quarter = fsq,
          fy_label_by      = flb,
          scenario         = lbl,
          .before          = 1L
        )
    })

    # Diagnostic summary rows
    diag_list[[cc]] <- purrr::map2_dfr(fits, labels, function(ft, lbl) {
      d <- ft$diagnostics
      ac <- ft$annual_check
      outer_errs <- if (nrow(ac) >= 2L) abs(ac$total_error_pp[-1L]) else 0
      tibble::tibble(
        country_code      = cc,
        country_name      = row$country_name[[1]],
        fy_start_quarter  = fsq,
        fy_label_by       = flb,
        scenario          = lbl,
        k_obs             = as.integer(d$k_observed),
        last_obs_period   = row$last_obs_period[[1]],
        tau               = d$tau,
        rho_y1            = d$rho[[1]],
        rho_y2            = if (length(d$rho) >= 2L) d$rho[[2]] else NA_real_,
        rho_y3            = if (length(d$rho) >= 3L) d$rho[[3]] else NA_real_,
        anchor_weight     = d$anchor_weight,
        effective_df      = d$effective_df,
        sd_delta_qoq_pp   = d$sd_delta_qoq,
        y1_err_pp         = ac$total_error_pp[[1]],
        y2_err_pp         = if (nrow(ac) >= 2L) ac$total_error_pp[[2]] else NA_real_,
        y3_err_pp         = if (nrow(ac) >= 3L) ac$total_error_pp[[3]] else NA_real_,
        max_outer_err_pp  = max(outer_errs),
        vol_ratio         = row$vol_ratio[[1]],
        rel_ratio         = row$rel_ratio[[1]],
        multiplier        = row$multiplier[[1]],
        was_clamped       = isTRUE(row$was_clamped[[1]])
      )
    })
  }

  list(
    exact_label  = exact_label,
    cal_label    = cal_label,
    q_export_df  = dplyr::bind_rows(q_export_list),
    q_plot_df    = dplyr::bind_rows(q_plot_list),
    ann_df       = dplyr::bind_rows(ann_list),
    diag_df      = dplyr::bind_rows(diag_list)
  )
}


#' Clean publication theme for faceted overview grids
theme_public_grid <- function(base_size = 9.0) {
  ggplot2::theme_minimal(base_size = base_size) +
    ggplot2::theme(
      plot.title        = ggplot2::element_text(face = "bold", size = base_size + 4.0, colour = "#0F172A", margin = ggplot2::margin(b = 4)),
      plot.subtitle     = ggplot2::element_text(size = base_size + 0.8, colour = "#475569", margin = ggplot2::margin(b = 10)),
      plot.caption      = ggplot2::element_text(size = base_size - 0.8, colour = "#64748B", hjust = 0, margin = ggplot2::margin(t = 8)),
      plot.margin       = ggplot2::margin(14, 16, 12, 14),
      legend.position   = "top",
      legend.justification = "left",
      legend.text       = ggplot2::element_text(size = base_size + 0.2, colour = "#1E293B"),
      legend.key.width  = grid::unit(1.4, "lines"),
      strip.background  = ggplot2::element_rect(fill = "#F1F5F9", colour = NA),
      strip.text        = ggplot2::element_text(face = "bold", size = base_size - 0.2, colour = "#0F172A", margin = ggplot2::margin(t = 3, b = 3)),
      panel.grid.minor  = ggplot2::element_blank(),
      panel.grid.major  = ggplot2::element_line(colour = "#E2E8F0", linewidth = 0.35),
      panel.spacing     = grid::unit(0.7, "lines"),
      axis.text         = ggplot2::element_text(colour = "#334155", size = base_size - 0.6),
      axis.title.y      = ggplot2::element_text(colour = "#334155", size = base_size + 0.2, margin = ggplot2::margin(r = 8))
    )
}


#' Build quarterly paths grid and annual reconciliation grid ggplot objects
build_overview_grids <- function(
  results,
  cal_out,
  retained_meta,
  dropped_meta,
  vintage_cfg,
  weo_meta,
  benchmark_economy = BENCHMARK_ECONOMY,
  plot_start_year   = PLOT_START_YEAR,
  forecast_years    = FORECAST_YEARS
) {
  cal_tbl <- cal_out$calibration_tbl
  n_econs <- nrow(retained_meta)
  exact_lbl <- results$exact_label
  cal_lbl   <- results$cal_label

  b_diag <- results$diag_df |>
    dplyr::filter(country_code == benchmark_economy, scenario == cal_lbl)
  b_tau <- b_diag$tau[[1]]
  b_k   <- b_diag$k_obs[[1]]
  b_err <- abs(b_diag$y1_err_pp[[1]])

  facet_levels <- cal_tbl |>
    dplyr::arrange(dplyr::desc(tau), country_code) |>
    dplyr::mutate(
      code_tag = dplyr::if_else(fy_start_quarter != 1L, paste0(country_code, "*"), country_code),
      flbl     = sprintf("%s (tau=%.3f, k=%d)", code_tag, tau, k_obs)
    )

  # Build caption summarizing dropped economies and fiscal-year footnote
  dropped_note <- if (nrow(dropped_meta) == 0L) {
    sprintf("All %d candidate QNEA economies retained via public IMF.RES/WEO %s.", n_econs, weo_meta$indicator)
  } else {
    dropped_items <- sprintf("%s (%s)", dropped_meta$country_code, dropped_meta$reason)
    sprintf("Dropped (%d): %s.", nrow(dropped_meta), paste(dropped_items, collapse = "; "))
  }
  has_fy <- any(retained_meta$fy_start_quarter != 1L)
  fy_note <- if (has_fy) {
    " *IND uses April-March fiscal years (WEO 2026 = FY2026-27; forecast extends to 2029-Q1)."
  } else {
    ""
  }
  q_caption <- paste0(
    "Source: IMF public SDMX 3.0 API (IMF.STA/QNEA & ", weo_meta$structure_id, ", ", weo_meta$indicator, "). ",
    dropped_note, fy_note
  )
  a_caption <- paste0(
    "Free y-scales accommodate differing growth ranges across economies. ",
    dropped_note, fy_note
  )

  # --- Grid 1: Quarterly Paths Grid ---
  q_grid_df <- results$q_plot_df |>
    dplyr::left_join(facet_levels |> dplyr::select(country_code, flbl), by = "country_code") |>
    dplyr::mutate(
      flbl   = factor(flbl, levels = facet_levels$flbl),
      series = factor(series, levels = c("Observed", exact_lbl, cal_lbl))
    )
  cut_grid_df <- q_grid_df |> dplyr::distinct(flbl, cutoff_date)

  g_quarterly <- ggplot2::ggplot(
    q_grid_df,
    ggplot2::aes(x = date, y = qoq_pct, colour = series, linetype = series)
  ) +
    ggplot2::geom_vline(
      data      = cut_grid_df,
      ggplot2::aes(xintercept = cutoff_date),
      colour    = "#64748B",
      linetype  = "dotted",
      linewidth = 0.45
    ) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey80", linewidth = 0.3) +
    ggplot2::geom_line(linewidth = 0.65) +
    ggplot2::facet_wrap(~ flbl, ncol = 4L, scales = "free_y") +
    ggplot2::scale_colour_manual(
      values = stats::setNames(c("#111827", "#B91C1C", "#009E73"), c("Observed", exact_lbl, cal_lbl)),
      name   = NULL
    ) +
    ggplot2::scale_linetype_manual(
      values = stats::setNames(c("solid", "22", "solid"), c("Observed", exact_lbl, cal_lbl)),
      name   = NULL
    ) +
    ggplot2::scale_y_continuous(labels = function(x) sprintf("%.1f%%", x)) +
    ggplot2::scale_x_date(date_breaks = "1 year", date_labels = "%Y") +
    ggplot2::labs(
      title    = sprintf(
        "%d Public-WEO Economies — Quarterly Real GDP Growth Paths (%d–%d)",
        n_econs, as.integer(plot_start_year), max(forecast_years)
      ),
      subtitle = sprintf(
        "%s | %s (%s) | %s k=%d Y1 err=%.4f pp (tau=%.4f, w0=0; exact Y3, Y2 if k<=1)",
        vintage_cfg$label, weo_meta$structure_id, weo_meta$indicator,
        benchmark_economy, b_k, b_err, b_tau
      ),
      x        = NULL,
      y        = "Quarter-on-quarter growth (%, non-annualized)",
      caption  = q_caption
    ) +
    theme_public_grid(base_size = 9.0)

  # --- Grid 2: Annual Reconciliation Grid ---
  tgt_df <- results$ann_df |>
    dplyr::filter(scenario == cal_lbl) |>
    dplyr::transmute(country_code, year = factor(year), series = "IMF WEO Target", val = target_ann_pct)
  rec_df <- results$ann_df |>
    dplyr::transmute(country_code, year = factor(year), series = scenario, val = true_ann_pct)

  a_grid_df <- dplyr::bind_rows(tgt_df, rec_df) |>
    dplyr::left_join(facet_levels |> dplyr::select(country_code, flbl), by = "country_code") |>
    dplyr::mutate(
      flbl   = factor(flbl, levels = facet_levels$flbl),
      series = factor(series, levels = c("IMF WEO Target", exact_lbl, cal_lbl))
    )

  g_annual <- ggplot2::ggplot(a_grid_df, ggplot2::aes(x = year, y = val, fill = series)) +
    ggplot2::geom_hline(yintercept = 0, colour = "#334155", linewidth = 0.35) +
    ggplot2::geom_col(position = ggplot2::position_dodge(width = 0.78), width = 0.70, alpha = 0.92) +
    ggplot2::facet_wrap(~ flbl, ncol = 4L, scales = "free_y") +
    ggplot2::scale_fill_manual(
      values = stats::setNames(c("#111827", "#B91C1C", "#009E73"), c("IMF WEO Target", exact_lbl, cal_lbl)),
      name   = NULL
    ) +
    ggplot2::scale_y_continuous(
      labels = function(x) sprintf("%.1f%%", x),
      expand = ggplot2::expansion(mult = c(0.08, 0.14))
    ) +
    ggplot2::labs(
      title    = sprintf(
        "%d Public-WEO Economies — Annual Growth Reconciliation (%d–%d)",
        n_econs, min(forecast_years), max(forecast_years)
      ),
      subtitle = sprintf(
        "IMF WEO Target vs. True Implied Annual Growth | %s | %s tau=%.4f, w0=0 (exact Y3)",
        vintage_cfg$label, benchmark_economy, b_tau
      ),
      x        = NULL,
      y        = "Annual-average growth (%)",
      caption  = a_caption
    ) +
    theme_public_grid(base_size = 9.0)

  list(g_quarterly = g_quarterly, g_annual = g_annual)
}


# ==============================================================================
# 5. MAIN EXECUTION RUNNER
# ==============================================================================

run_imf_public_example <- function(
  vintage_mode        = VINTAGE_MODE,
  weo_indicator       = WEO_INDICATOR,
  candidate_economies = CANDIDATE_ECONOMIES,
  forecast_years      = FORECAST_YEARS,
  output_dir          = OUTPUT_DIR,
  plot_dpi            = PLOT_DPI
) {
  vintage_cfg <- resolve_vintage_config(vintage_mode)
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  png_dev <- if (requireNamespace("ragg", quietly = TRUE)) ragg::agg_png else "png"

  cat("==============================================================================\n")
  cat("IMF Public SDMX 3.0 API: Annual-to-Quarterly GDP Growth Disaggregation\n")
  cat(sprintf("  %s\n", vintage_cfg$label))
  cat(sprintf("  WEO indicator: %s | Forecast years: %d-%d | w0 = %.2f\n",
              weo_indicator, min(forecast_years), max(forecast_years), ANCHOR_WEIGHT))
  cat("==============================================================================\n\n")

  cat("1/5 Fetching quarterly SA real GDP from public IMF.STA/QNEA/+...\n")
  q_raw <- fetch_public_imf_qnea(
    country_codes = names(candidate_economies),
    start_period  = QNEA_START_PERIOD,
    end_period    = QNEA_END_PERIOD,
    as_of         = vintage_cfg$qnea_as_of
  )
  cat(sprintf("    Retrieved %d observations across %d economies.\n",
              nrow(q_raw), dplyr::n_distinct(q_raw$country_code)))

  cat(sprintf("2/5 Fetching annual forecasts (%s) from public IMF.RES/WEO/+...\n", weo_indicator))
  weo_meta <- fetch_public_imf_weo(
    country_codes  = names(candidate_economies),
    forecast_years = forecast_years,
    indicator      = weo_indicator
  )
  cat(sprintf("    Retrieved %d forecast rows (%s) across %d economies.\n",
              nrow(weo_meta$forecasts), weo_meta$structure_id,
              dplyr::n_distinct(weo_meta$forecasts$country_code)))

  filtered <- filter_available_economies(
    candidate_economies = candidate_economies,
    q_panel             = q_raw,
    weo_forecasts       = weo_meta$forecasts,
    forecast_years      = forecast_years
  )
  cat(sprintf("    Retained %d / %d candidate economies.\n",
              nrow(filtered$retained), length(candidate_economies)))
  if (nrow(filtered$dropped) > 0L) {
    cat("    Dropped economies:\n")
    for (i in seq_len(nrow(filtered$dropped))) {
      cat(sprintf("      - %s (%s): %s\n",
                  filtered$dropped$country_code[[i]],
                  filtered$dropped$country_name[[i]],
                  filtered$dropped$reason[[i]]))
    }
  }

  cat(sprintf("\n3/5 Calibrating tau (benchmark: %s, target = %.2f x non-COVID SD)...\n",
              BENCHMARK_ECONOMY, US_TARGET_Y1_ERR_SD_MULT))
  cal_out <- calibrate_panel_tau(
    retained_meta = filtered$retained,
    q_panel       = filtered$q_panel,
    weo_forecasts = filtered$weo_forecasts
  )
  cat(sprintf("    %s non-COVID SD(q/q) = %.4f pp | target max |Y1 err| = %.4f pp | tau_%s = %.6f\n",
              BENCHMARK_ECONOMY, cal_out$us_sd_q, cal_out$target_y1_err_pp,
              BENCHMARK_ECONOMY, cal_out$tau_bench))

  cat("4/5 Running exact (tau = 0) and calibrated tau-KKT disaggregation...\n")
  results <- run_panel_disaggregation(
    cal_tbl       = cal_out$calibration_tbl,
    q_panel       = filtered$q_panel,
    weo_forecasts = filtered$weo_forecasts
  )

  cat("5/5 Saving quarterly paths grid, annual reconciliation grid, and CSVs...\n")
  grids <- build_overview_grids(
    results       = results,
    cal_out       = cal_out,
    retained_meta = filtered$retained,
    dropped_meta  = filtered$dropped,
    vintage_cfg   = vintage_cfg,
    weo_meta      = weo_meta
  )

  n_rows_grid <- ceiling(nrow(filtered$retained) / 4L)
  grid_height <- max(5.5, 2.3 * n_rows_grid)
  slug <- vintage_cfg$slug

  q_png_path    <- file.path(output_dir, sprintf("01_quarterly_paths_grid_%s.png", slug))
  a_png_path    <- file.path(output_dir, sprintf("02_annual_reconciliation_grid_%s.png", slug))
  q_csv_path    <- file.path(output_dir, sprintf("quarterly_growth_forecasts_%s.csv", slug))
  a_csv_path    <- file.path(output_dir, sprintf("annual_reconciliation_%s.csv", slug))
  cal_csv_path  <- file.path(output_dir, sprintf("calibration_summary_%s.csv", slug))

  ggplot2::ggsave(q_png_path, grids$g_quarterly, device = png_dev, width = 15.0, height = grid_height, dpi = plot_dpi, bg = "white")
  ggplot2::ggsave(a_png_path, grids$g_annual,    device = png_dev, width = 15.0, height = grid_height, dpi = plot_dpi, bg = "white")

  readr::write_csv(results$q_export_df, q_csv_path, na = "")
  readr::write_csv(results$ann_df,      a_csv_path, na = "")
  readr::write_csv(
    results$diag_df |> dplyr::filter(scenario == results$cal_label),
    cal_csv_path,
    na = ""
  )

  cat("\nCalibration & Annual-Error Summary (Calibrated tau, w0 = 0):\n")
  print(
    results$diag_df |>
      dplyr::filter(scenario == results$cal_label) |>
      dplyr::arrange(dplyr::desc(tau), country_code) |>
      dplyr::mutate(
        dplyr::across(c(tau, rho_y1, rho_y2, effective_df, sd_delta_qoq_pp, y1_err_pp, y2_err_pp, y3_err_pp), ~ round(.x, 4))
      ) |>
      dplyr::select(country_code, fy_start_quarter, k_obs, last_obs_period, tau, rho_y1, rho_y2, effective_df, y1_err_pp, y2_err_pp, y3_err_pp) |>
      as.data.frame(),
    row.names = FALSE
  )

  cat(sprintf("\nOutputs saved to: %s\n", output_dir))
  cat(sprintf("  - %s\n  - %s\n  - %s\n  - %s\n  - %s\n",
              basename(q_png_path), basename(a_png_path),
              basename(q_csv_path), basename(a_csv_path), basename(cal_csv_path)))
  cat("==============================================================================\n")

  invisible(list(
    vintage_cfg = vintage_cfg,
    weo_meta    = weo_meta,
    retained    = filtered$retained,
    dropped     = filtered$dropped,
    cal_out     = cal_out,
    results     = results,
    grids       = grids,
    paths       = list(
      q_png   = q_png_path,
      a_png   = a_png_path,
      q_csv   = q_csv_path,
      a_csv   = a_csv_path,
      cal_csv = cal_csv_path
    )
  ))
}


if (!isTRUE(getOption("imf_public_example.skip_main")) && sys.nframe() == 0L) {
  cli_args <- commandArgs(trailingOnly = TRUE)
  selected_mode <- if (length(cli_args) >= 1L && nzchar(cli_args[[1]])) cli_args[[1]] else VINTAGE_MODE
  run_imf_public_example(vintage_mode = selected_mode)
}
