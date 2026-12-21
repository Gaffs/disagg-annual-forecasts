# ==============================================================================
# Example: India Quarterly GDP Disaggregation with RBI Financial-Year Forecasts
# ==============================================================================
# Demonstrates automated data-driven parameter calibration (`calibrate_disagg_params()`
# and `tau = "auto", anchor_weight = "auto"`) with `disaggregate_growth_tau_kkt()`
# on a non-calendar financial year (April-March: `fy_start_quarter = 2L`).
#
# Data sources (fully self-contained / offline):
#   1. Quarterly SA real GDP (`2004-Q2` to `2026-Q3`, i.e. `FY2004-05 Q1` to
#      `FY2026-27 Q2`, giving 90 historical quarters for automated calibration
#      and k = 2 observed fiscal quarters of `FY2026-27`):
#      Embedded snapshot from IMF.STA/QNEA (`IND`, domestic currency base units).
#   2. Reserve Bank of India (RBI) real GDP growth projections (April-March FY):
#      - FY2026-27: 7.5% (64th MPC Resolution, December 2-4, 2026;
#                         https://www.rbi.org.in/)
#      - FY2027-28: 7.0% (October 2026 Monetary Policy Report structural model
#                         baseline; note Dec 2026 RBI SPF median is 7.1%)
#   3. RBI published quarterly y/y projections (Dec 2-4, 2026 MPC statement,
#      overlaid for reference in Panel B of the chart):
#      - Q3 FY2026-27 (Oct-Dec 2026): 7.5%
#      - Q4 FY2026-27 (Jan-Mar 2027): 7.1%
#      - Q1 FY2027-28 (Apr-Jun 2027): 7.2%
#      - Q2 FY2027-28 (Jul-Sep 2027): 7.3%
#
# Outputs written to `output/india_rbi_fy_example/`:
#   - india_rbi_fy27_fy28_calibration_summary.csv
#   - india_rbi_fy27_fy28_quarterly_forecasts.csv
#   - india_rbi_fy27_fy28_annual_reconciliation.csv
#   - india_rbi_fy27_fy28_disaggregation.png
#
# Prerequisites (run once in your R console):
#   install.packages("tidyverse")
#
# Run from the repository root with:
#   Rscript example_india_rbi_fy_disaggregation.R
# ==============================================================================

library(tidyverse)

source("disaggregate_growth_tau_kkt.R", local = FALSE)

OUTPUT_DIR <- file.path(getwd(), "output", "india_rbi_fy_example")
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)
PLOT_START_DATE <- as.Date("2024-04-01") # Zoom chart to FY2024-25 Q1 onward


# ==============================================================================
# 1. INPUT DATA (HISTORICAL SA REAL GDP + HARD-CODED RBI FY PROJECTIONS)
# ==============================================================================

# Embedded IMF.STA/QNEA snapshot for India (SA real GDP, base units, 2004-Q2 to 2026-Q3)
india_obs <- tibble::tibble(
  year = c(
    2004L, 2004L, 2004L, 2005L, 2005L, 2005L, 2005L, 2006L, 2006L, 2006L, 2006L,
    2007L, 2007L, 2007L, 2007L, 2008L, 2008L, 2008L, 2008L, 2009L, 2009L, 2009L,
    2009L, 2010L, 2010L, 2010L, 2010L, 2011L, 2011L, 2011L, 2011L, 2012L, 2012L,
    2012L, 2012L, 2013L, 2013L, 2013L, 2013L, 2014L, 2014L, 2014L, 2014L, 2015L,
    2015L, 2015L, 2015L, 2016L, 2016L, 2016L, 2016L, 2017L, 2017L, 2017L, 2017L,
    2018L, 2018L, 2018L, 2018L, 2019L, 2019L, 2019L, 2019L, 2020L, 2020L, 2020L,
    2020L, 2021L, 2021L, 2021L, 2021L, 2022L, 2022L, 2022L, 2022L, 2023L, 2023L,
    2023L, 2023L, 2024L, 2024L, 2024L, 2024L, 2025L, 2025L, 2025L, 2025L, 2026L,
    2026L, 2026L
  ),
  quarter = c(
    2L, 3L, 4L, 1L, 2L, 3L, 4L, 1L, 2L, 3L, 4L, 1L, 2L, 3L, 4L, 1L, 2L, 3L, 4L,
    1L, 2L, 3L, 4L, 1L, 2L, 3L, 4L, 1L, 2L, 3L, 4L, 1L, 2L, 3L, 4L, 1L, 2L, 3L,
    4L, 1L, 2L, 3L, 4L, 1L, 2L, 3L, 4L, 1L, 2L, 3L, 4L, 1L, 2L, 3L, 4L, 1L, 2L,
    3L, 4L, 1L, 2L, 3L, 4L, 1L, 2L, 3L, 4L, 1L, 2L, 3L, 4L, 1L, 2L, 3L, 4L, 1L,
    2L, 3L, 4L, 1L, 2L, 3L, 4L, 1L, 2L, 3L, 4L, 1L, 2L, 3L
  ),
  value = c(
    19569642300000.00, 20010808600000.00, 20442450200000.00, 20871153400000.00,
    21369308900000.00, 21814743600000.00, 22342106700000.00, 22878827800000.00,
    23008007900000.00, 23977443800000.00, 24537135200000.00, 25072189100000.00,
    25519215900000.00, 25981749100000.00, 27276390700000.00, 27285013200000.00,
    27401238000000.00, 27543132600000.00, 27848232000000.00, 27396602200000.00,
    28807839600000.00, 29512735200000.00, 30200070100000.00, 31012437700000.00,
    31809158500000.00, 32574857600000.00, 33356469100000.00, 34056526900000.00,
    34701521700000.00, 34309307000000.00, 34899644600000.00, 35424376600000.00,
    35956655300000.00, 36484209700000.00, 36948456800000.00, 37548190100000.00,
    38088879300000.00, 38689335900000.00, 39480971500000.00, 40061888600000.00,
    40877488400000.00, 41628190100000.00, 42298434700000.00, 43100686500000.00,
    43943121000000.00, 44771234300000.00, 45786927800000.00, 46829595300000.00,
    47801025400000.00, 48963859000000.00, 49819033400000.00, 49718233800000.00,
    50932313500000.00, 51918830200000.00, 52958977600000.00, 53831503100000.00,
    54662978100000.00, 55457404600000.00, 56201866200000.00, 56849372400000.00,
    57386503100000.00, 57853003600000.00, 58172395100000.00, 58399633100000.00,
    44115005600000.00, 55041413800000.00, 59331404800000.00, 59930275200000.00,
    54072899500000.00, 61137535600000.00, 61805773300000.00, 62565719900000.00,
    63362081300000.00, 64027815300000.00, 66784445500000.00, 67595667900000.00,
    68494406300000.00, 69628185300000.00, 70788622700000.00, 72032355600000.00,
    73348423900000.00, 74539623700000.00, 76008647500000.00, 77257585000000.00,
    78794904800000.00, 80391072800000.00, 81888402700000.00, 83626619700000.00,
    85208096200000.00, 86884632200000.00
  )
)
data_source <- "Embedded IMF.STA/QNEA snapshot (IND, SA real GDP, 2004-Q2 to 2026-Q3)"

# Hard-coded RBI FY real GDP growth projections (labeled by ending calendar year)
rbi_fy_end <- tibble::tibble(
  year           = c(2027L, 2028L),
  ann_growth_pct = c(7.5,   7.0)
)

# Equivalent projections labeled by starting calendar year (for parity check)
rbi_fy_start <- tibble::tibble(
  year           = c(2026L, 2027L),
  ann_growth_pct = c(7.5,   7.0)
)

# RBI published quarterly y/y projections (Dec 2-4, 2026 MPC statement)
rbi_q_yoy <- tibble::tibble(
  year      = c(2026L, 2027L, 2027L, 2027L),
  quarter   = c(4L,    1L,    2L,    3L),
  fy_period = c("FY2026-27 Q3", "FY2026-27 Q4", "FY2027-28 Q1", "FY2027-28 Q2"),
  date      = as.Date(c("2026-10-01", "2027-01-01", "2027-04-01", "2027-07-01")),
  rbi_yoy   = c(7.5, 7.1, 7.2, 7.3)
)


# ==============================================================================
# 2. AUTOMATED DATA-DRIVEN CALIBRATION & APRIL-MARCH FY DISAGGREGATION (k = 2)
# ==============================================================================

# Automatically estimate India's irregular-to-cyclical variance ratio (eta_irreg)
# and quarterly persistence (acf1_q) from historical quarterly GDP (2020-21 masked)
ind_cal <- calibrate_disagg_params(
  quarterly_history = india_obs,
  exclude_years     = c(2020L, 2021L)
)
tau_auto <- ind_cal$tau[[1L]]
w0_auto  <- ind_cal$anchor_weight[[1L]]
d2_auto  <- ind_cal$lambda_d2[[1L]]

auto_label  <- sprintf("Auto-calibrated (tau = %.3f, w0 = %.2f)", tau_auto, w0_auto)
def_label   <- "Fixed default (tau = 0.050, w0 = 0.35)"
exact_label <- "Exact KKT-SQP (tau = 0.000)"

fit_exact <- disaggregate_growth_tau_kkt(
  observed_q       = india_obs,
  annual_forecasts = rbi_fy_end,
  tau              = 0,
  anchor_weight    = w0_auto,
  lambda_d2        = d2_auto,
  fy_start_quarter = 2L,
  fy_label_by      = "end"
)

# Equivalently: disaggregate_growth_tau_kkt(..., tau = "auto", anchor_weight = "auto")
fit_auto <- disaggregate_growth_tau_kkt(
  observed_q       = india_obs,
  annual_forecasts = rbi_fy_end,
  tau              = "auto",
  anchor_weight    = "auto",
  lambda_d2        = d2_auto,
  fy_start_quarter = 2L,
  fy_label_by      = "end"
)

fit_default <- disaggregate_growth_tau_kkt(
  observed_q       = india_obs,
  annual_forecasts = rbi_fy_end,
  tau              = 0.05,
  anchor_weight    = 0.35,
  lambda_d2        = 1.0,
  fy_start_quarter = 2L,
  fy_label_by      = "end"
)

fits <- stats::setNames(list(fit_exact, fit_default, fit_auto), c(exact_label, def_label, auto_label))

# Verify fy_label_by = "end" vs "start" produce identical auto-calibrated forecasts
fit_start <- disaggregate_growth_tau_kkt(
  observed_q       = india_obs,
  annual_forecasts = rbi_fy_start,
  tau              = "auto",
  anchor_weight    = "auto",
  fy_start_quarter = 2L,
  fy_label_by      = "start"
)
label_diff <- max(abs(fit_auto$quarterly$qoq_pct - fit_start$quarterly$qoq_pct), na.rm = TRUE)


# ==============================================================================
# 3. EXPORT TABLES & CONSOLE SUMMARY
# ==============================================================================

all_q <- purrr::imap_dfr(fits, function(f, lbl) {
  f$quarterly |>
    dplyr::mutate(
      scenario      = lbl,
      tau           = f$diagnostics$tau,
      anchor_weight = f$diagnostics$anchor_weight,
      .before       = 1
    )
}) |>
  dplyr::left_join(rbi_q_yoy |> dplyr::select(year, quarter, rbi_yoy), by = c("year", "quarter"))

all_ann <- purrr::imap_dfr(fits, function(f, lbl) {
  f$annual_check |>
    dplyr::mutate(
      scenario      = lbl,
      tau           = f$diagnostics$tau,
      anchor_weight = f$diagnostics$anchor_weight,
      effective_df  = f$diagnostics$effective_df,
      .before       = 1
    )
})

readr::write_csv(ind_cal, file.path(OUTPUT_DIR, "india_rbi_fy27_fy28_calibration_summary.csv"), na = "")
readr::write_csv(all_q,   file.path(OUTPUT_DIR, "india_rbi_fy27_fy28_quarterly_forecasts.csv"), na = "")
readr::write_csv(all_ann, file.path(OUTPUT_DIR, "india_rbi_fy27_fy28_annual_reconciliation.csv"), na = "")

cat("====================================================================\n")
cat("India Real GDP Disaggregation — RBI FY2026-27 & FY2027-28 Forecasts\n")
cat("====================================================================\n")
cat(sprintf("Quarterly source : %s\n", data_source))
cat(sprintf("Fiscal alignment : April-March (fy_start_quarter = 2, k = %d of FY2026-27)\n", fit_auto$diagnostics$k_observed))
cat(sprintf(
  "Auto-calibration : n_q = %d | eta_irreg = %.3f | acf1_q = %.3f -> tau = %.4f, w0 = %.4f, lambda_d2 = %.1f\n",
  ind_cal$n_q_obs[[1L]], ind_cal$eta_irreg[[1L]], ind_cal$acf1_q[[1L]], tau_auto, w0_auto, d2_auto
))
cat(sprintf("Label parity chk : max |q/q diff| ('end' vs 'start') = %.2e pp\n\n", label_diff))

cat("Annual FY reconciliation:\n")
print(
  all_ann |>
    dplyr::mutate(dplyr::across(c(tau, anchor_weight, target_ann_pct, true_ann_pct, total_error_pp, effective_df), ~ round(.x, 4))) |>
    dplyr::select(scenario, fy_label, tau, anchor_weight, effective_df, target_ann_pct, true_ann_pct, total_error_pp) |>
    as.data.frame(),
  row.names = FALSE
)

cat("\nForecast quarters (Auto-calibrated vs. Exact tau = 0 and RBI published y/y):\n")
q_cmp <- fit_auto$quarterly |>
  dplyr::filter(status == "forecast") |>
  dplyr::select(period, fy_period, qoq_auto = qoq_pct, yoy_auto = yoy_pct) |>
  dplyr::left_join(
    fit_exact$quarterly |>
      dplyr::filter(status == "forecast") |>
      dplyr::select(period, qoq_exact = qoq_pct, yoy_exact = yoy_pct),
    by = "period"
  ) |>
  dplyr::left_join(rbi_q_yoy |> dplyr::mutate(period = sprintf("%d-Q%d", year, quarter)) |> dplyr::select(period, rbi_yoy), by = "period") |>
  dplyr::mutate(dplyr::across(c(qoq_exact, qoq_auto, yoy_exact, yoy_auto), ~ round(.x, 2)))
print(as.data.frame(q_cmp), row.names = FALSE)


# ==============================================================================
# 4. TWO-PANEL DIAGNOSTIC PLOT (q/q & y/y WITH RBI QUARTERLY OVERLAY)
# ==============================================================================

plot_scens <- c(exact_label, def_label, auto_label)
last_obs_date <- as.Date("2026-07-01") # 2026-Q3 / FY2026-27 Q2

obs_plot <- fit_auto$quarterly |>
  dplyr::filter(status == "observed", !is.na(qoq_pct), date >= PLOT_START_DATE) |>
  dplyr::mutate(series = "Observed actual")

fcast_plot <- all_q |>
  dplyr::filter(scenario %in% plot_scens, date >= last_obs_date) |>
  dplyr::mutate(series = scenario)

panel_levels <- c(
  "Quarter-on-quarter growth (%, non-annualized)",
  "Year-on-year growth (%) vs. RBI published quarterly projections"
)

line_df <- dplyr::bind_rows(
  dplyr::bind_rows(obs_plot, fcast_plot) |>
    dplyr::transmute(date, series, value = qoq_pct, panel = panel_levels[[1]]),
  dplyr::bind_rows(obs_plot, fcast_plot) |>
    dplyr::filter(!is.na(yoy_pct)) |>
    dplyr::transmute(date, series, value = yoy_pct, panel = panel_levels[[2]])
) |>
  dplyr::mutate(
    panel  = factor(panel, levels = panel_levels),
    series = factor(series, levels = c("Observed actual", plot_scens))
  )

rbi_pts <- rbi_q_yoy |>
  dplyr::mutate(
    panel = factor(panel_levels[[2]], levels = panel_levels),
    lbl   = sprintf("%.1f%%", rbi_yoy)
  )

col_map <- stats::setNames(
  c("#111827", "#B91C1C", "#0284C7", "#059669"),
  c("Observed actual", exact_label, def_label, auto_label)
)
lty_map <- stats::setNames(
  c("solid", "22", "solid", "solid"),
  c("Observed actual", exact_label, def_label, auto_label)
)

p <- ggplot2::ggplot(line_df, ggplot2::aes(x = date, y = value, colour = series, linetype = series)) +
  ggplot2::geom_vline(xintercept = last_obs_date, colour = "#475569", linetype = "dotted", linewidth = 0.6) +
  ggplot2::geom_line(linewidth = 0.85) +
  ggplot2::geom_point(size = 1.6, show.legend = FALSE) +
  ggplot2::geom_point(
    data        = rbi_pts,
    ggplot2::aes(x = date, y = rbi_yoy, shape = "RBI quarterly y/y (Dec 2026 MPC)"),
    inherit.aes = FALSE,
    size        = 3.4, stroke = 1.0, colour = "#7C2D12", fill = "#FEF3C7"
  ) +
  ggplot2::geom_text(
    data        = rbi_pts,
    ggplot2::aes(x = date, y = rbi_yoy, label = lbl),
    inherit.aes = FALSE,
    vjust       = -1.25, size = 2.8, fontface = "bold", colour = "#7C2D12"
  ) +
  ggplot2::facet_wrap(~ panel, ncol = 1L, scales = "free_y") +
  ggplot2::scale_colour_manual(values = col_map, name = NULL) +
  ggplot2::scale_linetype_manual(values = lty_map, name = NULL) +
  ggplot2::scale_shape_manual(values = c("RBI quarterly y/y (Dec 2026 MPC)" = 23), name = NULL) +
  ggplot2::scale_x_date(
    date_breaks = "3 months",
    date_labels = "%Y-%b"
  ) +
  ggplot2::scale_y_continuous(
    labels = function(x) sprintf("%.1f%%", x),
    expand = ggplot2::expansion(mult = c(0.10, 0.22))
  ) +
  ggplot2::guides(
    colour   = ggplot2::guide_legend(nrow = 2, byrow = TRUE, order = 1),
    linetype = ggplot2::guide_legend(nrow = 2, byrow = TRUE, order = 1),
    shape    = ggplot2::guide_legend(order = 2)
  ) +
  ggplot2::labs(
    title    = "India Real GDP Disaggregation — Automated Data-Driven Calibration (April–March FY)",
    subtitle = sprintf(
      "RBI FY2026-27 = 7.5%%, FY2027-28 = 7.0%% | Auto-calibrated from QNEA 2004-2026: tau = %.4f, w0 = %.2f, k = 2",
      tau_auto, w0_auto
    ),
    x        = NULL,
    y        = "Growth rate (%)",
    caption  = paste0(
      "Calibration history: IMF.STA/QNEA SA real GDP (2004-Q2 to 2026-Q3, 2020-21 masked in Kalman MLE; chart zoomed to FY2024-25 Q1+).\n",
      "Note: RBI publishes NSA y/y growth while the series shown is SA real GDP; hollow diamonds indicate published RBI quarterly y/y projections."
    )
  ) +
  ggplot2::theme_minimal(base_size = 10.5) +
  ggplot2::theme(
    plot.background      = ggplot2::element_rect(fill = "white", colour = NA),
    panel.background     = ggplot2::element_rect(fill = "white", colour = NA),
    panel.grid.minor     = ggplot2::element_blank(),
    panel.grid.major     = ggplot2::element_line(colour = "#E2E8F0", linewidth = 0.4),
    strip.background     = ggplot2::element_rect(fill = "#F1F5F9", colour = NA),
    strip.text           = ggplot2::element_text(face = "bold", size = 10, colour = "#1E293B"),
    plot.title           = ggplot2::element_text(face = "bold", size = 13, colour = "#0F172A"),
    plot.subtitle        = ggplot2::element_text(size = 9.5, colour = "#475569", margin = ggplot2::margin(b = 8)),
    plot.caption         = ggplot2::element_text(size = 8, colour = "#64748B", hjust = 0, margin = ggplot2::margin(t = 8)),
    axis.text.x          = ggplot2::element_text(angle = 30, hjust = 1),
    legend.position      = "top",
    legend.justification = "left",
    panel.spacing.y      = grid::unit(1.0, "lines"),
    plot.margin          = ggplot2::margin(12, 16, 12, 12)
  )

plot_path <- file.path(OUTPUT_DIR, "india_rbi_fy27_fy28_disaggregation.png")
ggplot2::ggsave(plot_path, plot = p, width = 10.8, height = 7.8, dpi = 300, bg = "white")

cat(sprintf("\nSaved CSVs and chart to: %s\n", OUTPUT_DIR))
