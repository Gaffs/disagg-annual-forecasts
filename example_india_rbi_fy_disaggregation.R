# ==============================================================================
# Example: India Quarterly GDP Disaggregation with RBI Financial-Year Forecasts
# ==============================================================================
# Demonstrates `disaggregate_growth_tau_kkt()` on a non-calendar financial year
# (April-March: `fy_start_quarter = 2L`).
#
# Data sources (fully self-contained / offline):
#   1. Quarterly SA real GDP (`2024-Q2` to `2026-Q3`, i.e. `FY2024-25 Q1` to
#      `FY2026-27 Q2`, giving k = 2 observed fiscal quarters of `FY2026-27`):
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


# ==============================================================================
# 1. INPUT DATA (QUARTERLY SA REAL GDP + HARD-CODED RBI FY PROJECTIONS)
# ==============================================================================

# Embedded IMF.STA/QNEA snapshot for India (SA real GDP, base units, 2024-Q2 to 2026-Q3)
india_obs <- tibble::tibble(
  year    = c(2024L, 2024L, 2024L, 2025L, 2025L, 2025L, 2025L, 2026L, 2026L, 2026L),
  quarter = c(2L,    3L,    4L,    1L,    2L,    3L,    4L,    1L,    2L,    3L),
  value   = c(
    73348423900000.00,
    74539623700000.00,
    76008647500000.00,
    77257585000000.00,
    78794904800000.00,
    80391072800000.00,
    81888402700000.00,
    83626619700000.00,
    85208096200000.00,
    86884632200000.00
  )
)
data_source <- "Embedded IMF.STA/QNEA snapshot (IND, SA real GDP, 2024-Q2 to 2026-Q3)"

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
# 2. RUN DISAGGREGATION ACROSS tau VALUES (APRIL-MARCH FY, k = 2)
# ==============================================================================

tau_vals <- c(0.00, 0.03, 0.06, 0.10)
scen_labels <- c(
  "Exact KKT (tau = 0.00)",
  "Tight (tau = 0.03)",
  "Moderate (tau = 0.06)",
  "Default (tau = 0.10)"
)

fits <- purrr::map(tau_vals, function(tv) {
  disaggregate_growth_tau_kkt(
    observed_q       = india_obs,
    annual_forecasts = rbi_fy_end,
    tau              = tv,
    anchor_weight    = 0,
    fy_start_quarter = 2L,
    fy_label_by      = "end"
  )
})
names(fits) <- scen_labels

# Verify fy_label_by = "end" vs "start" produce identical forecasts
fit_start <- disaggregate_growth_tau_kkt(
  observed_q       = india_obs,
  annual_forecasts = rbi_fy_start,
  tau              = 0.06,
  anchor_weight    = 0,
  fy_start_quarter = 2L,
  fy_label_by      = "start"
)
label_diff <- max(abs(
  fits[["Moderate (tau = 0.06)"]]$quarterly$qoq_pct - fit_start$quarterly$qoq_pct
), na.rm = TRUE)


# ==============================================================================
# 3. EXPORT TABLES & CONSOLE SUMMARY
# ==============================================================================

all_q <- purrr::imap_dfr(fits, function(f, lbl) {
  f$quarterly |>
    dplyr::mutate(scenario = lbl, tau = f$diagnostics$tau, .before = 1)
}) |>
  dplyr::left_join(rbi_q_yoy |> dplyr::select(year, quarter, rbi_yoy), by = c("year", "quarter"))

all_ann <- purrr::imap_dfr(fits, function(f, lbl) {
  f$annual_check |>
    dplyr::mutate(
      scenario     = lbl,
      tau          = f$diagnostics$tau,
      effective_df = f$diagnostics$effective_df,
      .before      = 1
    )
})

readr::write_csv(all_q,   file.path(OUTPUT_DIR, "india_rbi_fy27_fy28_quarterly_forecasts.csv"), na = "")
readr::write_csv(all_ann, file.path(OUTPUT_DIR, "india_rbi_fy27_fy28_annual_reconciliation.csv"), na = "")

cat("====================================================================\n")
cat("India Real GDP Disaggregation — RBI FY2026-27 & FY2027-28 Forecasts\n")
cat("====================================================================\n")
cat(sprintf("Quarterly source : %s\n", data_source))
cat(sprintf("Fiscal alignment : April-March (fy_start_quarter = 2, k = %d of FY2026-27)\n", fits[[1]]$diagnostics$k_observed))
cat(sprintf("Label parity chk : max |q/q diff| ('end' vs 'start') = %.2e pp\n\n", label_diff))

cat("Annual FY reconciliation:\n")
print(
  all_ann |>
    dplyr::mutate(dplyr::across(c(target_ann_pct, approx_ann_pct, true_ann_pct, total_error_pp, effective_df), ~ round(.x, 4))) |>
    dplyr::select(scenario, fy_label, effective_df, target_ann_pct, true_ann_pct, total_error_pp) |>
    as.data.frame(),
  row.names = FALSE
)

cat("\nForecast quarters (tau = 0.06 vs. exact tau = 0.00 and RBI published y/y):\n")
q_cmp <- fits[["Moderate (tau = 0.06)"]]$quarterly |>
  dplyr::filter(status == "forecast") |>
  dplyr::select(period, fy_period, qoq_tau06 = qoq_pct, yoy_tau06 = yoy_pct) |>
  dplyr::left_join(
    fits[["Exact KKT (tau = 0.00)"]]$quarterly |>
      dplyr::filter(status == "forecast") |>
      dplyr::select(period, qoq_tau00 = qoq_pct, yoy_tau00 = yoy_pct),
    by = "period"
  ) |>
  dplyr::left_join(rbi_q_yoy |> dplyr::mutate(period = sprintf("%d-Q%d", year, quarter)) |> dplyr::select(period, rbi_yoy), by = "period") |>
  dplyr::mutate(dplyr::across(c(qoq_tau00, qoq_tau06, yoy_tau00, yoy_tau06), ~ round(.x, 2)))
print(as.data.frame(q_cmp), row.names = FALSE)


# ==============================================================================
# 4. TWO-PANEL DIAGNOSTIC PLOT (q/q & y/y WITH RBI QUARTERLY OVERLAY)
# ==============================================================================

plot_scens <- c("Exact KKT (tau = 0.00)", "Tight (tau = 0.03)", "Default (tau = 0.10)")
last_obs_date <- as.Date("2026-07-01") # 2026-Q3 / FY2026-27 Q2

obs_plot <- fits[[1]]$quarterly |>
  dplyr::filter(status == "observed", !is.na(qoq_pct)) |>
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

col_map <- c(
  "Observed actual"        = "#111827",
  "Exact KKT (tau = 0.00)" = "#B91C1C",
  "Tight (tau = 0.03)"     = "#0284C7",
  "Default (tau = 0.10)"   = "#059669"
)
lty_map <- c(
  "Observed actual"        = "solid",
  "Exact KKT (tau = 0.00)" = "22",
  "Tight (tau = 0.03)"     = "solid",
  "Default (tau = 0.10)"   = "solid"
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
    colour = ggplot2::guide_legend(nrow = 2, byrow = TRUE, order = 1),
    linetype = ggplot2::guide_legend(nrow = 2, byrow = TRUE, order = 1),
    shape = ggplot2::guide_legend(order = 2)
  ) +
  ggplot2::labs(
    title    = "India Real GDP Disaggregation — April–March Financial Years (tau-KKT)",
    subtitle = "RBI FY2026-27 = 7.5% (Dec 2026 MPC), FY2027-28 = 7.0% (Oct 2026 MPR model) | k = 2 observed FY27 Qs, anchor_weight = 0",
    x        = NULL,
    y        = "Growth rate (%)",
    caption  = paste0(
      "Quarterly history: IMF.STA/QNEA SA real GDP (2024-Q2 to 2026-Q3; dotted line = FY2026-27 Q2).\n",
      "Note: RBI publishes NSA y/y growth while the series shown is SA real GDP; hollow diamonds indicate published RBI quarterly y/y projections."
    )
  ) +
  ggplot2::theme_minimal(base_size = 10.5) +
  ggplot2::theme(
    plot.background    = ggplot2::element_rect(fill = "white", colour = NA),
    panel.background   = ggplot2::element_rect(fill = "white", colour = NA),
    panel.grid.minor   = ggplot2::element_blank(),
    panel.grid.major   = ggplot2::element_line(colour = "#E2E8F0", linewidth = 0.4),
    strip.background   = ggplot2::element_rect(fill = "#F1F5F9", colour = NA),
    strip.text         = ggplot2::element_text(face = "bold", size = 10, colour = "#1E293B"),
    plot.title         = ggplot2::element_text(face = "bold", size = 13, colour = "#0F172A"),
    plot.subtitle      = ggplot2::element_text(size = 9.5, colour = "#475569", margin = ggplot2::margin(b = 8)),
    plot.caption       = ggplot2::element_text(size = 8, colour = "#64748B", hjust = 0, margin = ggplot2::margin(t = 8)),
    axis.text.x        = ggplot2::element_text(angle = 30, hjust = 1),
    legend.position    = "top",
    legend.justification = "left",
    panel.spacing.y    = grid::unit(1.0, "lines"),
    plot.margin        = ggplot2::margin(12, 16, 12, 12)
  )

plot_path <- file.path(OUTPUT_DIR, "india_rbi_fy27_fy28_disaggregation.png")
ggplot2::ggsave(plot_path, plot = p, width = 10.8, height = 7.8, dpi = 300, bg = "white")

cat(sprintf("\nSaved CSVs and chart to: %s\n", OUTPUT_DIR))
