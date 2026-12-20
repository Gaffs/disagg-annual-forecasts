# disagg-annual-forecasts

Self-contained tidyverse R implementation of the structural `tau`-KKT annual-to-quarterly GDP growth forecast disaggregation method using the Mariano–Murasawa (2003) triangle-weight approximation, with support for partial first-year observations ($`k \in \{0, 1, 2, 3\}`$) and non-calendar financial years.

## Contents

- [disaggregate_growth_tau_kkt.R](disaggregate_growth_tau_kkt.R) — Pure, side-effect-free library exporting `disaggregate_growth_tau_kkt()`, `sweep_tau_tradeoff()`, `calibrate_benchmark_tau_by_y1_error()`, `compute_economy_volatility_stats()`, `calibrate_tau_cross_country()`, and fiscal-year helper functions. Requires no external QP solver.
- [disaggregate_growth_tau_kkt.md](disaggregate_growth_tau_kkt.md) — Standalone technical guide covering intuition, the mixed hard/soft KKT saddle-point system, variance ratios $`\rho_h(k)`$, non-calendar financial years, calibrating `tau`, and understanding `anchor_weight`.
- [example_imf_public_weo_qnea_disaggregation.R](example_imf_public_weo_qnea_disaggregation.R) — End-to-end multi-economy example using only the unauthenticated IMF SDMX 3.0 public API (`IMF.STA/QNEA/+` and `IMF.RES/WEO/+`), dynamically retaining economies with complete public WEO forecast coverage and valid QNEA history, with a toggle between the `2026-09-30` pre-October-WEO QNEA snapshot and the latest release. Produces quarterly paths and annual reconciliation grid PNGs plus tidy CSVs.
- [example_india_rbi_fy_disaggregation.R](example_india_rbi_fy_disaggregation.R) — Fully offline worked example applying April–March fiscal-year disaggregation (`fy_start_quarter = 2L`) to an embedded Indian SA real GDP snapshot and Reserve Bank of India FY2026–27 / FY2027–28 projections.

## Prerequisites

R ≥ 4.1 (native pipe `|>`).

- Core library & India RBI example:
  ```r
  install.packages("tidyverse")
  ```
- Additional packages for the IMF public API multi-economy example:
  ```r
  install.packages(c("httr", "scales"))  # optional: "ragg" for crisper PNG output
  ```

## Usage

Run commands from the repository root:

```powershell
# 1. Offline India April-March financial-year example -> output/india_rbi_fy_example/
Rscript example_india_rbi_fy_disaggregation.R

# 2. IMF public SDMX 3.0 API example -> output/imf_public_weo_example/
Rscript example_imf_public_weo_qnea_disaggregation.R consistent_2026_09_30
Rscript example_imf_public_weo_qnea_disaggregation.R current
```

To use the library in your own R script:

```r
source("disaggregate_growth_tau_kkt.R")
```

See [disaggregate_growth_tau_kkt.md](disaggregate_growth_tau_kkt.md) for quick-start code, full function reference, and calibration guidance.
