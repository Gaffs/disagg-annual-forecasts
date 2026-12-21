# disagg-annual-forecasts

Self-contained tidyverse R implementation of the structural `tau`-KKT-SQP annual-to-quarterly GDP growth forecast disaggregation method — combining a unified dual-regularized saddle-point KKT solver, full cross-year error covariance, exact arithmetic level-sum Gauss–Newton SQP reconciliation, and Kalman-filtered boundary continuity — with support for partial first-year observations ($`k \in \{0, 1, 2, 3\}`$) and non-calendar financial years.

## Contents

- [disaggregate_growth_tau_kkt.R](disaggregate_growth_tau_kkt.R) — Pure, side-effect-free library exporting `disaggregate_growth_tau_kkt()`, `sweep_tau_tradeoff()`, `calibrate_tau_by_shock_absorption()`, `estimate_quarterly_noise_stats()`, `calibrate_disagg_params()`, and fiscal-year helper functions. Requires no external QP solver or vintage history.
- [disaggregate_growth_tau_kkt.md](disaggregate_growth_tau_kkt.md) — Standalone technical guide covering mathematical intuition, the unified dual-regularized KKT-SQP formulation, full cross-year covariance $`\boldsymbol{\Sigma}_\rho(k)`$, non-calendar financial years, and vintage-free parameter calibration.
- [example_imf_public_weo_qnea_disaggregation.R](example_imf_public_weo_qnea_disaggregation.R) — End-to-end multi-economy example using only the unauthenticated IMF SDMX 3.0 public API (`IMF.STA/QNEA/+` and `IMF.RES/WEO/+`), automatically calibrating `(tau, anchor_weight)` for each economy from its QNEA history via `calibrate_disagg_params()`, and producing quarterly paths and annual reconciliation grid PNGs plus tidy CSVs.
- [example_india_rbi_fy_disaggregation.R](example_india_rbi_fy_disaggregation.R) — Fully offline worked example applying automated data-driven calibration (`tau = "auto", anchor_weight = "auto"`) and April–March fiscal-year disaggregation (`fy_start_quarter = 2L`) to an embedded 2004–2026 Indian SA real GDP history and Reserve Bank of India FY2026–27 / FY2027–28 projections.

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
