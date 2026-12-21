# Annual-to-Quarterly GDP Growth Disaggregation (`tau`-KKT-SQP Method)

Technical guide, mathematical reference, and vintage-free parameter calibration manual for [disaggregate_growth_tau_kkt.R](disaggregate_growth_tau_kkt.R) — a standalone, self-contained tidyverse R library that converts 1–5+ years of annual-average GDP growth forecasts into smooth, economically coherent quarterly growth paths when $`k \in \{0, 1, 2, 3\}`$ quarters of the first forecast year are already observed.

---

## 1. Overview & Quick Start

Economic institutions regularly publish 1–5+ years of annual-average real GDP growth forecasts alongside quarterly national accounts in which $`k \in \{0, 1, 2, 3\}`$ quarters of the first forecast year are already known. Forcing a quarterly path to hit the Year-1 annual target *exactly* late in the year (especially at $`k = 3`$, when `Q1–Q3` are published and only `Q4` remains free) amplifies even minor revisions, rounding, or timing mismatches between the quarterly release and the annual forecast by **$`4\times`$** in `Q4`, triggering an artificial spike or drop followed by a sharp Year-2 rebound.

`disaggregate_growth_tau_kkt()` resolves this trade-off with a closed-form **unified dual-regularized Karush–Kuhn–Tucker (KKT) saddle-point solver** coupled with **2–4 exact Gauss–Newton Sequential Quadratic Programming (SQP) steps**:

- **Zero external solver dependencies:** Uses only `tidyverse` and base R (`solve()`, `stats::optim()`, `stats::uniroot()`, `stats::cor()`).
- **Exact arithmetic annual reconciliation:** Eliminates the Mariano–Murasawa (2003) geometric-vs.-arithmetic mean bias to machine precision (`< 1e-11 pp` on exact outer years, even after severe intra-year shocks).
- **Full cross-year error covariance:** Captures the $`\approx 0.48`$ correlation between Year-1 and Year-2 tracking discrepancies when $`k \ge 2`$ observed quarters overlap both annual windows.
- **Smooth boundary hand-offs & trend preservation:** Combines a local-level Kalman-filtered boundary anchor (`anchor_weight = 0.35`, `filter_anchor = TRUE`) with first-difference tension and second-difference curvature penalties (`lambda_d2 = 1.0`), ensuring valid regularization across **all** forecast horizons ($`H \ge 1`$) without boundary cliffs or terminal-year flattening.
- **No vintage tracking required:** Works out of the box when historical forecast/data vintages are unavailable, with principled vintage-free calibration helpers.

### Minimal Example (Automated Data-Driven Calibration on Quarterly Levels)

When `observed_q` includes historical quarterly observations ($`\ge 12`$ non-crisis quarters; automatically falls back to structural defaults on shorter snippets), setting `tau = "auto"` and `anchor_weight = "auto"` (or calling `calibrate_disagg_params()` directly) estimates the irregular-to-cyclical variance ratio and quarterly persistence automatically without needing historical forecast vintages:

```r
source("disaggregate_growth_tau_kkt.R")

# Observed quarterly SA real GDP levels (4+ years of history ending in 2026-Q3, k = 3)
obs_levels <- tibble::tibble(
  year    = c(rep(2022:2025, each = 4), 2026, 2026, 2026),
  quarter = c(rep(1:4, 4),              1,    2,    3),
  value   = c(
    93.40, 93.85, 94.42, 94.95,   # 2022
    95.55, 96.10, 96.78, 97.35,   # 2023
    98.02, 98.68, 99.25, 99.60,   # 2024
    100.0, 100.99, 101.96, 102.01,# 2025
    102.64, 103.21, 104.29        # 2026 Q1-Q3
  )
)

# Annual-average real GDP growth forecasts (%, consecutive years)
ann_forecasts <- tibble::tibble(
  year           = 2026:2028,
  ann_growth_pct = c(2.33, 2.29, 2.06)
)

# Inspect automated data-driven parameter estimates (or pass tau = "auto", anchor_weight = "auto")
params <- calibrate_disagg_params(obs_levels)
fit <- disaggregate_growth_tau_kkt(
  observed_q       = obs_levels,
  annual_forecasts = ann_forecasts,
  tau              = "auto",
  anchor_weight    = "auto"
)

fit$quarterly     # Combined observed + forecast quarterly path
fit$annual_check  # Target vs. true arithmetic compounded vs. Mariano-Murasawa approx
fit$diagnostics   # Calibrated tau, anchor_weight, Sigma_rho, effective_df, and volatility metrics
```

Evaluating the `2025–2026` quick-start window across fixed values of `tau` (`2026-Q3` observed growth is `+1.05%`, `k = 3`, `anchor_weight = 0.35`, `lambda_d2 = 1.0`) illustrates how `tau` governs late-year shock absorption:

| `tau` | `eff. df` | Implied `2026-Q4` q/q | Full-Path `SD(Δq/q)` (incl. boundary, pp) | Interior `SD(Δq/q)` (pp) | True Annual Errors: `(2026, 2027, 2028)` (pp) |
| :---: | :---: | :---: | :---: | :---: | :---: |
| `0.00` (exact) | `3.000` | `-0.033%` | `0.4355` | `0.2467` | `(0.0000, 0.0000, 0.0000)` |
| `0.02` | `2.329` | `+0.373%` | `0.2337` | `0.0582` | `(+0.1046, +0.0165, 0.0000)` |
| **`0.05` (default)** | **`2.163`** | **`+0.469%`** | **`0.1941`** | **`0.0139`** | **`(+0.1293, +0.0207, 0.0000)`** |
| `0.10` | `2.087` | `+0.508%` | `0.1800` | `0.0043` | `(+0.1394, +0.0229, 0.0000)` |

At `tau = 0.00`, hitting all three arithmetic annual targets to machine zero forces `2026-Q4` down to `-0.033%` (a `-1.08 pp` cliff from `2026-Q3`), followed by a sharp rebound in 2027. At the default `tau = 0.05`, the smoother cuts full-path volatility by more than half (`0.4355 → 0.1941 pp`), eliminates 94% of interior forecast volatility (`0.2467 → 0.0139 pp`), brings `2026-Q4` to a smooth `+0.469%`, and hits `2028` **to exact machine precision (`0.0000 pp`)**.

### Minimal Example (Quarterly Growth Rates)

You may pass `qoq_pct` instead of `value` (from `(Y1-1)Q2` onward). Set `annualized = TRUE` if the input rates are annualized (SAAR %):

```r
obs_growth <- tibble::tibble(
  year    = c(2025, 2025, 2025, 2026, 2026, 2026),
  quarter = c(2,    3,    4,    1,    2,    3),
  qoq_pct = c(0.99, 0.96, 0.05, 0.62, 0.55, 1.05)
)

# On short snippets (< 12 quarters), "auto" safely falls back to structural defaults
fit_g <- disaggregate_growth_tau_kkt(obs_growth, ann_forecasts, tau = "auto", anchor_weight = "auto")
```

### Return Value Schema

| Element | Columns / Fields | Description |
| :--- | :--- | :--- |
| `quarterly` | `year`, `quarter`, `period`, `date`, `fiscal_year`, `fiscal_quarter`, `fy_period`, `status`, `qoq_pct`, `qoq_saar_pct`, `yoy_pct`, `level_index` | Combined observed and forecast quarterly path, labeled by both calendar and fiscal quarters. For growth inputs, `level_index` is normalized to `100` in the prior fiscal year's `FQ1`. |
| `annual_check` | `year`, `fy_label`, `target_ann_pct`, `true_ann_pct`, `mm_approx_ann_pct`, `mm_wedge_pp`, `total_error_pp` | Reconciles each annual/fiscal target against exact arithmetic annual-average growth (`true_ann_pct`) and audits the geometric Mariano–Murasawa approximation (`mm_approx_ann_pct`, `mm_wedge_pp`). |
| `diagnostics` | `method`, `tau`, `rho`, `Sigma_rho`, `obs_weight_energy`, `exact_years`, `effective_df`, `anchor_weight`, `lambda_d2`, `filter_anchor`, `anchor_qoq_pct`, `exact_annual`, `full_covariance`, `rho_floor`, `k_pub`, `sqp_iterations`, `sqp_converged`, `input_type`, `fy_start_quarter`, `fy_label_by`, `k_observed`, `n_forecast_quarters`, `n_forecast_years`, `carryover_y1_pct`, `sd_delta_qoq`, `sd_delta_qoq_interior`, `max_abs_delta_qoq`, `max_abs_delta_qoq_interior`, `first_jump_pp`, `max_abs_total_err_pp`, `max_abs_mm_wedge_pp` | Complete parameter, SQP convergence, and smoothness/error audit trail (`method = "tau_kkt_sqp"`). Note that `sd_delta_qoq` measures **full-path** volatility including the observed-to-forecast transition (`first_jump_pp`). |

### Worked Examples in This Repository

- **[example_imf_public_weo_qnea_disaggregation.R](example_imf_public_weo_qnea_disaggregation.R)** — Multi-economy end-to-end pipeline pulling quarterly SA real GDP (`IMF.STA/QNEA/+`) and annual forecasts (`IMF.RES/WEO/+`) from the unauthenticated IMF SDMX 3.0 public API, automatically calibrating `(tau, anchor_weight)` for each economy directly from its QNEA history via `calibrate_disagg_params()`.
- **[example_india_rbi_fy_disaggregation.R](example_india_rbi_fy_disaggregation.R)** — Fully offline April–March financial-year example (`fy_start_quarter = 2L`) combining an embedded 2004–2026 Indian SA real GDP history with automated data-driven calibration (`tau = "auto", anchor_weight = "auto"`) and Reserve Bank of India FY2026–27 / FY2027–28 projections.

---

## 2. Mathematical Formulation

### 2.1 Underdetermined Systems & the Tension–Curvature–Boundary Penalty

With $`H`$ consecutive annual forecasts and $`k \in \{0, 1, 2, 3\}`$ observed quarters in Year 1, there are $`n_f = 4H - k`$ unknown quarterly log-growth rates $`\mathbf{r}_f = (r_{f,1}, \dots, r_{f,n_f})^\top`$ (where $`r_t = 100 \ln(1 + g_t / 100)`$) and only $`H`$ annual targets. To select a unique, economically realistic path, we define a three-part quadratic roughness objective:

```math
\mathcal{R}(\mathbf{r}_f) = \underbrace{\sum_{t=2}^{n_f} \bigl(r_{f,t} - r_{f,t-1}\bigr)^2}_{\text{First-difference tension }\lVert \mathbf{D}_1 \mathbf{r}_f \rVert_2^2} \;+\; \underbrace{\lambda_{d2} \sum_{t=3}^{n_f} \bigl(r_{f,t} - 2r_{f,t-1} + r_{f,t-2}\bigr)^2}_{\text{Second-difference curvature }\lambda_{d2}\lVert \mathbf{D}_2 \mathbf{r}_f \rVert_2^2} \;+\; \underbrace{w_0 \bigl(r_{f,1} - \tilde{r}_{\text{anchor}}\bigr)^2}_{\text{Filtered boundary continuity}}
```

Each term serves a distinct structural purpose:

1. **First-difference tension ($`\lVert \mathbf{D}_1 \mathbf{r}_f \rVert_2^2`$):** Penalizes unnecessary quarter-to-quarter step volatility and prevents cubic-spline overshoot when growth levels off at a steady state.
2. **Second-difference curvature ($`\lambda_{d2} \lVert \mathbf{D}_2 \mathbf{r}_f \rVert_2^2`$, default `1.0`):** Penalizes abrupt kinks in the *slope* of growth. Under pure first differences ($`\lambda_{d2} = 0`$), the final forecast year always front-loads 50% of its adjustment into `Q1` and flattens `Q4` toward zero slope (`Neumann boundary artifact`). Including $`\lambda_{d2} > 0`$ allows sustained accelerations and slowdowns to glide smoothly through year boundaries and the end of the horizon.
3. **Kalman-filtered boundary continuity ($`w_0 (r_{f,1} - \tilde{r}_{\text{anchor}})^2`$, default `w0 = 0.35`, `filter_anchor = TRUE`):**
   - Leaving $`w_0 = 0`$ severs the forecast path from observed history: Year 1 is smoothed *backward* toward Year 2 rather than *forward* from recent momentum, creating artificial boundary cliffs, counter-cyclical U-turns, and complete degeneracy when $`H = 1`$ (where a constant vector $`c\mathbf{1}`$ makes $`\lVert \mathbf{D}_1 \mathbf{r}_f \rVert_2 = \lVert \mathbf{D}_2 \mathbf{r}_f \rVert_2 = 0`$, rendering `tau` inert).
   - Conversely, anchoring directly to the raw last observed print $`r_{\text{last}}`$ can propagate an isolated single-quarter blip into the forecast.
   - When `filter_anchor = TRUE`, `compute_filtered_anchor()` runs a 1D diffuse-initialized local-level Kalman filter over historical log-growth rates with observation-to-state variance ratio $`\eta_{\text{anchor}} = 4\tau`$. At `tau = 0`, $`\tilde{r}_{\text{anchor}} = r_{\text{last}}`$ (exact Cholette 1984 boundary continuity); as `tau` increases, noisy single-quarter spikes in $`r_{\text{last}}`$ are automatically damped toward the underlying recent growth pace before anchoring $`r_{f,1}`$.

In matrix form, dropping the additive constant $`w_0 \tilde{r}_{\text{anchor}}^2`$:

```math
\mathcal{R}(\mathbf{r}_f) = \mathbf{r}_f^\top \mathbf{P} \mathbf{r}_f - 2\,\mathbf{p}_0^\top \mathbf{r}_f, \qquad \mathbf{P} = \mathbf{D}_1^\top \mathbf{D}_1 + \lambda_{d2}\mathbf{D}_2^\top \mathbf{D}_2 + w_0 \mathbf{e}_1 \mathbf{e}_1^\top, \quad \mathbf{p}_0 = w_0 \tilde{r}_{\text{anchor}}\mathbf{e}_1
```

Whenever $`w_0 > 0`$, $`\mathbf{P} \succ \mathbf{0}`$ is strictly positive definite for all $`n_f \ge 1`$ (including $`H = 1, k = 3`$).

### 2.2 Exact Arithmetic Annual Growth vs. Mariano–Murasawa Initialization

National accounts define annual-average real GDP growth in year $`h`$ from **arithmetic 4-quarter sums** of quarterly GDP levels $`L_{h,q}`$:

```math
g_h(\mathbf{r}_f) \equiv 100 \ln\left(\frac{\sum_{q=1}^{4} L_{h,q}(\mathbf{r}_f)}{\sum_{q=1}^{4} L_{h-1,q}(\mathbf{r}_f)}\right), \qquad R_{\text{target},h} = 100 \ln\left(1 + \frac{G_{\text{target},h}}{100}\right)
```

Under the Mariano–Murasawa (2003) geometric-mean approximation, $`g_h(\mathbf{r}_f)`$ is approximated by a linear triangle-weighted sum of 7 quarterly log-growth rates spanning $`(Y_h - 1)\text{Q}2`$ through $`Y_h\text{Q}4`$:

```math
g_h^{\text{MM}}(\mathbf{r}) = 0.25\,r_{h-1,2} + 0.50\,r_{h-1,3} + 0.75\,r_{h-1,4} + 1.00\,r_{h,1} + 0.75\,r_{h,2} + 0.50\,r_{h,3} + 0.25\,r_{h,4}
```

While $`g_h^{\text{MM}}`$ has zero error along constant-growth paths, intra-year level dispersion creates an arithmetic-vs.-geometric mean (AM–GM) wedge of approximately $`\frac{1}{2}[\mathrm{Var}_q(\ln L_{h,q}) - \mathrm{Var}_q(\ln L_{h-1,q})]`$, which can reach **`0.08–0.20+ pp`** following volatile crisis/rebound quarters.

When `exact_annual = TRUE` (the default), `solve_tau_kkt()` uses the closed-form Mariano–Murasawa linear solution as its initial iterate ($`m = 0`$) and performs **2–4 analytical-Jacobian Gauss–Newton SQP updates** on $`g_h(\mathbf{r}_f)`$. Letting $`s_{y,q} = L_{y,q} / \sum_{j=1}^4 L_{y,j}`$ denote each quarter's exact arithmetic share of year $`y`$'s GDP sum, the exact 7-band analytical Jacobian entries for row $`h`$ are:

```math
\frac{\partial g_h}{\partial \mathbf{r}_{h,\text{window}}} = \bigl[\,s_{h-1,1},\;\; s_{h-1,1}+s_{h-1,2},\;\; s_{h-1,1}+s_{h-1,2}+s_{h-1,3},\;\; 1,\;\; s_{h,2}+s_{h,3}+s_{h,4},\;\; s_{h,3}+s_{h,4},\;\; s_{h,4}\,\bigr]
```

Notice that when quarterly levels are constant ($`s_{y,q} = 0.25`$), this exact Jacobian reduces identically to the Mariano–Murasawa weights $`[0.25, 0.50, 0.75, 1.00, 0.75, 0.50, 0.25]`$. Iterating 2–4 linear KKT solves (`< 1 ms`) drives exact arithmetic annual discrepancies to machine precision (`< 1e-11 pp`).

### 2.3 Late-Year Whipsaw & Non-Calendar Financial Years

At $`k = 3`$ (`FQ1–FQ3` of Year 1 observed), `FQ4` is the sole remaining free quarter in Year 1 and carries weight $`\approx 0.25`$. Reconciling a `0.25 pp` late-year discrepancy exactly therefore forces `FQ4` to swing by `1.00 pp` ($`4\times`$ leverage).

Because the 7-quarter aggregation weights depend only on fiscal-quarter position (`FQ1..FQ4`), the entire formulation is shift-invariant across any 4-quarter financial year via `fy_start_quarter` and `fy_label_by`:

| `fy_start_quarter` | Fiscal Year Span | Example (`FY2026-27`) with `fy_label_by = "end"` | Same Year with `fy_label_by = "start"` |
| :---: | :--- | :---: | :---: |
| `1` *(default)* | Jan – Dec (calendar year) | `year = 2026` | `year = 2026` |
| `2` | Apr – Mar | `year = 2027` (`2026-Q2` – `2027-Q1`) | `year = 2026` (`2026-Q2` – `2027-Q1`) |
| `3` | Jul – Jun | `year = 2027` (`2026-Q3` – `2027-Q2`) | `year = 2026` (`2026-Q3` – `2027-Q2`) |
| `4` | Oct – Sep | `year = 2027` (`2026-Q4` – `2027-Q3`) | `year = 2026` (`2026-Q4` – `2027-Q3`) |

---

## 3. Full Cross-Year Error Covariance $`\boldsymbol{\Sigma}_\rho(k)`$

Suppose each observed quarterly log-growth rate $`r_{\text{obs},j}`$ carries an independent unincorporated revision, rounding, or timing-mismatch term $`e_j`$ with variance $`\sigma_e^2`$, while smooth forecast innovations have variance scale $`\sigma_{\Delta q}^2`$. Defining the dimensionless noise-to-signal variance ratio:

```math
\tau \equiv \frac{\sigma_e^2}{\sigma_{\Delta q}^2}
```

the vector of observed-quarter discrepancies entering the $`H`$ annual equations, $`\boldsymbol{\eta} = \mathbf{W}_{\text{obs}} \mathbf{e}`$, has normalized covariance matrix:

```math
\boldsymbol{\Sigma}_\rho(k) = \tau\,\mathbf{W}_{\text{obs}} \mathbf{W}_{\text{obs}}^\top + \rho_{\text{floor}}\mathbf{I}_H
```

With default `full_covariance = TRUE` and `rho_floor = 0`, the upper-left $`2 \times 2`$ entries $`(\rho_1, \rho_2, \Sigma_{\rho,12})`$ across all four observation stages $`k \in \{0, 1, 2, 3\}`$ are fixed structural constants:

| Stage `k` (Observed Qs in $`Y_1`$) | Year 1 $`\rho_1 = \Sigma_{\rho,11}`$ | Year 2 $`\rho_2 = \Sigma_{\rho,22}`$ | Cross-Year $`\Sigma_{\rho,12}`$ | Year 1–2 Error Correlation | Exact Hard-Constraint Years ($`\rho_h = 0`$) |
| :---: | :---: | :---: | :---: | :---: | :--- |
| `k = 0` (`Y1-1 FQ4` latest) | `0.8750 τ` | `0.0000` | `0.0000` | `0.000` | Year 2 and Year 3+ |
| `k = 1` (`Y1 FQ1` latest) | `1.8750 τ` | `0.0000` | `0.0000` | `0.000` | Year 2 and Year 3+ |
| `k = 2` (`Y1 FQ2` latest) | `2.4375 τ` | `0.0625 τ` | `0.1875 τ` | **`0.480`** | Year 3+ |
| `k = 3` (`Y1 FQ3` latest) | `2.6875 τ` | `0.3125 τ` | `0.4375 τ` | **`0.477`** | Year 3+ |

### Why Full Covariance Matters

When $`k \in \{2, 3\}`$, quarters `Y1-FQ2` and `Y1-FQ3` enter **both** Year 1 (weights `0.75, 0.50`) and Year 2 (weights `0.25, 0.50`). A `+1 pp` revision or data surprise in `Y1-FQ3` therefore shifts both annual residuals in the exact same direction with correlation **`0.477`**. Retaining the off-diagonal covariance $`\Sigma_{\rho,12}`$ allows the GLS smoother to recognize shared late-year carryover shocks coherently across the Year-1/Year-2 boundary, while rows with zero observed overlap (`Year 3+` always, and `Year 2` when $`k \le 1`$) have zero variance and are enforced as **exact equality constraints**.

> [!NOTE]
> **Behavior Across Forecast Horizons ($`H = 1`$, $`H = 2`$, $`H \ge 3`$):**
> - **$`H \ge 3`$:** Year 3+ always have $`\rho_h = 0`$, providing exact medium-term arithmetic level anchors.
> - **$`H = 2`$ at $`k \in \{2, 3\}`$:** Both Year 1 and Year 2 overlap observed quarters ($`\rho_1 > 0, \rho_2 > 0`$), though Year 2 remains $`8.6\times`$ to $`39\times`$ tighter than Year 1. Avoid excessively large `tau` (`> 0.5`) when $`H = 2`$ so Year 2 stays tightly pinned.
> - **$`H = 1`$ (current-year nowcast/target only):** Regularization operates directly between the Year-1 target and the filtered boundary anchor $`w_0 > 0`$. Keep `anchor_weight > 0` (default `0.35`) whenever $`H = 1`$.

---

## 4. Unified Dual-Regularized Saddle-Point KKT-SQP Solver

### 4.1 Avoiding `1 / rho` Blow-Up via Dual Regularization

Traditional penalized solvers invert $`\rho_h`$ (`1 / rho`) inside the primal Hessian $`\mathbf{P} + \mathbf{J}_f^\top \boldsymbol{\Sigma}_\rho^{-1} \mathbf{J}_f`$, which blows up numerically as $`\tau \to 0^+`$, fails when $`\boldsymbol{\Sigma}_\rho`$ is rank-deficient, and requires separate code paths for hard vs. soft years.

Instead, introducing dual Lagrange multipliers (shadow prices) $`\boldsymbol{\mu} \in \mathbb{R}^H`$ for **all** $`H`$ forecast years simultaneously yields a single unified $`(n_f + H) \times (n_f + H)`$ symmetric saddle-point system at each SQP step:

```math
\begin{bmatrix} \mathbf{P} & \mathbf{J}_f^\top \\ \mathbf{J}_f & -\boldsymbol{\Sigma}_\rho \end{bmatrix} \begin{bmatrix} \mathbf{r}_f \\ \boldsymbol{\mu} \end{bmatrix} = \begin{bmatrix} \mathbf{p}_0 \\ \tilde{\mathbf{g}} \end{bmatrix}
```

where $`\tilde{\mathbf{g}} = \mathbf{R}_{\text{target}} - \mathbf{g}(\mathbf{r}_f^{(m)}) + \mathbf{J}_f(\mathbf{r}_f^{(m)})\mathbf{r}_f^{(m)}`$.

1. **Exact rows ($`[\boldsymbol{\Sigma}_\rho]_{hh} = 0`$ and off-diagonals `0`):** Row $`h`$ of the lower block reads $`\mathbf{j}_{h,f}^\top \mathbf{r}_f = \tilde{g}_h`$ — an exact linear equality constraint.
2. **Soft & correlated rows ($`\boldsymbol{\Sigma}_\rho \succeq \mathbf{0}`$):** The dual equation $`\mathbf{J}_f \mathbf{r}_f - \boldsymbol{\Sigma}_\rho \boldsymbol{\mu} = \tilde{\mathbf{g}}`$ together with stationarity $`\mathbf{P}\mathbf{r}_f + \mathbf{J}_f^\top \boldsymbol{\mu} = \mathbf{p}_0`$ reproduces exact generalized ridge / MAP optimality without ever inverting $`\boldsymbol{\Sigma}_\rho`$.
3. **Uniform conditioning across $`\tau \in [0, \infty)`$:** `solve_unified_kkt_linear()` applies symmetric diagonal equilibration $`\mathbf{S} = \mathrm{diag}\bigl(\max(\mathrm{diag}(\mathbf{P}), 1)^{-1/2},\; (1 + \mathrm{diag}(\boldsymbol{\Sigma}_\rho))^{-1/2}\bigr)`$, maintaining $`O(1)`$ conditioning continuously from `tau = 0` and `tau = 1e-300` through `tau = 1e8`.

### 4.2 Division-Free Effective Degrees of Freedom ($`\mathrm{df}_{\text{eff}}`$)

Writing $`\mathbf{M}_{12} \in \mathbb{R}^{n_f \times H}`$ for the upper-right block of the inverse saddle-point matrix, the sensitivity (generalized hat) matrix of fitted annual log-growth to annual targets is simply $`\mathbf{S}_{\text{hat}} = \mathbf{J}_f \mathbf{M}_{12}`$, yielding:

```math
\mathrm{df}_{\text{eff}} = \mathrm{tr}\bigl(\mathbf{J}_f \mathbf{M}_{12}\bigr) \in (0, H]
```

`solve_unified_kkt_linear()` computes $`\mathbf{r}_f`$, $`\boldsymbol{\mu}`$, and $`\mathbf{M}_{12}`$ in **one single `solve()` call**. Each exact year contributes `1.0` to $`\mathrm{df}_{\text{eff}}`$, while soft years contribute between `0` and `1` according to the fraction of target variation tracked versus smoothed.

---

## 5. Complete Function Reference

### `disaggregate_growth_tau_kkt()`

| Argument | Default | Description |
| :--- | :--- | :--- |
| `observed_q` | *(required)* | Data frame/tibble with `year`, `quarter`, and `value` (strictly positive levels `> 0`) or `qoq_pct` (growth `% > -100`). Must be contiguous from `(Y1-1)FQ1` through the last observed quarter (`k in 0:3`). Earlier ancient gaps are trimmed automatically to the latest contiguous run. |
| `annual_forecasts` | *(required)* | Data frame/tibble with consecutive integer `year` and numeric `ann_growth_pct > -100`. |
| `tau` | `0.05` | Finite number $`\ge 0`$, or `"auto"` to estimate directly from `observed_q` via `calibrate_disagg_params()`. Set `0` for exact target matching across all years. |
| `anchor_weight` | `0.35` | Finite number $`\ge 0`$, or `"auto"` to calibrate from historical quarterly persistence via `calibrate_disagg_params()`. Keep `> 0` for smooth boundary hand-offs and $`H = 1`$ forecasts. |
| `lambda_d2` | `1.0` | Finite number $`\ge 0`$. Second-difference curvature penalty relative to unit first-difference tension. |
| `filter_anchor` | `TRUE` | If `TRUE`, filters historical log-growth rates via a 1D local-level Kalman filter (`eta = 4 * tau`) to damp single-quarter blips in $`\tilde{r}_{\text{anchor}}`$ (reduces to raw $`r_{\text{last}}`$ at `tau = 0`). |
| `exact_annual` | `TRUE` | If `TRUE`, runs 2–4 damped Gauss–Newton SQP iterations so exact years match true arithmetic 4-quarter level sums to `< 1e-11 pp`. |
| `full_covariance` | `TRUE` | If `TRUE`, retains off-diagonal cross-year error covariance in $`\tau \mathbf{W}_{\text{obs}} \mathbf{W}_{\text{obs}}^\top`$. |
| `rho_floor` | `0` | Finite number $`\ge 0`$. Optional diagonal variance-ratio floor added to all forecast years (e.g., for coarse rounding or SA-vs.-NSA annual wedges). |
| `k_pub` | `NULL` | Optional integer in `0:3` giving the observation stage when `annual_forecasts` was published. Leave `NULL` when vintages are not tracked. |
| `input_type` | `"auto"` | `"auto"` (prefers `value` if present), `"level"`, or `"growth"`. |
| `annualized` | `FALSE` | If `TRUE` and input is growth rates, converts SAAR % to non-annualized quarterly %. |
| `fy_start_quarter` | `1L` | Calendar quarter in `1:4` starting each financial year (`1 = Jan–Dec`, `2 = Apr–Mar`, `3 = Jul–Jun`, `4 = Oct–Sep`). |
| `fy_label_by` | `"end"` | Convention for `annual_forecasts$year`: `"end"` or `"start"` (ignored when `fy_start_quarter == 1L`). |
| `warn_seasonality` | `TRUE` | Warns if `observed_q` (with $`\ge 12`$ growth observations) shows strong residual seasonality (`acf4 > 0.55`, `acf4 > acf1 + 0.25`, and seasonal $`R^2 > 0.50`$), indicating likely non-seasonally adjusted data. |

### Vintage-Free Calibration & Diagnostic Helpers

- **`sweep_tau_tradeoff(observed_q, annual_forecasts, tau_grid, ...)`**  
  Evaluates `disaggregate_growth_tau_kkt()` across `tau_grid` and returns full-path `sd_delta_qoq`, `sd_delta_qoq_interior`, `first_jump_pp`, `effective_df`, `y1_error_pp`, and `max_outer_error_pp` for L-curve inspection.
- **`calibrate_tau_by_shock_absorption(target_absorption = 0.85, n_years = 3L, k_ref = 3L, ...)`**  
  Deterministically solves for the `tau` at which the KKT operator absorbs `target_absorption` $`\in (0, 1)`$ of a Year-1 discrepancy at stage `k_ref` (and reports the implied `first_fq_leverage` multiplier vs. `4.0x` exact). Strictly monotone, dataset-independent, and immune to flat-path bracketing failures.
- **`estimate_quarterly_noise_stats(quarterly_history, economy_col = NULL, exclude_years = c(2020L, 2021L), ...)`**  
  Decomposes historical quarterly GDP growth into a persistent multi-quarter cyclical component ($`\phi_{\text{cycle}} \in [0.65, 0.98]`$) and sub-annual irregular noise via 1D Kalman profile MLE (masking excluded crisis years natively as `NA` without losing adjacent fiscal years). Returns `eta_irreg` ($`\hat{\sigma}_{\text{irreg}}^2 / \hat{\sigma}_{\Delta q}^2`$ on the squared variance scale), Spearman `acf1_q`, `acf4_q`, and `is_seasonal`.
- **`calibrate_disagg_params(quarterly_history, economy_col = NULL, benchmark_economy = NULL, target_absorption = 0.85, ...)`**  
  Recommends `(tau, anchor_weight, lambda_d2)` for a single economy or multi-country panel from historical quarterly series alone — scaling `tau` on the squared variance scale `eta_irreg` and mapping `acf1_q` smoothly onto `w0_range = c(0.15, 0.65)`.

---

## 6. Parameter Calibration Guide (Without Vintage Tracking)

In many production databases, you only observe the **latest quarterly national accounts series** and the **latest annual forecast table**, without historical revision triangles or timestamps recording which quarterly release was available when each annual forecast was finalized. The calibration framework below requires **zero vintage tracking**.

### 6.1 Summary of Parameters & Defaults

| Parameter | Default | Practical Range | Structural Role & When to Adjust |
| :--- | :---: | :---: | :--- |
| **`tau`** | **`0.05`** | `0.02 – 0.15` | **Late-year shock damping.** Controls how much of a Year-1 (and minor Year-2) discrepancy is absorbed rather than forced into remaining quarters. Raise (`0.08–0.15`) for noisy quarterly accounts or stale annual forecasts; lower (`0.01–0.03`) when annual forecasts were just updated to match the latest quarterly release. |
| **`anchor_weight`** | **`0.35`** | `0.15 – 0.65` | **Boundary momentum link ($`w_0`$).** Ties $`r_{f,1}`$ to the Kalman-filtered recent pace $`\tilde{r}_{\text{anchor}}`$. Use `0.15–0.25` for choppy/mean-reverting economies (`acf1_q <= 0.1`) and `0.40–0.65` for smooth, persistent business-cycle economies (`acf1_q >= 0.4`). Always keep `> 0` if $`H = 1`$ forecasts can occur. |
| **`lambda_d2`** | **`1.0`** | `0.5 – 2.0` | **Curvature / trend preservation.** Prevents terminal-year flattening on accelerating or slowing trajectories without causing steady-state overshoot. Rarely needs changing from `1.0` (`2.0` for strongly trending emerging markets; `0.5` for rapid mean-reversion to flat potential growth). |
| **`rho_floor`** | **`0`** | `0` or `0.001 – 0.01` | **Outer-year slack floor.** Keep `0` when outer years (`Year 3+`) must hit published annual targets to exact arithmetic precision. Set a small positive value (e.g. `0.002–0.005`) only if published targets are coarsely rounded or defined on an NSA basis that differs from SA annual sums due to working-day/leap-year effects. |

### 6.2 Universal Shock-Absorption Reference Table (`k = 3, H = 3, anchor_weight = 0.35, lambda_d2 = 1.0`)

Because `tau` acts through a linear KKT operator, its damping effect on a unit `1.00 pp` late-year (`k = 3`) Year-1 discrepancy is universal across datasets:

| `tau` | $`\rho_1`$ (`k=3`) | $`\rho_2`$ (`k=3`) | Cross-Cov $`\Sigma_{\rho,12}`$ | Year-1 Shock Absorbed | `Q4` Move per `1 pp` Discrepancy | `eff. df` | Qualitative Regime |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| `0.000` | `0.000` | `0.000` | `0.000` | `0.0%` (exact) | **`+4.000 pp`** | `3.000` | Pure exact match (full $`4\times`$ whipsaw) |
| `0.010` | `0.027` | `0.003` | `0.004` | `51.7%` | `+1.931 pp` | `2.490` | Tight annual tracking |
| `0.020` | `0.054` | `0.006` | `0.009` | `68.5%` | `+1.260 pp` | `2.324` | Mild late-year damping |
| `0.035` | `0.094` | `0.011` | `0.015` | `79.6%` | `+0.817 pp` | `2.215` | Balanced (~80% absorption) |
| **`0.050`** | **`0.134`** | **`0.016`** | **`0.022`** | **`85.1%`** | **`+0.597 pp`** | **`2.160`** | **Recommended default (~85% absorption)** |
| `0.080` | `0.215` | `0.025` | `0.035` | `90.5%` | `+0.378 pp` | `2.105` | Strong late-year smoothing |
| `0.100` | `0.269` | `0.031` | `0.044` | `92.5%` | `+0.299 pp` | `2.085` | Heavy smoothing (noisy accounts) |
| `0.200` | `0.537` | `0.062` | `0.088` | `96.8%` | `+0.129 pp` | `2.041` | Very heavy damping |

> [!IMPORTANT]
> **Why post-fix `tau` (`0.05`) is roughly half the unanchored `tau` (`0.10`):**  
> Including boundary continuity (`anchor_weight = 0.35`) and curvature stiffness (`lambda_d2 = 1.0`) naturally stiffens the quarterly spline against sharp `Q4` bends. As a result, **`tau = 0.05`** under the upgraded architecture achieves the same ~85% shock absorption (`+0.60 pp` `Q4` move vs. `+4.00 pp` unregularized) that previously required `tau = 0.10` under `anchor_weight = 0, lambda_d2 = 0`. If you increase `anchor_weight` or `lambda_d2`, always use `calibrate_tau_by_shock_absorption()` to read off the corresponding `tau`.

### 6.3 Four Vintage-Free Calibration Workflows

#### Workflow 1: Policy Rule via Target Late-Year Q4 Leverage (`calibrate_tau_by_shock_absorption()`)
The simplest, zero-data way to choose `tau` is to specify how much `Q4` movement you are willing to tolerate at `k = 3` per `1.00 pp` discrepancy between published `Q1–Q3` data and the annual forecast:

- To cut the `4.0x` exact whipsaw to **`~0.8x`** (`80%` shock absorption): `target_absorption = 0.80` → **`tau = 0.036`**.
- To cut the `4.0x` exact whipsaw to **`~0.6x`** (`85%` shock absorption): `target_absorption = 0.85` → **`tau = 0.050`**.
- To cut the `4.0x` exact whipsaw to **`~0.4x`** (`90%` shock absorption): `target_absorption = 0.90` → **`tau = 0.076`**.

```r
cal <- calibrate_tau_by_shock_absorption(
  target_absorption = 0.85,
  n_years           = 3L,
  k_ref             = 3L,
  anchor_weight     = 0.35,
  lambda_d2         = 1.0
)
cal$tau                # 0.0497
cal$first_fq_leverage  # 0.600 (vs. 4.000 at tau = 0)
```

Because this mapping depends strictly on the linear KKT geometry rather than a single empirical forecast residual, it **never fails or misfires** when actuals and forecasts happen to align closely in a given quarter.

#### Workflow 2: Automated Data-Driven Calibration from Quarterly History (`calibrate_disagg_params()`)
When you have 3+ years ($`\ge 12`$ non-crisis quarters) of historical quarterly SA real GDP — either for a single economy or a multi-country panel — `calibrate_disagg_params()` tunes both `tau` and `anchor_weight` automatically without needing vintage history:

1. **Separates sub-annual irregular noise from business-cycle signal:** Fits a Huber-robustified 1D state-space model ($`r_t = \mu + x_t + e_t`$ with persistent cycle $`\phi_{\text{cycle}} \in [0.65, 0.98]`$) via grid-initialized `L-BFGS-B` Kalman profile MLE, treating excluded crisis years (`exclude_years = c(2020L, 2021L)`) natively as missing observations so no surrounding fiscal years are lost.
2. **Scales `tau` directly on the squared variance scale (order- and panel-invariant):** Uses $`\hat{\eta}_i = \hat{\sigma}_{\text{irreg},i}^2 / \hat{\sigma}_{\Delta q,i}^2`$. By default (`benchmark_economy = NULL`), every economy — whether calibrated standalone or inside a multi-country panel — receives `tau_i = clamp(mismatch_share * eta_irreg_i, 0.01, 0.25)` (`mismatch_share = 0.025`), so adding or dropping peers never alters an economy's parameters. (Optionally, passing `benchmark_economy = "USA"` anchors `tau_base` on that benchmark and scales peers by `clamp(eta_i / eta_bench, 0.25, 4.0)`.)
3. **Adapts `anchor_weight` to quarterly persistence:** Maps outlier-resistant Spearman lag-1 autocorrelation `acf1_q` linearly onto `w0_range = c(0.15, 0.65)`:
   - Choppy / mean-reverting series (`acf1_q <= 0`) stay at the safe positive floor `w0 = 0.15` (anchored to the Kalman-filtered local mean rather than raw $`r_{\text{last}}`$, preserving $`H = 1`$ well-posedness without chasing noise).
   - Highly persistent series (`acf1_q ~ 0.6`) receive `w0 ~ 0.45`, ensuring smooth momentum hand-offs out of the latest observed quarter.

```r
# Multi-economy panel calibration (independent per economy, no vintages needed)
params_panel <- calibrate_disagg_params(
  quarterly_history = q_panel_df,          # columns: country_code, year, quarter, value
  economy_col       = "country_code",
  exclude_years     = c(2020L, 2021L)
)

# Single-economy calibration (or pass tau = "auto", anchor_weight = "auto" directly)
params_single <- calibrate_disagg_params(obs_history_df)
fit_auto <- disaggregate_growth_tau_kkt(obs_history_df, ann_forecasts, tau = "auto", anchor_weight = "auto")
```

#### Workflow 3: Visual L-Curve Check on Key Series (`sweep_tau_tradeoff()`)
To verify parameter behavior visually on an important forecast round, sweep `tau` and inspect **full-path** `sd_delta_qoq` (vertical axis, which includes `first_jump_pp`) against `abs(y1_error_pp)` (horizontal axis):

```r
lcurve <- sweep_tau_tradeoff(obs_levels, ann_forecasts)
```

Choose `tau` near the "elbow" where the steep drop in `sd_delta_qoq` and `first_jump_pp` flattens out — typically right inside **`[0.03, 0.08]`**.

#### Workflow 4: Simulation Backtest on Historical Quarterly Series (Optional Validation)
Even without archived annual forecast vintages, you can benchmark candidate `(tau, anchor_weight, lambda_d2)` settings on your own historical quarterly GDP data:
1. Loop over historical non-crisis years $`Y`$ (e.g., `2012–2019` and `2023–2025`) and stages $`k \in \{1, 2, 3\}`$.
2. Compute true realized annual growth rates $`(G_Y, G_{Y+1}, G_{Y+2})`$ from the quarterly series, and inject synthetic Year-1 forecast/vintage noise $`\delta_Y \sim \mathcal{N}(0, \sigma_{\text{gap}}^2)`$ reflecting your system's typical update lag (e.g., $`\sigma_{\text{gap}} = 0.15\text{ pp}`$ if annual forecasts refresh quarterly; $`\sigma_{\text{gap}} = 0.30\text{ pp}`$ if annual forecasts only refresh semi-annually).
3. Disaggregate $`(G_Y + \delta_Y, G_{Y+1}, G_{Y+2})`$ given quarters through $`(Y, k)`$ and select the `(tau, anchor_weight)` minimizing RMSE against the realized quarterly growth rates $`q_{Y, k+1..4}`$.
