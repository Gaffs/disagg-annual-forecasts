# Annual-to-Quarterly GDP Growth Disaggregation (`tau`-KKT Method)

Technical guide and reference documentation for [disaggregate_growth_tau_kkt.R](disaggregate_growth_tau_kkt.R) — a standalone, self-contained tidyverse R script that converts multi-year annual-average GDP growth forecasts into smooth quarterly growth paths when part of the first forecast year is already observed.

---

## 1. Overview & Quick Start

Economic institutions often publish 1–5+ years of annual-average GDP growth forecasts alongside quarterly national accounts in which $`k \in \{0, 1, 2, 3\}`$ quarters of the first forecast year are already known. Finding a quarterly growth path that agrees with those annual forecasts sounds simple, but forcing an *exact* match on the first year late in the year (for example, when Q1–Q3 are already published and only Q4 remains unknown) can cause Q4 to swing sharply to absorb even small data noise, revisions, or timing gaps between the quarterly release and the annual forecast.

`disaggregate_growth_tau_kkt()` resolves this trade-off with a single tuning parameter, `tau`, using the Mariano–Murasawa (2003) approximation and a closed-form mixed hard/soft Karush–Kuhn–Tucker (KKT) linear solve. It requires only `tidyverse` and base R (`solve()`, `stats::uniroot()`, `stats::cor()`).

### Minimal Example (Quarterly Levels)

```r
source("disaggregate_growth_tau_kkt.R")

# Observed quarterly GDP levels (contiguous, starting at or before (Y1-1)Q1)
obs_levels <- tibble::tibble(
  year    = c(2025, 2025, 2025, 2025, 2026, 2026, 2026),
  quarter = c(1,    2,    3,    4,    1,    2,    3),
  value   = c(100.0, 100.99, 101.96, 102.01, 102.64, 103.21, 104.29)
)

# Annual-average real GDP growth forecasts (%, consecutive years)
ann_forecasts <- tibble::tibble(
  year           = 2026:2028,
  ann_growth_pct = c(2.33, 2.29, 2.06)
)

# Disaggregate with default tau = 0.10 and unanchored boundary (anchor_weight = 0)
fit <- disaggregate_growth_tau_kkt(obs_levels, ann_forecasts, tau = 0.10)

fit$quarterly     # Combined observed + forecast quarterly path
fit$annual_check  # Target vs. linearized approx vs. true compounded annual growth
fit$diagnostics   # Parameters, variance ratios rho, effective df, and error metrics
```

Passing the same quick-start data across three values of `tau` illustrates the smoothing effect right away (`2026-Q3` observed growth is `+1.05%`, `k = 3`, `anchor_weight = 0`):

| `tau` | `eff. df` | Implied `2026-Q4` q/q | Forecast `SD(Δq/q)` (pp) | Annual Errors: `(2026, 2027, 2028)` (pp) |
| :---: | :---: | :---: | :---: | :---: |
| `0.00` (exact) | `3.000` | `-0.037%` | `0.2428` | `(-0.0010, +0.0010, -0.0026)` |
| `0.06` | `2.200` | `+0.383%` | `0.0484` | `(+0.1072, -0.0025, -0.0004)` |
| `0.10` (default) | `2.130` | `+0.420%` | `0.0314` | `(+0.1167, -0.0028, -0.0002)` |

At `tau = 0.00`, hitting the 2026 annual target almost exactly forces `2026-Q4` down to `-0.037%`, followed by a sharp rebound in 2027. Raising `tau` to `0.10` removes 87% of the quarterly volatility (`0.2428` → `0.0314 pp`) and brings `2026-Q4` to a smooth `+0.420%`, while keeping 2027 and 2028 within `0.003 pp` of target at the cost of a modest `+0.117 pp` deviation in 2026.

### Minimal Example (Quarterly Growth Rates)

You may pass `qoq_pct` instead of `value` (from `(Y1-1)Q2` onward). Set `annualized = TRUE` if the growth rates are annualized (SAAR %):

```r
obs_growth <- tibble::tibble(
  year    = c(2025, 2025, 2025, 2026, 2026, 2026),
  quarter = c(2,    3,    4,    1,    2,    3),
  qoq_pct = c(0.99, 0.96, 0.05, 0.62, 0.55, 1.05)
)

fit_g <- disaggregate_growth_tau_kkt(obs_growth, ann_forecasts, tau = 0.10)
```

### Return Value Schema

| Element | Columns / Fields | Description |
| :--- | :--- | :--- |
| `quarterly` | `year`, `quarter`, `period`, `date`, `fiscal_year`, `fiscal_quarter`, `fy_period`, `status`, `qoq_pct`, `qoq_saar_pct`, `yoy_pct`, `level_index` | Combined observed and forecast quarterly path, labeled by both calendar and fiscal quarters. For growth inputs, `level_index` is normalized to `100` in the prior fiscal year's `FQ1`. |
| `annual_check` | `year`, `fy_label`, `target_ann_pct`, `approx_ann_pct`, `true_ann_pct`, `approx_error_pp`, `total_error_pp` | Reconciles each annual/fiscal target against the linearized Mariano–Murasawa growth (`approx_ann_pct`) and exact compounded annual-average growth (`true_ann_pct`). |
| `diagnostics` | `method`, `tau`, `rho`, `obs_weight_energy`, `exact_years`, `effective_df`, `anchor_weight`, `lambda_d2`, `input_type`, `fy_start_quarter`, `fy_label_by`, `k_observed`, `n_forecast_quarters`, `n_forecast_years`, `carryover_y1_pct`, `sd_delta_qoq`, `max_abs_delta_qoq`, `first_jump_pp`, `max_abs_total_err_pp`, `max_abs_approx_err_pp` | Complete parameter and fit audit trail (`method = "tau_kkt"`). |

### Worked Examples in This Repository

- **[example_imf_public_weo_qnea_disaggregation.R](example_imf_public_weo_qnea_disaggregation.R)** — Multi-economy end-to-end example pulling quarterly SA real GDP (`IMF.STA/QNEA/+`) and annual forecasts (`IMF.RES/WEO/+`) from the unauthenticated IMF SDMX 3.0 public API, with a toggle for the pre-October-2026 consistent QNEA vintage (`2026-09-30`) or latest release, producing quarterly paths and annual reconciliation overview grids.
- **[example_india_rbi_fy_disaggregation.R](example_india_rbi_fy_disaggregation.R)** — Fully offline non-calendar financial-year example (April–March, `fy_start_quarter = 2L`) combining an embedded Indian SA real GDP snapshot with Reserve Bank of India FY2026–27 and FY2027–28 projections.

---

## 2. Conceptual Foundation: Why This Is an Optimization Problem

This section assumes no background in numerical optimization and builds the formulation step by step.

### 2.1 Too Many Unknowns for Too Few Equations

Suppose you have $`H = 3`$ annual forecasts (`2026–2028`) and $`k = 3`$ quarters of `2026` (`Q1–Q3`) are already observed. That leaves:

- **$`n_f = 4H - k = 9`$ unknown quarterly growth rates** (`2026-Q4` through `2028-Q4`), and
- **only $`H = 3`$ annual target equations**.

Because there are far more unknowns than equations, **infinitely many** quarterly paths satisfy the three annual forecasts. One path might zigzag wildly (`+3%`, `-2%`, `+4%`, `-1%`); another glides smoothly around `+0.5%`. To select a single sensible path automatically, we define a mathematical **roughness score** and choose the path with the lowest possible score.

### 2.2 Measuring Smoothness with a Quadratic Scorecard

A natural way to measure roughness is to sum the *squared* quarter-to-quarter changes across the forecast horizon:

```math
\text{Roughness}(\mathbf{r}_f) = \sum_{t=2}^{n_f} \bigl(r_{f,t} - r_{f,t-1}\bigr)^2
```

Squaring each step accomplishes two things:

1. **Symmetry:** An upward jump of `+1 pp` and a downward drop of `-1 pp` are penalized equally (`1`).
2. **Preference for gradual moves:** One sharp `2 pp` jump costs $`2^2 = 4`$, whereas spreading the same change across two `1 pp` steps costs only $`1^2 + 1^2 = 2`$. Minimizing the sum of squares therefore spreads adjustments evenly over time rather than concentrating them in a single quarter.

In matrix shorthand, letting $`\mathbf{D}_1`$ be the first-difference matrix that turns $`\mathbf{r}_f`$ into the vector of adjacent changes $`(r_{f,2} - r_{f,1},\; r_{f,3} - r_{f,2},\; \dots)`$, we write $`\sum_{t=2}^{n_f} (r_{f,t} - r_{f,t-1})^2 = \mathbf{r}_f^\top \mathbf{D}_1^\top \mathbf{D}_1 \mathbf{r}_f`$.

Optionally, you can also penalize:
- the jump from the last observed quarter $`r_{\text{last}}`$ into the first forecast quarter $`r_{f,1}`$ via `anchor_weight` ($`w_0`$): $`w_0 (r_{f,1} - r_{\text{last}})^2`$ (default `0`, see Section 7);
- curvature (changes in slope) via `lambda_d2`: $`\lambda_{d2} \sum_{t=3}^{n_f} (r_{f,t} - 2r_{f,t-1} + r_{f,t-2})^2`$ (default `0`).

### 2.3 Log-Growth Points & the Mariano–Murasawa (2003) Approximation

Strictly speaking, annual-average GDP growth is a nonlinear ratio of 4-quarter sums of GDP levels. To make the problem linear and solvable in one step, the function converts percentage growth rates ($`g_t`$ quarterly, $`G_Y`$ annual) into **log-growth points**:

```math
r_t = 100 \ln\left(1 + \frac{g_t}{100}\right), \qquad R_Y = 100 \ln\left(1 + \frac{G_Y}{100}\right)
```

Under the Mariano–Murasawa (2003) approximation, annual log-growth in year $`Y`$ is a symmetric, triangle-weighted sum of 7 quarterly growth rates spanning $`(Y-1)\text{Q}2`$ through $`Y\text{Q}4`$:

```math
R_Y \approx 0.25\,r_{Y-1,2} + 0.50\,r_{Y-1,3} + 0.75\,r_{Y-1,4} + 1.00\,r_{Y,1} + 0.75\,r_{Y,2} + 0.50\,r_{Y,3} + 0.25\,r_{Y,4}
```

Why these weights? Imagine GDP growing in `Q1` of year $`Y`$: that boost stays in the GDP *level* for all 4 quarters of year $`Y`$, so it gets weight `4/4 = 1.00`. A boost in `Q2` counts in 3 of the 4 quarters of year $`Y`$ (`3/4 = 0.75`), `Q3` counts in 2 (`0.50`), and `Q4` counts in only 1 (`0.25`). Symmetrically, growth late in the prior year carries over into year $`Y`$'s average level (`Q2 = 0.25`, `Q3 = 0.50`, `Q4 = 0.75`). Because the 7 weights sum to `4.0`, any constant quarterly rate $`r_t = r`$ yields $`R_Y = 4r`$, which recovers the exact compounded annual rate with **zero compounding bias**.

Stacking all $`H`$ forecast years forms an $`H \times (3 + 4H)`$ matrix $`\mathbf{W}`$. Separating known observed quarters ($`\mathbf{r}_{\text{obs}}`$, length $`3 + k`$) from unknown forecast quarters ($`\mathbf{r}_f`$, length $`4H - k`$) moves everything known to the right-hand side:

```math
\mathbf{W}_f \mathbf{r}_f \approx \tilde{\mathbf{R}} = \mathbf{R}_{\text{target}} - \mathbf{W}_{\text{obs}} \mathbf{r}_{\text{obs}}
```

Think of $`\tilde{R}_h`$ simply as the **remaining annual log-growth** that the unobserved forecast quarters still need to supply for year $`h`$ after accounting for the quarters already published.

### 2.4 Why Late-Year Exact Matching Causes Whipsaw

When `k = 3` (`FQ1–FQ3` of Year 1 are already observed), the *only* unobserved quarter left in Year 1 is `FQ4`, and its Mariano–Murasawa weight is just **`0.25`**. Consequently:

```math
\text{Annual change in Year 1} \approx 0.25 \times (\text{change in FQ4})
```

Reconciling even a **`0.25 pp`** gap between the observed data and the annual forecast therefore forces `FQ4` to move by **`1.00 pp`** — a **4× amplification**. By contrast, an outer year whose 7-quarter window contains *only* unobserved forecast quarters has plenty of room to hit its annual target smoothly and exactly.

This asymmetry explains why Year 1 (and slightly Year 2 when $`k \ge 2`$) benefits from *soft* tracking slack, while purely unobserved outer years should stay *exact*.

### 2.5 Non-Calendar Financial Years

Because the Mariano–Murasawa triangle weights depend only on how many *quarters* lie inside the target year (not which calendar month begins the year), the entire method is **shift-invariant** across any 4-quarter financial year. Let $`\text{FQ}1\text{–FQ}4`$ denote the four consecutive quarters of a fiscal year:

```math
R_{\text{FY}} \approx 0.25\,r_{\text{FY}-1,\text{FQ}2} + 0.50\,r_{\text{FY}-1,\text{FQ}3} + 0.75\,r_{\text{FY}-1,\text{FQ}4} + 1.00\,r_{\text{FY},\text{FQ}1} + 0.75\,r_{\text{FY},\text{FQ}2} + 0.50\,r_{\text{FY},\text{FQ}3} + 0.25\,r_{\text{FY},\text{FQ}4}
```

The matrix $`\mathbf{W}`$, the observed-weight energies $`\lVert \mathbf{w}_{h,\text{obs}} \rVert_2^2`$, and the KKT solver are completely unchanged; only the mapping between calendar `(year, quarter)` and fiscal `(fiscal_year, fiscal_quarter)` shifts. Use `fy_start_quarter` and `fy_label_by` to specify the alignment:

| `fy_start_quarter` | Fiscal Year Span | Example (`FY2026-27`) with `fy_label_by = "end"` | Same Year with `fy_label_by = "start"` |
| :---: | :--- | :---: | :---: |
| `1` *(default)* | Jan – Dec (calendar year) | `year = 2026` | `year = 2026` |
| `2` | Apr – Mar | `year = 2027` (`2026-Q2` – `2027-Q1`) | `year = 2026` (`2026-Q2` – `2027-Q1`) |
| `3` | Jul – Jun | `year = 2027` (`2026-Q3` – `2027-Q2`) | `year = 2026` (`2026-Q3` – `2027-Q2`) |
| `4` | Oct – Sep | `year = 2027` (`2026-Q4` – `2027-Q3`) | `year = 2026` (`2026-Q4` – `2027-Q3`) |

```r
# April-March fiscal year example (2026-Q2 and 2026-Q3 observed -> k = 2 of FY2026-27)
fit_fy <- disaggregate_growth_tau_kkt(
  observed_q       = obs_apr_mar,
  annual_forecasts = tibble::tibble(year = c(2027L, 2028L), ann_growth_pct = c(7.5, 7.0)),
  tau              = 0.06,
  fy_start_quarter = 2L,
  fy_label_by      = "end"   # "start" with year = c(2026L, 2027L) gives identical output
)
```

---

## 3. The Normalized Variance Ratio $`\rho_h(k)`$ and Why It Matters

The normalized variance ratio $`\rho_h(k)`$ is the heart of how the optimizer balances smoothness against annual forecast accuracy for each year $`h`$ and observation stage $`k`$.

### 3.1 Balancing Two Competing Uncertainties

Every forecasting problem with partially observed years faces two competing sources of variation:

1. **Smoothness prior variance ($`\sigma_{\Delta q}^2`$):** How much you expect a genuine, smooth quarter-to-quarter change in the *forecast* growth rate ($`\Delta r_{f,t} = r_{f,t} - r_{f,t-1}`$) to vary. Smaller $`\sigma_{\Delta q}`$ means you prefer a flatter, calmer quarterly path.
2. **Annual tracking variance ($`\sigma_{A,h}^2`$):** How much annual tracking discrepancy in forecast year $`h`$ you are willing to tolerate due to noise, revisions, or minor timing mismatches baked into the already-observed quarters. Larger $`\sigma_{A,h}`$ means you are willing to miss year $`h`$'s annual target by a wider margin rather than bend the quarterly path sharply.

In statistical estimation (specifically maximum a posteriori / ridge / Kalman-style smoothing), each squared error term is weighted by the **inverse of its variance** (its *precision* — tighter, more reliable targets receive heavier weight):

```math
\text{Total cost}(\mathbf{r}_f) = \sum_{h=1}^{H} \frac{1}{\sigma_{A,h}^2}\bigl(\mathbf{w}_{h,f}^\top \mathbf{r}_f - \tilde{R}_h\bigr)^2 + \frac{1}{\sigma_{\Delta q}^2}\sum_{t=2}^{n_f}\bigl(r_{f,t} - r_{f,t-1}\bigr)^2
```

### 3.2 Deriving $`\rho_h`$ by Rescaling the Objective

Notice that multiplying every term in the cost function by the same positive constant $`\sigma_{\Delta q}^2`$ stretches the vertical axis of the cost surface without moving its lowest point — the winning quarterly path $`\mathbf{r}_f`$ is **identical**. Multiplying through by $`\sigma_{\Delta q}^2`$ simplifies the objective to:

```math
\text{Rescaled cost}(\mathbf{r}_f) = \sum_{h=1}^{H} \frac{1}{\rho_h}\bigl(\mathbf{w}_{h,f}^\top \mathbf{r}_f - \tilde{R}_h\bigr)^2 + \sum_{t=2}^{n_f}\bigl(r_{f,t} - r_{f,t-1}\bigr)^2
```

where the **normalized variance ratio** for year $`h`$ is:

```math
\rho_h \equiv \frac{\sigma_{A,h}^2}{\sigma_{\Delta q}^2}
```

### 3.3 What $`\rho_h`$ Means Intuitively

Because both numerator and denominator are measured in squared percentage points ($`\text{pp}^2`$), the units cancel out: $`\rho_h`$ is a **dimensionless exchange rate** between annual tracking slack and quarterly roughness for forecast year $`h`$.

Its reciprocal, $`\omega_h = 1 / \rho_h`$, is the **weight** (stiffness of the "spring") pulling year $`h`$'s quarterly path toward its annual forecast:

| Value of $`\rho_h`$ | Weight $`\omega_h = 1 / \rho_h`$ | Effect on Forecast Year $`h`$ |
| :---: | :---: | :--- |
| $`\rho_h = 0`$ | $`\omega_h = \infty`$ | **Hard exact constraint:** Zero linearized annual error permitted. |
| Small $`\rho_h`$ (e.g., `0.01–0.03`) | Large (`33–100`) | **Tight soft tracking:** Strongly prioritizes matching the annual target; only slight bending relief. |
| Moderate $`\rho_h`$ (e.g., `0.15–0.30`) | Moderate (`3.3–6.7`) | **Balanced smoothing:** Absorbs late-year whipsaw while staying close to the annual target. |
| Large $`\rho_h`$ (e.g., `> 1.0`) | Small (`< 1.0`) | **Heavy smoothing:** Prioritizes a nearly straight line over matching year $`h`$'s annual forecast. |

Notice also that the optimizer never depends on the *absolute* size of $`\sigma_{A,h}`$ or $`\sigma_{\Delta q}`$ separately — doubling both leaves $`\rho_h`$ and the entire quarterly forecast unchanged. Only their **ratio** matters.

### 3.4 Deriving $`\rho_h(k) = \tau \cdot \lVert \mathbf{w}_{h,\text{obs}} \rVert_2^2`$

Rather than choosing a separate $`\rho_h`$ by hand for every forecast year $`h`$ and every stage $`k`$, this method derives $`\rho_h(k)`$ from elementary probability.

Suppose each *observed* quarterly growth rate $`r_{\text{obs},j}`$ contains a small independent noise, revision, or vintage-discrepancy term $`e_j`$ with variance $`\sigma_e^2`$. Because year $`h`$'s observed contribution is the weighted sum $`\sum_{j \in \text{obs}} W_{h,j}\,r_{\text{obs},j}`$, the basic rule for the variance of a weighted sum of independent errors, $`\mathrm{Var}(\sum_j c_j e_j) = \sum_j c_j^2 \mathrm{Var}(e_j)`$, immediately gives:

```math
\sigma_{A,h}^2(k) = \mathrm{Var}\left(\sum_{j \in \text{obs}} W_{h,j}\,e_j\right) = \sigma_e^2 \sum_{j \in \text{obs}} W_{h,j}^2 = \sigma_e^2\,\lVert \mathbf{w}_{h,\text{obs}} \rVert_2^2
```

Here, $`\lVert \mathbf{w}_{h,\text{obs}} \rVert_2^2 = \sum_{j \in \text{obs}} W_{h,j}^2`$ is called the **observed-weight energy** of forecast year $`h`$ (the sum of squared Mariano–Murasawa weights falling on already-observed quarters). Dividing both sides by $`\sigma_{\Delta q}^2`$ yields:

```math
\rho_h(k) = \tau \cdot \lVert \mathbf{w}_{h,\text{obs}} \rVert_2^2, \qquad \text{where} \quad \tau \equiv \frac{\sigma_e^2}{\sigma_{\Delta q}^2}
```

The exact values of $`\lVert \mathbf{w}_{h,\text{obs}} \rVert_2^2`$ across all four stages of the year are fixed constants of the Mariano–Murasawa triangle:

| Observed Qs in $`Y_1`$ (`k`) | Year 1 $`\lVert \mathbf{w}_{1,\text{obs}} \rVert_2^2`$ | Year 2 $`\lVert \mathbf{w}_{2,\text{obs}} \rVert_2^2`$ | Year 3+ $`\lVert \mathbf{w}_{h,\text{obs}} \rVert_2^2`$ | Exact Hard-Constraint Years ($`\rho_h = 0`$) |
| :---: | :---: | :---: | :---: | :--- |
| `k = 0` (`Y1-1 Q4` latest) | `0.8750` ($`0.25^2 + 0.50^2 + 0.75^2`$) | `0.0000` | `0.0000` | Year 2 and Year 3+ |
| `k = 1` (`Y1 Q1` latest) | `1.8750` ($`0.8750 + 1.00^2`$) | `0.0000` | `0.0000` | Year 2 and Year 3+ |
| `k = 2` (`Y1 Q2` latest) | `2.4375` ($`1.8750 + 0.75^2`$) | `0.0625` ($`0.25^2`$) | `0.0000` | Year 3+ |
| `k = 3` (`Y1 Q3` latest) | `2.6875` ($`2.4375 + 0.50^2`$) | `0.3125` ($`0.25^2 + 0.50^2`$) | `0.0000` | Year 3+ |

### 3.5 Why $`\rho_h(k)`$ Is So Important for the Optimization Problem

Structuring $`\rho_h(k)`$ this way solves four practical problems simultaneously:

1. **Automatic $`k`$-adaptation:** As new quarterly data arrive during the year (`k = 0 → 3`), Year 1's $`\rho_1(k)`$ more than triples (`0.875τ → 2.6875τ`). Smoothing automatically intensifies exactly when fewer free quarters remain and the risk of a `Q4` whipsaw peaks.
2. **Automatic horizon decay:** At `k = 3`, Year 2 overlaps with `Y1-Q2` and `Y1-Q3` (`0.25` and `0.50`), so $`\rho_2(3) = 0.3125\tau`$ is **8.6× smaller** than $`\rho_1(3) = 2.6875\tau`$. Year 2 gets a gentle shock absorber against `Y1-Q2`/`Q3` noise while remaining much more tightly pinned than Year 1.
3. **Prevents collapse to a flat line (exact outer constraints):** Whenever *no* observed quarters fall inside a year's 7-quarter triangle window (Year 3+ always, and Year 2 when $`k \le 1`$), there is no observed noise entering that row: $`\lVert \mathbf{w}_{h,\text{obs}} \rVert_2^2 = 0`$, so $`\rho_h(k) = 0`$. The optimizer enforces those years **exactly**, anchoring the medium-term forecast level and preventing excessive smoothing from flattening the entire path into constant growth.
4. **One interpretable knob:** Instead of hand-tuning separate weights for Year 1, Year 2, Year 3, and each stage $`k \in \{0, 1, 2, 3\}`$, you choose just **one** dimensionless parameter `tau`.

---

## 4. How the Problem Is Solved: KKT Saddle-Point Systems Explained Simply

This section walks through the exact algebra used by `solve_tau_kkt()` in plain language.

### 4.1 Warm-Up: Minimizing an Unconstrained Quadratic "Bowl"

In first-year calculus, to find the bottom of a smooth U-shaped curve like $`f(x) = a x^2 - 2bx`$ (with $`a > 0`$), you take the derivative, set it to zero, and solve a single linear equation:

```math
f'(x) = 2ax - 2b = 0 \quad \Longrightarrow \quad ax = b
```

The exact same idea works in multiple dimensions when we choose all $`n_f`$ forecast quarters $`\mathbf{r}_f`$ simultaneously. Because every term in our cost function is quadratic (a multidimensional "bowl"), the unique minimum sits where every partial derivative is zero — again yielding a system of linear equations.

Write the smoothness penalty matrix and optional boundary anchor term as:

```math
\mathbf{P} = \mathbf{D}_1^\top \mathbf{D}_1 + w_0 \mathbf{e}_1 \mathbf{e}_1^\top + \lambda_{d2} \mathbf{D}_2^\top \mathbf{D}_2, \qquad \mathbf{p}_0 = w_0 r_{\text{last}} \mathbf{e}_1
```

where $`w_0 =`$ `anchor_weight`, $`\mathbf{e}_1 = (1, 0, \dots, 0)^\top`$ picks out the first forecast quarter $`r_{f,1}`$, and $`\mathbf{D}_2`$ is the optional second-difference matrix. Note that $`\mathbf{r}_f^\top \mathbf{P} \mathbf{r}_f - 2\mathbf{p}_0^\top \mathbf{r}_f`$ is just the matrix shorthand for the sum of squared quarterly steps (plus the optional anchor and curvature terms, dropping the constant $`w_0 r_{\text{last}}^2`$ that does not affect the minimum).

### 4.2 Splitting Years into Soft ($`S`$) and Exact ($`E`$)

Using the normalized variance ratios $`\rho_h(k) = \tau \lVert \mathbf{w}_{h,\text{obs}} \rVert_2^2`$, partition the forecast years into two groups:

- **Soft years** $`S = \{h : \rho_h > 0\}`$, weighted by $`\boldsymbol{\Omega}_S = \mathrm{diag}(1/\rho_h)_{h \in S}`$. These act like elastic springs pulling the quarterly path toward target — they enter the objective directly and simply add $`\mathbf{W}_S^\top \boldsymbol{\Omega}_S \mathbf{W}_S`$ to the bowl's curvature matrix $`\mathbf{P}`$:

  $`\displaystyle \mathbf{H} = \mathbf{P} + \mathbf{W}_S^\top \boldsymbol{\Omega}_S \mathbf{W}_S`$

- **Exact years** $`E = \{h : \rho_h = 0\}`$. Because dividing by zero is impossible, we cannot put $`1/0`$ in the objective. Instead, we enforce them as strict equations that the solution *must* satisfy:

  $`\displaystyle \mathbf{W}_E \mathbf{r}_f = \tilde{\mathbf{R}}_E`$

The complete constrained optimization problem is therefore:

```math
\min_{\mathbf{r}_f} \; \bigl(\mathbf{W}_S \mathbf{r}_f - \tilde{\mathbf{R}}_S\bigr)^\top \boldsymbol{\Omega}_S \bigl(\mathbf{W}_S \mathbf{r}_f - \tilde{\mathbf{R}}_S\bigr) + \mathbf{r}_f^\top \mathbf{P} \mathbf{r}_f - 2\,\mathbf{p}_0^\top \mathbf{r}_f \quad \text{subject to} \quad \mathbf{W}_E \mathbf{r}_f = \tilde{\mathbf{R}}_E
```

### 4.3 Enforcing Exact Equations with Lagrange Multipliers

How do you find the lowest point of a smooth bowl while staying strictly on a flat slice defined by $`\mathbf{W}_E \mathbf{r}_f = \tilde{\mathbf{R}}_E`$?

You introduce one auxiliary variable $`\mu_h`$ (a **Lagrange multiplier**) for each exact year $`h \in E`$, and form the **Lagrangian**:

```math
\mathcal{L}(\mathbf{r}_f, \boldsymbol{\mu}) = \text{Objective}(\mathbf{r}_f) + 2\,\boldsymbol{\mu}^\top \bigl(\mathbf{W}_E \mathbf{r}_f - \tilde{\mathbf{R}}_E\bigr)
```

Intuitively, each $`\mu_h`$ acts like a **constraint force** (often called a *shadow price* in economics): it measures exactly how hard you have to push against the smoothness objective to force exact year $`h`$ to hit its annual target. (The factor of $`2`$ simply cancels the `2`s from differentiating squares.)

Taking partial derivatives with respect to both $`\mathbf{r}_f`$ and $`\boldsymbol{\mu}`$ and setting them to zero gives the **Karush–Kuhn–Tucker (KKT) optimality conditions**:

1. **Balance of forces (stationarity, $`\partial \mathcal{L} / \partial \mathbf{r}_f = \mathbf{0}`$):**

   $`\displaystyle \mathbf{H}\,\mathbf{r}_f + \mathbf{W}_E^\top \boldsymbol{\mu} = \mathbf{p}_0 + \mathbf{W}_S^\top \boldsymbol{\Omega}_S \tilde{\mathbf{R}}_S`$

   The internal smoothing and soft-year pulls ($`\mathbf{H}\mathbf{r}_f`$ vs. right-hand side) are balanced exactly by the exact-constraint forces ($`\mathbf{W}_E^\top \boldsymbol{\mu}`$).
2. **Exact feasibility ($`\partial \mathcal{L} / \partial \boldsymbol{\mu} = \mathbf{0}`$):**

   $`\displaystyle \mathbf{W}_E\,\mathbf{r}_f = \tilde{\mathbf{R}}_E`$

   Every exact year hits its linearized Mariano–Murasawa annual target with zero error.

### 4.4 The KKT Saddle-Point System

Stacking those two equations into a single block matrix gives the **KKT saddle-point system**:

```math
\begin{bmatrix} \mathbf{H} & \mathbf{W}_E^\top \\ \mathbf{W}_E & \mathbf{0} \end{bmatrix} \begin{bmatrix} \mathbf{r}_f \\ \boldsymbol{\mu} \end{bmatrix} = \begin{bmatrix} \mathbf{p}_0 + \mathbf{W}_S^\top \boldsymbol{\Omega}_S \tilde{\mathbf{R}}_S \\ \tilde{\mathbf{R}}_E \end{bmatrix}
```

Three helpful facts demystify this matrix:

- **Why "saddle-point"?** Because $`\mathcal{L}(\mathbf{r}_f, \boldsymbol{\mu})`$ curves *upward* like a bowl in $`\mathbf{r}_f`$ (minimizing) and is flat/opposed in $`\boldsymbol{\mu}`$ (maximizing the constraint enforcement), creating a saddle shape — reflected mathematically by the $`\mathbf{0}`$ block in the lower-right corner.
- **Why is the answer guaranteed to be the best one?** Because the objective is strictly convex (a single upward bowl with no multiple local valleys) and the exact constraints are linear, there is **exactly one** solution $`(\mathbf{r}_f^*, \boldsymbol{\mu}^*)`$, and it is guaranteed to be the unique global minimum.
- **Why is it so fast and reliable?** Despite solving a constrained optimization problem, the entire calculation reduces to **one single linear equation solve** — `solve(KKT, rhs)` in base R. There are no iterations, no starting guesses, no convergence failures, and machine-precision accuracy (`~1e-15`). We extract the first $`n_f`$ entries as $`\mathbf{r}_f^*`$ and discard the multipliers $`\boldsymbol{\mu}^*`$.

`solve_tau_kkt()` automatically dispatches among the three special cases of this same system:

- **All exact ($`S = \emptyset`$):** e.g., `tau = 0` — solves the pure KKT system (or direct `solve(W_f, R_tilde)` if $`n_f = n_h`$).
- **Mixed hard/soft ($`E \ne \emptyset`$ and $`S \ne \emptyset`$):** the typical case for $`H \ge 3`$ (or $`H = 2, k \le 1`$) with `tau > 0`.
- **All soft ($`E = \emptyset`$):** e.g., $`H = 1`$, or $`H = 2, k \ge 2`$ with `tau > 0` — solves $`\mathbf{H}\,\mathbf{r}_f = \mathbf{p}_0 + \mathbf{W}_S^\top \boldsymbol{\Omega}_S \tilde{\mathbf{R}}_S`$ directly.

### 4.5 Effective Degrees of Freedom ($`\mathrm{df}_{\text{eff}}`$)

How strongly is `tau` actually smoothing the forecasts? A clean, scale-free summary is the **effective degrees of freedom** $`\mathrm{df}_{\text{eff}}`$. Think of it as *"how many annual targets the smoother is effectively chasing"*:

- Each **exact** year contributes a full `1.0` degree of freedom (it tracks 100% of a `1 pp` shift in its target).
- Each **soft** year contributes a fraction strictly between `0` and `1` (e.g., `0.13` if smoothing absorbs 87% of a shock to that year).

Writing $`\mathbf{K}_{11}`$ for the top-left $`n_f \times n_f`$ block of the inverse KKT matrix:

```math
\mathrm{df}_{\text{eff}} = \lvert E \rvert + \mathrm{tr}\bigl(\boldsymbol{\Omega}_S \mathbf{W}_S \mathbf{K}_{11} \mathbf{W}_S^\top\bigr)
```

where $`\lvert E \rvert`$ is the count of exact years and $`\mathrm{tr}(\cdot)`$ is the sum of diagonal elements. When `tau = 0`, $`\mathrm{df}_{\text{eff}} = H`$. For $`H = 3`$ and practical `tau > 0`, $`\mathrm{df}_{\text{eff}}`$ falls automatically as `k` rises from `0` to `3` while staying naturally between `2` and `3` (for example, `2.994 → 2.946 → 2.720 → 2.196` at `tau = 0.06`–`0.062` on the quick-start data).

### 4.6 Edge Cases & Reading Annual Errors

- **`tau = 0`:** Exact linear Mariano–Murasawa KKT solve across all years (`approx_ann_pct == target_ann_pct` to machine precision).
- **`H = 1, k = 3`:** Only 1 forecast quarter exists, so $`\mathbf{D}_1`$ is empty; with `anchor_weight = 0`, the single unknown quarter matches the Year-1 target directly.
- **`approx_error_pp` vs. `total_error_pp`:**
  - `approx_error_pp = true_ann_pct - approx_ann_pct` captures only the tiny log-linearization curvature difference between the Mariano–Murasawa approximation and exact compounded annual-average GDP levels (typically `< 0.005 pp` for normal growth rates, up to `0.03–0.05 pp` during very steep multi-year growth swings).
  - `total_error_pp = true_ann_pct - target_ann_pct` equals `approx_error_pp` plus any intentional smoothing deviation on soft years (Year 1, and Year 2 when $`k \ge 2`$).

---

## 5. Complete Function Reference

### `disaggregate_growth_tau_kkt()`

| Argument | Default | Description |
| :--- | :--- | :--- |
| `observed_q` | *(required)* | Data frame/tibble with `year`, `quarter`, and `value` (levels) or `qoq_pct` (growth %). Contiguous, no duplicates, ending in `k in 0:3` of the first forecast year. |
| `annual_forecasts` | *(required)* | Data frame/tibble with consecutive integer `year` and numeric `ann_growth_pct > -100`. |
| `tau` | `0.10` | Single finite number $`\ge 0`$. Structural noise-to-signal ratio $`\sigma_e^2 / \sigma_{\Delta q}^2`$. Set `0` for exact linear KKT. |
| `anchor_weight` | `0` | Single finite number $`\ge 0`$. Weight on $`(r_{f,1} - r_{\text{last}})^2`$ tying the first forecast quarter to the last observed quarter. |
| `lambda_d2` | `0` | Single finite number $`\ge 0`$. Optional second-difference (curvature) penalty relative to first differences. |
| `input_type` | `"auto"` | `"auto"` (prefers `value` if both columns exist), `"level"`, or `"growth"`. |
| `annualized` | `FALSE` | If `TRUE` and input is growth rates, converts SAAR % to quarterly % via $`(1 + g/100)^{1/4} - 1`$. |
| `fy_start_quarter` | `1L` | Calendar quarter in `1:4` starting each financial year (`1 = Jan–Dec`, `2 = Apr–Mar`, `3 = Jul–Jun`, `4 = Oct–Sep`). |
| `fy_label_by` | `"end"` | Labeling convention for `annual_forecasts$year`: `"end"` (e.g., `2027` = Apr 2026 – Mar 2027) or `"start"` (e.g., `2026` = Apr 2026 – Mar 2027). Ignored when `fy_start_quarter == 1L`. |

### Supporting Calibration & Diagnostic Helpers

All four helpers also accept `fy_start_quarter = 1L` and `fy_label_by = "end"` so tuning, L-curves, and cross-country volatility ratios align consistently on the same fiscal calendar:

- **`sweep_tau_tradeoff(observed_q, annual_forecasts, tau_grid, ...)`**
  Evaluates `disaggregate_growth_tau_kkt()` across `tau_grid` (default `c(0, 10^seq(-3, 0.5, length.out = 30L))`) and returns `tau`, `rho_y1`, `rho_y2`, `effective_df`, `sd_delta_qoq`, `max_abs_delta_qoq`, `first_jump_pp`, `y1_error_pp`, `max_outer_error_pp`, and `max_abs_total_err_pp` for L-curve inspection.
- **`calibrate_benchmark_tau_by_y1_error(observed_q, annual_forecasts, target_y1_err_pp, interval = c(1e-4, 5), ...)`**
  Uses `stats::uniroot()` to find the `tau` whose maximum `|Year-1 error|` across `k = 0..k_obs` equals `target_y1_err_pp`. Raises an informative error showing the achievable `[lo_err, hi_err]` range when `target_y1_err_pp` exceeds the flat-path ceiling (or falls below the `interval` minimum).
- **`compute_economy_volatility_stats(quarterly_history, ...)`**
  Computes scale-free relative volatility $`V_i = \text{vol}(\Delta q_i) / \text{vol}(\Delta G_i)`$ and consecutive-pair lag-1 autocorrelation `acf1_q` (default `scale_method = "mad"`, `acf_method = "auto"` → Spearman for MAD/IQR and Pearson for SD). Abnormal calendar years (default `exclude_years = c(2020L, 2021L)`) are dropped *after* computing growth rates and *before* taking differences or lag pairs; any fiscal year overlapping an excluded calendar year is also excluded from annual volatility so rebound jumps never leak into estimates.
- **`calibrate_tau_cross_country(quarterly_history, benchmark_economy = "USA", tau_bench = 0.0615, ...)`**
  Scales `tau_bench` across multiple economies via $`\tau_i = \tau_{\text{bench}} \cdot \mathrm{clamp}\bigl((V_i / V_{\text{bench}})^{\text{power}}, m_{\min}, m_{\max}\bigr)`$ (default `power = 1`, `multiplier_bounds = c(0.25, 4)`, `w0_bench = 0`).

**Input validation:** All functions reject non-contiguous observed quarters, duplicate `(year, quarter)` rows, `fy_start_quarter` outside `1:4`, `k = 4` (full first forecast year already observed), missing prior-FY `FQ1` level or `FQ2..last` growth, non-consecutive forecast years, `ann_growth_pct <= -100`, and negative or non-finite values of `tau`, `anchor_weight`, and `lambda_d2`.

---

## 6. Understanding and Calibrating `tau`

### 6.1 Structural Meaning

```math
\tau = \frac{\sigma_e^2}{\sigma_{\Delta q}^2}
```

`tau` compares two quantities in the same units:
- **Numerator ($`\sigma_e^2`$):** Expected variance of per-quarter noise, revision risk, or minor vintage mismatch in the observed quarterly series.
- **Denominator ($`\sigma_{\Delta q}^2`$):** Expected variance of a genuine quarter-to-quarter change in the smooth forecast growth path.

- **Small `tau` (`0.01–0.03`):** High trust in observed quarters; forecast growth bends hard to chase the Year-1 annual target.
- **Moderate `tau` (`0.05–0.15`):** Practical working zone; removes most late-year whipsaw while keeping Year 1 close to target and Year 2 nearly exact.
- **Large `tau` (`> 0.50`):** Diminishing returns on Year-1 smoothing while loosening Year 2 (since $`\rho_2 = 0.3125\tau`$ at `k = 3`).

### 6.2 Universal Shock-Absorption Reference Table (`k = 3, H = 3, anchor_weight = 0`)

Because the linear system depends only on `W` and `tau`, the percentage of a pure `1.00 pp` Year-1 target shock ($`\tilde{\mathbf{R}} = (1, 0, 0)^\top`$) absorbed as Year-1 residual is identical for every dataset:

| `tau` | $`\rho_1`$ (`k=3`) | $`\rho_2`$ (`k=3`) | Shock Absorbed $`\phi_1(\tau)`$ | Year-2 Leakage | `eff. df` | `Q4` Move per `1 pp` Shock |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `0.000` | `0.000` | `0.000` | `0.000` (exact) | `0.0000` | `3.000` | `+4.000 pp` |
| `0.010` | `0.027` | `0.003` | `0.398` | `0.0047` | `2.602` | `+2.409 pp` |
| `0.020` | `0.054` | `0.006` | `0.569` | `0.0068` | `2.430` | `+1.724 pp` |
| `0.050` | `0.134` | `0.016` | `0.767` | `0.0091` | `2.231` | `+0.932 pp` |
| `0.100` | `0.269` | `0.031` | `0.868` | `0.0103` | `2.130` | `+0.529 pp` |
| `0.150` | `0.403` | `0.047` | `0.907` | `0.0108` | `2.089` | `+0.371 pp` |
| `0.200` | `0.537` | `0.062` | `0.929` | `0.0110` | `2.067` | `+0.286 pp` |
| `0.500` | `1.344` | `0.156` | `0.970` | `0.0115` | `2.022` | `+0.122 pp` |
| `1.000` | `2.688` | `0.312` | `0.984` | `0.0115` | `2.000` | `+0.064 pp` |

At **`tau = 0.05`–`0.10`**, the smoother absorbs **77%–87%** of a pure Year-1 shock, leaks only **~1%** into Year 2, and leaves `eff. df` right around **`2.13–2.23`**. Pushing past `tau = 0.50` barely changes Year 1 while steadily giving Year 2 more slack to drift.

### 6.3 Four Ways to Calibrate `tau`

1. **Rule of thumb + L-curve check (recommended for a single series):**
   Start in **`[0.05, 0.10]`**, run `sweep_tau_tradeoff()`, and plot `max_abs_total_err_pp` (horizontal axis) against `sd_delta_qoq` (vertical axis). A well-chosen `tau` sits near the "elbow" where large reductions in volatility have already been captured without sliding far out onto the flat right tail.

2. **Benchmark Year-1 error tolerance (`calibrate_benchmark_tau_by_y1_error()`):**
   Set `target_y1_err_pp` to the largest Year-1 discrepancy you consider tolerable on a clean reference series (for example, `0.10 pp` or roughly `0.15–0.20 × SD` of historical quarterly growth, excluding extreme crisis years):

   ```r
   sol <- calibrate_benchmark_tau_by_y1_error(
     observed_q       = obs_levels,
     annual_forecasts = ann_forecasts,
     target_y1_err_pp = 0.10,
     anchor_weight    = 0
   )
   # On the quick-start data: tau_bench = 0.0444 (worst stage k = 3)
   ```

   > [!WARNING]
   > **Beware the flat-path ceiling at `k = 3`.** Because `Q4` enters Year 1's annual average with weight `0.25`, even a completely flat forecast (`tau → ∞`) produces a finite maximum Year-1 deviation. On the quick-start example above, the flat-path asymptote is **`0.1401 pp`** (`SD(Δq/q) = 0`, `eff. df = 1.000`, `2027 err = +0.0508 pp`):
   > - Targeting `0.10 pp` sits comfortably below the ceiling and yields a clean **`tau = 0.0444`**.
   > - Targeting anything *above* `0.1401 pp` is mathematically impossible and raises an error.
   > - Targeting *just below* `0.1401 pp` (say `0.135 pp`) forces `tau` to explode into the double digits, flattening the entire forecast and unnecessarily loosening Year 2.

3. **Multi-economy relative-volatility scaling (`calibrate_tau_cross_country()`):**
   When disaggregating a panel of economies, calibrate `tau_bench` once on a clean benchmark economy, then scale for each economy $`i`$ using its historical ratio of quarterly choppiness to annual growth swings, $`V_i = \text{MAD}(\Delta q_i) / \text{MAD}(\Delta G_i)`$:

   $`\displaystyle \tau_i = \tau_{\text{bench}} \cdot \mathrm{clamp}\left(\frac{V_i}{V_{\text{bench}}},\; 0.25,\; 4\right)`$

   Using first differences ($`\Delta q`$ and $`\Delta G`$) removes slow structural trend shifts, and using `MAD` (median absolute deviation) protects against isolated outliers. Economies whose quarterly GDP bounces wildly relative to annual swings get a higher `tau` (stronger Year-1 damping); smoother economies get a lower `tau` (tighter annual tracking).

   *Why not solve `|Year-1 error| = target` independently for every economy in a panel?* Two reasons:
   - **Infeasibility:** Any economy with `k < 3` cannot be evaluated at `k = 3`, and any economy whose observed quarters already align closely with its annual target will hit its flat-path ceiling well below the error target.
   - **Overfitting one-off gaps:** When a single economy has a large temporary gap between late-year releases and an outdated annual forecast, forcing a small fixed Year-1 error drives `tau` near `0`, reproducing the very `Q4` whipsaw you wanted to smooth away.

4. **Single uniform `tau` across a panel:**
   For maximum simplicity and transparency, apply one shared `tau` (e.g., `0.06` or `0.10`) to every economy. Because $`\rho_h(k) = \tau \lVert \mathbf{w}_{h,\text{obs}} \rVert_2^2`$, partial-year $`k`$-adaptation and exact outer years still operate automatically.

---

## 7. Understanding and Calibrating `anchor_weight` ($`w_0`$)

### 7.1 What `anchor_weight` Does

`anchor_weight` ($`w_0 \ge 0`$) adds one extra term to the smoothness penalty:

```math
w_0 \cdot \bigl(r_{f,1} - r_{\text{last}}\bigr)^2
```

When **`anchor_weight = 0`** (the function's default), quarter-to-quarter volatility is penalized strictly *inside* the forecast horizon — the step between the last observed quarter $`r_{\text{last}}`$ and the first forecast quarter $`r_{f,1}`$ is completely unconstrained.

Setting `anchor_weight > 0` adds a spring pulling $`r_{f,1}`$ toward $`r_{\text{last}}`$:
- `w0 = 0.20` gives that boundary link 20% of the stiffness of an interior forecast step.
- `w0 = 1.00` treats the observed-to-forecast step identically to an interior step between two forecast quarters.

### 7.2 Concrete Effect on the Quick-Start Example (`tau = 0.10`)

On the quick-start data (where `2026-Q3` surged to `+1.05%`), increasing `anchor_weight` visibly pulls `2026-Q4` upward — but at a cost to both annual reconciliation and interior smoothness:

| `anchor_weight` (`w0`) | `eff. df` | `2026-Q4` q/q | Boundary Jump | Forecast `SD(Δq/q)` (pp) | Annual Errors: `(2026, 2027, 2028)` (pp) |
| :---: | :---: | :---: | :---: | :---: | :---: |
| **`0.00`** (default) | `2.130` | `+0.420%` | `0.626 pp` | `0.0314` | `(+0.1167, -0.0028, -0.0002)` |
| `0.20` | `2.116` | `+0.484%` | `0.563 pp` | `0.0029` | `(+0.1331, -0.0019, +0.0001)` |
| `1.00` | `2.079` | `+0.647%` | `0.400 pp` | `0.0724` | `(+0.1751, +0.0005, +0.0008)` |

Notice the instructive pitfall at `w0 = 1.00`: anchoring hard to a strong `2026-Q3` print drags `2026-Q4` up to `+0.647%`, forcing the rest of the forecast path to decelerate *more* sharply afterward — **more than doubling** interior forecast volatility (`0.0314` → `0.0724 pp`) while inflating the 2026 annual error by 50% (`+0.117` → `+0.175 pp`).

### 7.3 Why `anchor_weight = 0` Is Recommended by Default

1. **Avoids chasing transitory noise and mean reversion:** Single-quarter GDP prints frequently contain temporary spikes, weather/strike effects, or measurement noise. Pulling $`r_{f,1}`$ toward a noisy or mean-reverting $`r_{\text{last}}`$ propagates a temporary blip straight into the forecast.
2. **Protects Year-1 tracking:** Whenever $`r_{\text{last}}`$ diverges from the annual forecast pace, anchoring fights directly against the Year-1 annual target and pushes up the flat-path ceiling.
3. **Avoids two-parameter coupling:** With `w0 = 0`, you calibrate only `tau` — there is no interaction between `tau` and `w0`.

### 7.4 When `anchor_weight = 0` May Be Questionable

Using `anchor_weight = 0` can produce an uncomfortably sharp step between $`r_{\text{last}}`$ and $`r_{f,1}`$ when **all three** of the following hold:
- The economy exhibits **strong positive quarterly persistence** (a high quarter tends to be followed by another high quarter, rather than reverting).
- The latest observed quarter is judged to reflect a **genuine cyclical turning point** rather than transitory noise or a vintage gap.
- You require a visually smooth transition out of the latest historical quarter (for example, in a near-term outlook chart).

### 7.5 How to Calibrate `anchor_weight` (If You Enable It)

| Range | Interpretation | Typical Role |
| :---: | :--- | :--- |
| **`0.00`** | Completely unanchored. | **Default** — simplest, cleanest, robust against noise and mean reversion. |
| **`0.10 – 0.30`** | Mild boundary pull (10%–30% of an interior link). | Reasonable compromise for persistent, low-noise series when smoother hand-offs are needed. |
| **`1.00`** | Full interior-equivalent weight. | Generally too strong; risks distorting Year-1 targets and creating rebound swings inside the forecast. |

Follow three guardrails whenever `anchor_weight > 0`:

1. **Check quarterly persistence first (`Spearman acf1 > 0`):** Never anchor a series whose quarterly growth rates have zero or negative lag-1 autocorrelation (mean-reverting series should always stay at `w0 = 0`). Use **Spearman** rank autocorrelation rather than Pearson so isolated outlier quarters cannot flip the sign.
2. **Scale inversely with volatility across economies:** In a panel, noisier economies deserve a *larger* `tau` (more Year-1 damping) and a *smaller* `w0` (less trust in the latest single print). Setting `w0_bench` in `(0, 1)` inside `calibrate_tau_cross_country(..., w0_bench = 0.20, gate_w0_by_acf1 = TRUE)` applies a bounded inverse odds-ratio rule automatically:

   $`\displaystyle w_{0,i}^{\text{raw}} = \frac{1}{1 + \frac{1 - w_{0,\text{bench}}}{w_{0,\text{bench}}}\left(\frac{V_i}{V_{\text{bench}}}\right)^{\text{power}}} \in (0, 1)`$

   and automatically sets `anchor_weight = 0` whenever `acf1_q <= 0`.
3. **Recalibrate `tau` jointly with `w0`:** Because `anchor_weight > 0` already restricts how much $`r_{f,1}`$ can move, keeping an unanchored `tau` fixed after turning on `w0` will raise `|Year-1 error|`. Always re-run `calibrate_benchmark_tau_by_y1_error()` or `sweep_tau_tradeoff()` with your chosen `anchor_weight`.

### Bottom Line

Start with **`anchor_weight = 0`** and **`tau` in `[0.05, 0.10]`** (or volatility-scaled `tau_i` across a panel). Only introduce a mild `anchor_weight` in `[0.10, 0.25]` — gated by `Spearman acf1 > 0` and paired with a fresh `tau` calibration — if persistent series show jarring, economically implausible jumps at the observed-to-forecast boundary.
