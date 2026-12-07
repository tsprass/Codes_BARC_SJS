# Codes_BARC_SJS

Reproducible R code, dataset, pre-computed simulation outputs, LaTeX tables, and figures for the paper:

> Pumi, G., Prass, T. S., & Souza, R. R. (2021). *A dynamic model for double bounded time series with chaotic driven conditional averages*. **Scandinavian Journal of Statistics**, 48(1), 68–86. https://doi.org/10.1111/sjos.12439

Implements the dynamical system illustrations, pure-chaotic and covariate-augmented Beta Autoregressive Chaotic ($`\beta`$ARC) Monte Carlo simulation studies (main text and Supplementary Material), and the Southern Brazil stocked hydroelectric energy application using the companion [BTSR](https://github.com/tsprass/BTSR) package ([CRAN](https://CRAN.R-project.org/package=BTSR)).

> **Status:** All dynamical system, Monte Carlo, application, and Supplementary Material scripts (`00` through `04`), compact pre-computed outputs, LaTeX tables, and figures have been reviewed and verified.

Run the scripts from the repository root. Parallel scripts detect available cores automatically; adjust `n_cores` near the top of the simulation/estimation scripts to match your machine.

---

## Scripts

Pre-computed Monte Carlo and application outputs are already included in `results/`, so the heavy simulation scripts (`02 - MC_pure_chaotic.R` and `03 - MC_covariate.R`) only need to be run if you wish to regenerate the full experiments from scratch.

| File | Description |
|---|---|
| `00 - functions.R` | Shared helper functions sourced by scripts `01` through `04` (version-aware BARC multi-step forecaster, chaotic map evaluators for Maps 1–5, unconditional density integrals, starting-value grid selector, two-stage `L-BFGS-B`/`Nelder-Mead` fitter, forecast accuracy metrics, and 3$`\times`$3 joint parameter plotter). Not meant to be run on its own. |
| `01 - dynamical_systems_figures.R` | Generates **Figures 1–4** for the main paper (`fig_01a_*` through `fig_04b_*`: Manneville-Pomeau $`\beta`$ARC(1) paths for $`\nu \in \{6, 120\}`$, Manneville-Pomeau map/path/histogram, and unconditional densities with sample histograms for Maps 1 and 2) and all Section 1 dynamical system figures for the Supplementary Material (`figures/supplementary/fig_S1_*`). |
| `02 - MC_pure_chaotic.R` | Runs the pure-chaotic $`\beta`$ARC Monte Carlo study (1,000 replications, $`n \in \{100, 500, 1000\}`$, $`\nu \in \{10, 40, 120\}`$, $`u_0 \in \{0.2, 0.5, 0.8\} + \pi/100`$) for Map 1 ($`(kx) \bmod 1`$, $`k \in \{3, 5, 7\}`$) and Map 3 (logistic map with known and unknown $`\theta \in \{1, 2, 3, 3.3, 3.6, 3.99\}`$) via `BTSR`. Saves `results/mc_map1.rds`, `results/mc_logistic_fixed.rds`, and `results/mc_logistic_free.rds`. |
| `02 - MC_pure_chaotic_tables_figures.R` | Reads `results/mc_map1.rds`, `results/mc_logistic_fixed.rds`, and `results/mc_logistic_free.rds` and generates **Table 1** (`tables/table_01_mc_map1_nu40.tex`), **Figure 5** (`figures/fig_05_mc_map1_nu40.pdf`), Section 4 Shapiro-Wilk normality $`p`$-values, and all Section 2 Supplementary Material tables (`table_S1_*` to `table_S4_*`) and figures (`figures/supplementary/fig_S2_*`). |
| `03 - MC_covariate.R` | Runs the Supplementary Material Section 3 Monte Carlo experiment (10,000 replications of $`\beta`$ARC(1) with logistic map $`\theta = 3.5`$ and cosine covariate $`x_t = \cos(2\pi t / 365)`$, $`n = 3{,}000`$) via `BTSR`. Saves `results/mc_covariate.rds`. |
| `03 - MC_covariate_tables_figures.R` | Reads `results/mc_covariate.rds` and generates Supplementary Material Section 3 **Table S5** (`tables/table_S5_mc_covariate.tex`), simulated sample path, 4 joint scatter/histogram/boxplot parameter panels, and 3-sample log-likelihood profiles (`figures/supplementary/fig_S3_*`). |
| `04 - application_estimation.R` | Fits $`\beta`$ARC(1) models (Manneville-Pomeau map, `cloglog` link, linear link $`h`$) to the monthly Southern Brazil stocked hydroelectric energy series (`data/EA_mensal_2001a2016.txt`, $`n = 190`$ in-sample, $`h = 6`$ out-of-sample) over a 900-point grid for $`u_0 \in [\pi/1000, 1 - \pi/1000]`$. Saves `results/application_grid.rds`. |
| `04 - application_tables_figures.R` | Reads `data/EA_mensal_2001a2016.txt` and `results/application_grid.rds`, selects Model 1 (smallest in-sample MAPE) and Model 2 (highest log-likelihood), and generates **Tables 2–3** (`tables/table_02_application_fitted.tex`, `tables/table_03_application_accuracy.tex`) and **Figures 6–7** (`figures/fig_06_stocked_energy.pdf`, `figures/fig_07a_forecast_model1.pdf`, `figures/fig_07b_forecast_model2.pdf`). |

### Functions in `00 - functions.R`

| Function | Description |
|---|---|
| `btsr_needs_chaotic_forecast_fix()` | Checks whether the installed `BTSR` version is `<= 1.1.1` (CRAN release prior to the multi-step chaotic forecasting fix). |
| `forecast_barc()` | Computes exact $`h`$-step-ahead $`\beta`$ARC$`(p)`$ forecasts: uses `BTSR`'s native `forecast[, "mut"]` on `BTSR > 1.1.1` and automatically falls back to the exact R recursion on `BTSR <= 1.1.1`. |
| `map_eval()`, `map_orbit()` | Evaluates Maps 1–5 and generates their orbits $`\{T^{t-1}(u_0)\}`$. |
| `uncond_density_map1()`, `uncond_density_map2()` | Numerically integrates the unconditional marginal densities of pure $`\beta`$ARC models for Maps 1 and 2 (**Figures 3–4**). |
| `select_barc_start()` | Selects starting values for $`\nu`$ (and $`\theta`$) by maximizing the log-likelihood over a coarse grid via `BTSR::btsr.extract(model = "BARC", ...)`. |
| `fit_barc_two_stage()` | Two-stage estimation (`L-BFGS-B` followed by `Nelder-Mead`) via `BTSR::btsr.fit(model = "BARC", ...)`. |
| `calc_forecast_metrics()` | Computes MAPE (%), MPE (%), ME, MAE, and RMSE (**Table 3**). |
| `plot_joint_pair()` | Builds the 3$`\times`$3 scatter, marginal density histogram, and marginal boxplot layout used for the Supplementary Material joint parameter figures. |

---

## Data and Results

| Path | Description |
|---|---|
| `data/EA_mensal_2001a2016.txt` | Monthly average proportion of stocked hydroelectric energy in Southern Brazil (Jan 2001 – Apr 2017, $`n = 196`$, in %; source: ONS, <http://www.ons.org.br>). First 190 months used for fitting; last 6 months (Nov 2016 – Apr 2017) reserved for out-of-sample forecasting. |
| `results/mc_map1.rds` | Pre-computed Map 1 pure-chaotic Monte Carlo results (27,000 rows: 1,000 replications $`\times`$ 3 $`k`$ $`\times`$ 3 $`u_0`$ $`\times`$ 3 $`\nu`$). |
| `results/mc_logistic_fixed.rds` | Pre-computed Map 3 (logistic, known $`\theta`$) Monte Carlo results (54,000 rows). |
| `results/mc_logistic_free.rds` | Pre-computed Map 3 (logistic, unknown $`\theta`$) Monte Carlo results (54,000 rows). |
| `results/mc_covariate.rds` | Pre-computed $`\beta`$ARC(1) with cosine covariate Monte Carlo results (10,000 replications). |
| `results/application_grid.rds` | Fitted $`\beta`$ARC(1) results across the 900-point $`u_0`$ grid for the stocked hydroelectric energy series. |
| `tables/` | Generated LaTeX tables for the main paper (`table_01_*` to `table_03_*`) and Supplementary Material (`table_S1_*` to `table_S5_*`). |
| `figures/` | Generated PDF figures for the main paper (`fig_01a_*` to `fig_07b_*`) and Supplementary Material (`figures/supplementary/`). |

---

## Requirements

- **R** (`>= 4.0`; tested on R 4.5.2 and R 4.5.3)
- **[BTSR](https://github.com/tsprass/BTSR)** (install the latest development version with `remotes::install_github("tsprass/BTSR")`, or CRAN `>= 1.1.1`)
- **CRAN packages:**

```r
install.packages(c(
  "BTSR",
  "foreach", "doParallel",
  "ggplot2", "ggpubr"
))
```

> **Reproducibility note:** The scripts in this repository replace the original standalone Fortran shared libraries with the unified `BTSR` package interface (`model = "BARC"`):
> - **Multi-step chaotic forecasting (`BTSR <= 1.1.1`):** `BTSR 1.1.1` on CRAN contains a bug in multi-step-ahead forecasting ($`h \ge 2`$) for chaotic models with $`p \ge 1`$, fixed in the GitHub development version (`> 1.1.1`). `forecast_barc()` in `00 - functions.R` checks `packageVersion("BTSR")` and automatically applies the corrected recursion when running under `BTSR <= 1.1.1`.
> - **Real-data application (`04 - application_estimation.R`):** Because the Manneville-Pomeau log-likelihood over $`n = 190`$ iterations is chaotically sensitive to floating-point trajectories, running the 900-point $`u_0`$ grid with current `BTSR` and Fortran compilers visits different local basins than the original R 3.6.1 binaries; accordingly, `results/application_grid.rds`, Tables 2–3, and Figure 7 reflect the current `BTSR` estimates rather than the exact digits printed in the 2021 manuscript.
> - **Pre-computed Monte Carlo outputs:** `results/mc_map1.rds`, `results/mc_logistic_fixed.rds`, `results/mc_logistic_free.rds`, and `results/mc_covariate.rds` store the original Monte Carlo replications (reproducing Table 1, Figure 5, the Section 4 Shapiro-Wilk $`p`$-values, and the Supplementary Material simulation tables and figures verbatim). Re-running `02 - MC_pure_chaotic.R` or `03 - MC_covariate.R` with `BTSR >= 1.0.0` (which uses R's native RNG) yields different individual realizations with the same sampling distributions.

---

## Citation

If you use this code or the `BTSR` package in your work, please cite:

```bibtex
@article{pumi2021barc,
  author  = {Pumi, Guilherme and Prass, Taiane Schaedler and Souza, Rafael Rig{\~a}o},
  title   = {A dynamic model for double bounded time series with chaotic driven conditional averages},
  journal = {Scandinavian Journal of Statistics},
  year    = {2021},
  volume  = {48},
  number  = {1},
  pages   = {68--86},
  doi     = {10.1111/sjos.12439}
}
```
