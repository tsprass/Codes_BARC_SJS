# ==============================================================================
# Step 4a: Real-data application — Stocked Hydroelectric Energy (South Brazil)
#
# Fits BARC(1) models with the Manneville-Pomeau transformation (map = 4),
# cloglog link (g), and linear link (h) to monthly stocked hydroelectric energy
# in Southern Brazil (`data/EA_mensal_2001a2016.txt`, Jan 2001 - Apr 2017;
# n = 190 in-sample + 6 out-of-sample), across a 900-point grid for u0 in
# [pi/1000, 1 - pi/1000] using two-stage L-BFGS-B -> Nelder-Mead optimization.
#
# Automatically checks `packageVersion("BTSR")` via `forecast_barc()` in
# `00 - functions.R` so out-of-sample forecasts are exact on both CRAN
# `BTSR 1.1.1` and development `BTSR > 1.1.1`.
#
# Saves `results/application_grid.rds`.
# ==============================================================================

source("00 - functions.R")

suppressPackageStartupMessages({
  library(foreach)
  library(doParallel)
})

data_file <- file.path("data", "EA_mensal_2001a2016.txt")
out_dir   <- "results"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

u <- as.numeric(utils::read.table(data_file, header = FALSE)$V1 / 100)
n_total <- length(u)
nnew    <- 6L
nfit    <- n_total - nnew
yfit    <- u[seq_len(nfit)]
yfor    <- u[(nfit + 1L):n_total]

all_u0  <- seq(pi / 1000, 1 - pi / 1000, length.out = 900L)
maxit   <- 1000L
start0  <- list(
  alpha = log(-log(1 - mean(yfit))),
  phi   = 0,
  theta = 0.1,
  nu    = 20
)

n_cores <- 7L # Number of CPU cores for parallel execution (or max(1L, parallel::detectCores() - 1L))
# Optional CLI override: Rscript "04 - application_estimation.R" [n_cores]
args <- commandArgs(trailingOnly = TRUE)
if (length(args) >= 1L && nzchar(args[1L])) {
  n_cores <- max(1L, min(as.integer(args[1L]), parallel::detectCores()))
}
message(sprintf(
  "Running 900-point u0 grid on %d core(s) with BTSR %s (R forecast fallback: %s)...",
  n_cores, as.character(utils::packageVersion("BTSR")),
  btsr_needs_chaotic_forecast_fix()
))

cl <- parallel::makeCluster(n_cores)
doParallel::registerDoParallel(cl)
invisible(parallel::clusterEvalQ(cl, source("00 - functions.R")))

res_list <- tryCatch({
  foreach(
    i = seq_along(all_u0),
    .packages = "BTSR",
    .noexport = "cl"
  ) %dopar% {
    u0 <- all_u0[i]
    fit <- fit_barc_two_stage(
      yt = yfit, nnew = nnew, p = 1L, u0 = u0,
      map = 4L, linkg = "cloglog", linkh = "linear",
      start0 = start0, lower = list(theta = 0, nu = 0),
      upper = list(theta = 1), maxit = maxit
    )

    if (inherits(fit, "try-error") || is.null(fit$coefficients) ||
        any(!is.finite(fit$coefficients))) {
      return(data.frame(
        idx = i, alpha = NA_real_, phi1 = NA_real_, theta = NA_real_, nu = NA_real_,
        u0 = u0, llk = NA_real_,
        MAPE_IN = NA_real_, MPE_IN = NA_real_, ME_IN = NA_real_, MAE_IN = NA_real_, RMSE_IN = NA_real_,
        MAPE_OUT = NA_real_, MPE_OUT = NA_real_, ME_OUT = NA_real_, MAE_OUT = NA_real_, RMSE_OUT = NA_real_,
        Neval = NA_real_, LB = NA_real_,
        se_alpha = NA_real_, se_phi1 = NA_real_, p_alpha = NA_real_, p_phi1 = NA_real_
      ))
    }

    mut    <- as.numeric(fit$fitted.values[, "mut"])
    fc_mu  <- forecast_barc(fit = fit, yt = yfit, nnew = nnew, map = 4L,
                            linkg = "cloglog", linkh = "linear", u0 = u0)
    eps    <- yfit - mut
    lb_p   <- tryCatch(stats::Box.test(eps, lag = 20L, type = "Ljung-Box")$p.value,
                       error = function(e) NA_real_)
    ac_in  <- calc_forecast_metrics(yfit, mut)
    ac_out <- calc_forecast_metrics(yfor, fc_mu)
    neval  <- if (!is.null(fit$counts)) as.numeric(fit$counts[1]) else NA_real_

    se_vals <- c(NA_real_, NA_real_)
    p_vals  <- c(NA_real_, NA_real_)
    if (!is.null(fit$info.Matrix)) {
      vc <- try(solve(fit$info.Matrix), silent = TRUE)
      if (!inherits(vc, "try-error")) {
        se_all  <- sqrt(abs(diag(vc)))
        se_vals <- se_all[1:2]
        z_vals  <- unname(fit$coefficients[1:2]) / se_vals
        p_vals  <- 2 * (1 - stats::pnorm(abs(z_vals)))
      }
    }

    cfs <- unname(fit$coefficients)
    data.frame(
      idx = i, alpha = cfs[1], phi1 = cfs[2], theta = cfs[3], nu = cfs[4],
      u0 = u0, llk = fit$sll,
      MAPE_IN = ac_in["MAPE"], MPE_IN = ac_in["MPE"], ME_IN = ac_in["ME"],
      MAE_IN  = ac_in["MAE"],  RMSE_IN = ac_in["RMSE"],
      MAPE_OUT = ac_out["MAPE"], MPE_OUT = ac_out["MPE"], ME_OUT = ac_out["ME"],
      MAE_OUT  = ac_out["MAE"],  RMSE_OUT = ac_out["RMSE"],
      Neval = neval, LB = lb_p,
      se_alpha = se_vals[1], se_phi1 = se_vals[2],
      p_alpha  = p_vals[1],  p_phi1  = p_vals[2],
      row.names = NULL
    )
  }
}, finally = parallel::stopCluster(cl))

app_grid <- do.call(rbind, res_list)
saveRDS(app_grid, file.path(out_dir, "application_grid.rds"), compress = "xz")
message("Saved ", file.path(out_dir, "application_grid.rds"))
