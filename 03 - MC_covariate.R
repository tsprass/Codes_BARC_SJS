# ==============================================================================
# Step 3a: Monte Carlo simulation for BARC(1) with covariate (Supplementary S3)
#
# Runs 10,000 replications of the BARC(1) model with logistic map (theta = 3.5,
# u0 = pi/4), logit link, linear link h, alpha = 0.6, beta = 0.5, phi = 0.2,
# nu = 20, cosine covariate x_t = cos(2*pi*t / 365), and n = 3,000, using
# Nelder-Mead via `BTSR::btsr.fit(model = "BARC", ...)`.
#
# Saves `results/mc_covariate.rds`.
#
# Note: Pre-computed outputs are already included in `results/mc_covariate.rds`.
#       Run this script only if regenerating the 10,000 replications from scratch.
# ==============================================================================

source("00 - functions.R")

suppressPackageStartupMessages({
  library(foreach)
  library(doParallel)
})

out_dir   <- "results"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

n_rep     <- 10000L
base_seed <- 978548L
n         <- 3000L
maxit     <- 2000L

alpha <- 0.6
beta  <- 0.5
phi   <- 0.2
theta <- 3.5
nu    <- 20
u0    <- pi / 4
map   <- 3L
xreg  <- matrix(cos(2 * pi * seq_len(n) / 365), ncol = 1)

n_cores <- 7L # Number of CPU cores for parallel execution (or max(1L, parallel::detectCores() - 1L))
# Optional CLI override: Rscript "03 - MC_covariate.R" [n_cores]
args <- commandArgs(trailingOnly = TRUE)
if (length(args) >= 1L && nzchar(args[1L])) {
  n_cores <- max(1L, min(as.integer(args[1L]), parallel::detectCores()))
}
cl <- parallel::makeCluster(n_cores)
doParallel::registerDoParallel(cl)

res_mat <- tryCatch({
  foreach(
    r = seq_len(n_rep),
    .combine = rbind,
    .packages = "BTSR",
    .export = c("base_seed", "n", "xreg", "alpha", "beta", "phi", "theta",
                "nu", "u0", "map", "maxit"),
    .noexport = "cl"
  ) %dopar% {
    set.seed(base_seed + 10L * r)
    yfit <- BTSR::btsr.sim(
      model = "BARC", n = n, burn = 0L, complete = FALSE,
      xreg = xreg,
      coefs = list(alpha = alpha, beta = beta, phi = phi,
                   theta = theta, nu = nu, u0 = u0),
      map = map, linkg = "logit", linkh = "linear"
    )

    gy <- log(yfit / (1 - yfit))
    mm <- stats::lm(gy ~ xreg[, 1])
    cfs <- unname(stats::coef(mm))

    start_list <- list(alpha = cfs[1], beta = cfs[2], phi = 0.1, theta = 3.65, nu = 50)

    fit <- try(suppressWarnings(BTSR::btsr.fit(
      model = "BARC", yt = yfit, xreg = xreg, p = 1L,
      start = start_list, fixed.values = list(u0 = u0),
      lower = list(theta = 2.5, nu = 0), upper = list(theta = 4, nu = Inf),
      linkg = "logit", linkh = "linear", map = map,
      control = list(method = "Nelder-Mead", maxit = maxit,
                     stopcr = 1e-4, iprint = -1),
      report = FALSE, info = FALSE
    )), silent = TRUE)

    if (inherits(fit, "try-error")) {
      return(rep(NA_real_, 6))
    }
    neval <- if (!is.null(fit$counts)) as.numeric(fit$counts[1]) else NA_real_
    c(unname(fit$coefficients), neval)
  }
}, finally = parallel::stopCluster(cl))

colnames(res_mat) <- c("alpha", "beta", "ar", "theta", "nu", "neval")
saveRDS(as.data.frame(res_mat), file.path(out_dir, "mc_covariate.rds"), compress = "xz")
message("Saved ", file.path(out_dir, "mc_covariate.rds"))
