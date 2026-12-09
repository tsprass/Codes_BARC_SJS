# ==============================================================================
# Step 2a: Monte Carlo simulation for pure chaotic BARC models
#
# Runs 1,000 replications for:
#   1. Map 1: T_k(x) = (kx) mod 1, k in {3, 5, 7} (known), nu in {10, 40, 120}
#      -> saves results/mc_map1.rds
#   2. Map 3 (Logistic, known theta): theta in {1, 2, 3, 3.3, 3.6, 3.99},
#      nu in {10, 40, 120} -> saves results/mc_logistic_fixed.rds
#   3. Map 3 (Logistic, unknown theta): theta in {1, 2, 3, 3.3, 3.6, 3.99},
#      nu in {10, 40, 120} -> saves results/mc_logistic_free.rds
#
# Settings: u0 in {0.2, 0.5, 0.8} + pi/100, n in {100, 500, 1000}, Nelder-Mead.
#
# Note: Pre-computed simulation outputs are already included in `results/`.
#       Run this script only if regenerating the full simulations from scratch.
#       For a quick smoke test, reduce `n_rep` below.
# ==============================================================================

source("00 - functions.R")

suppressPackageStartupMessages({
  library(foreach)
  library(doParallel)
})

out_dir      <- "results"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

n_rep        <- 1000L
ns           <- c(100L, 500L, 1000L)
us           <- c(0.2, 0.5, 0.8)
u0s          <- us + pi / 100
prec_vals    <- c(10, 40, 120)
prec_start   <- c(5, 50, 100)
seed_default <- 357891L
maxit        <- 5000L

n_cores <- 7L # Number of CPU cores for parallel execution (or max(1L, parallel::detectCores() - 1L))
# Optional CLI override: Rscript "02 - MC_pure_chaotic.R" [n_cores]
args <- commandArgs(trailingOnly = TRUE)
if (length(args) >= 1L && nzchar(args[1L])) {
  n_cores <- max(1L, min(as.integer(args[1L]), parallel::detectCores()))
}
cl <- parallel::makeCluster(n_cores)
doParallel::registerDoParallel(cl)

run_pure_mc <- function(map_id, theta_vals, fix_theta, theta_bounds,
                        theta_start_grid = NULL, theta_col = "k_true") {
  grid <- expand.grid(
    u0_idx    = seq_along(u0s),
    prec_idx  = seq_along(prec_vals),
    theta_idx = seq_along(theta_vals)
  )

  parts <- foreach(
    g_idx = seq_len(nrow(grid)),
    .packages = "BTSR",
    .export = c("select_barc_start", "u0s", "us", "prec_vals", "prec_start",
                "ns", "n_rep", "seed_default", "maxit"),
    .noexport = "cl"
  ) %dopar% {
    i  <- grid$u0_idx[g_idx]
    j  <- grid$prec_idx[g_idx]
    m  <- grid$theta_idx[g_idx]
    u0 <- u0s[i]
    nu <- prec_vals[j]
    th <- theta_vals[m]

    n_max <- max(ns)
    out_mat <- matrix(
      NA_real_, nrow = n_rep,
      ncol = length(ns) * (if (fix_theta) 3L else 4L)
    )
    if (fix_theta) {
      colnames(out_mat) <- as.vector(rbind(
        paste0("nu_", ns), paste0("llk_", ns), paste0("neval_", ns)
      ))
    } else {
      colnames(out_mat) <- as.vector(rbind(
        paste0("theta_", ns), paste0("nu_", ns),
        paste0("llk_", ns), paste0("neval_", ns)
      ))
    }

    for (k in seq_len(n_rep)) {
      set.seed(seed_default + 10L * k)
      y_full <- BTSR::btsr.sim(
        model = "BARC", n = n_max, burn = 0L, complete = FALSE,
        coefs = list(alpha = 0, theta = th, nu = nu, u0 = u0),
        map = map_id, linkg = "linear", linkh = "linear"
      )

      for (l in seq_along(ns)) {
        yt <- y_full[seq_len(ns[l])]
        th_grid <- if (fix_theta) th else theta_start_grid
        st <- select_barc_start(
          yt = yt, u0 = u0, map = map_id,
          precs = prec_start, thetas = th_grid,
          linkg = "linear", linkh = "linear"
        )

        if (fix_theta) {
          start_list <- list(nu = st$nu)
          fv <- list(alpha = 0, theta = th, u0 = u0)
          lw <- list(nu = 0)
          up <- list(nu = Inf)
        } else {
          start_list <- list(theta = st$theta, nu = st$nu)
          fv <- list(alpha = 0, u0 = u0)
          lw <- list(theta = theta_bounds[1], nu = 0)
          up <- list(theta = theta_bounds[2], nu = Inf)
        }

        fit <- try(suppressWarnings(BTSR::btsr.fit(
          model = "BARC", yt = yt, p = 0L,
          start = start_list, fixed.values = fv,
          lower = lw, upper = up,
          linkg = "linear", linkh = "linear", map = map_id,
          control = list(method = "Nelder-Mead", maxit = maxit,
                         stopcr = 1e-4, iprint = -1),
          report = FALSE, info = FALSE
        )), silent = TRUE)

        if (!inherits(fit, "try-error")) {
          neval <- if (!is.null(fit$counts)) as.numeric(fit$counts[1]) else NA_real_
          if (fix_theta) {
            cols <- ((3L * (l - 1L)) + 1L):(3L * l)
            out_mat[k, cols] <- c(unname(fit$coefficients["nu"]), fit$sll, neval)
          } else {
            cols <- ((4L * (l - 1L)) + 1L):(4L * l)
            out_mat[k, cols] <- c(
              unname(fit$coefficients["theta"]), unname(fit$coefficients["nu"]),
              fit$sll, neval
            )
          }
        }
      }
    }

    df <- as.data.frame(out_mat)
    df$u0_idx  <- i
    df$u0_base <- us[i]
    df$u0      <- u0
    df$nu_true <- nu
    df[[theta_col]] <- th
    df$rep <- seq_len(n_rep)
    df
  }

  do.call(rbind, parts)
}

tryCatch({
  message("Running Map 1 (kx mod 1, known k)...")
  mc_map1 <- run_pure_mc(
    map_id = 1L, theta_vals = c(3, 5, 7), fix_theta = TRUE,
    theta_bounds = c(1, Inf), theta_col = "k_true"
  )
  saveRDS(mc_map1, file.path(out_dir, "mc_map1.rds"), compress = "xz")

  message("Running Map 3 (Logistic, known theta)...")
  mc_log_f <- run_pure_mc(
    map_id = 3L, theta_vals = c(1, 2, 3, 3.3, 3.6, 3.99), fix_theta = TRUE,
    theta_bounds = c(0, 4), theta_col = "theta_true"
  )
  saveRDS(mc_log_f, file.path(out_dir, "mc_logistic_fixed.rds"), compress = "xz")

  message("Running Map 3 (Logistic, unknown theta)...")
  mc_log_nf <- run_pure_mc(
    map_id = 3L, theta_vals = c(1, 2, 3, 3.3, 3.6, 3.99), fix_theta = FALSE,
    theta_bounds = c(0, 4),
    theta_start_grid = c(0.5, 1.5, 2.5, 3.1, 3.5, 3.9),
    theta_col = "theta_true"
  )
  saveRDS(mc_log_nf, file.path(out_dir, "mc_logistic_free.rds"), compress = "xz")
}, finally = parallel::stopCluster(cl))

message("Done. Pure chaotic Monte Carlo results saved to ", out_dir, "/")
