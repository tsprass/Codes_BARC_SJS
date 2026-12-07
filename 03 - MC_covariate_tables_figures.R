# ==============================================================================
# Step 3b: Tables and figures for BARC(1) with covariate (Supplementary S3)
#
# Reads `results/mc_covariate.rds` and generates:
#   tables/table_S5_mc_covariate.tex
#   figures/supplementary/fig_S3_cov_sample.pdf
#   figures/supplementary/fig_S3_cov_alphabeta.pdf
#   figures/supplementary/fig_S3_cov_phibeta.pdf
#   figures/supplementary/fig_S3_cov_alphatheta.pdf
#   figures/supplementary/fig_S3_cov_phitheta.pdf
#   figures/supplementary/fig_S3_cov_llk_profiles.pdf
# ==============================================================================

source("00 - functions.R")

suppressPackageStartupMessages({
  library(ggplot2)
  library(ggpubr)
})

res_dir  <- "results"
tab_dir  <- "tables"
supp_dir <- file.path("figures", "supplementary")
dir.create(tab_dir,  recursive = TRUE, showWarnings = FALSE)
dir.create(supp_dir, recursive = TRUE, showWarnings = FALSE)

true_par <- c(alpha = 0.6, beta = 0.5, phi = 0.2, theta = 3.5, nu = 20)
maxit    <- 2000L

res_all <- readRDS(file.path(res_dir, "mc_covariate.rds"))
conv_idx <- which(!is.na(res_all$neval) & res_all$neval <= maxit)
res_conv <- res_all[conv_idx, , drop = FALSE]
message(sprintf("Converged replications (neval <= %d): %d / %d (%.2f%%)",
                maxit, nrow(res_conv), nrow(res_all),
                100 * nrow(res_conv) / nrow(res_all)))

# ------------------------------------------------------------------------------
# Table S5: Descriptive statistics over converged replications (neval <= 2000)
# ------------------------------------------------------------------------------
mat_est   <- as.matrix(res_conv[, c("alpha", "beta", "ar", "theta", "nu")])
neval_vec <- res_conv$neval
stat_rows <- rbind(
  True = true_par,
  Mean = colMeans(mat_est, na.rm = TRUE),
  SD   = apply(mat_est, 2, stats::sd, na.rm = TRUE),
  Min  = apply(mat_est, 2, min, na.rm = TRUE),
  Q1   = apply(mat_est, 2, stats::quantile, probs = 0.25, na.rm = TRUE),
  Q2   = apply(mat_est, 2, stats::quantile, probs = 0.50, na.rm = TRUE),
  Q3   = apply(mat_est, 2, stats::quantile, probs = 0.75, na.rm = TRUE),
  Max  = apply(mat_est, 2, max, na.rm = TRUE),
  MSE  = vapply(1:5, function(i) mean((mat_est[, i] - true_par[i])^2, na.rm = TRUE), numeric(1)),
  MAPE = vapply(1:5, function(i) mean(abs((mat_est[, i] - true_par[i]) / true_par[i]), na.rm = TRUE), numeric(1))
)
neval_stats <- c(
  True = NA_real_,
  Mean = mean(neval_vec, na.rm = TRUE),
  SD   = stats::sd(neval_vec, na.rm = TRUE),
  Min  = min(neval_vec, na.rm = TRUE),
  Q1   = unname(stats::quantile(neval_vec, probs = 0.25, na.rm = TRUE)),
  Q2   = unname(stats::quantile(neval_vec, probs = 0.50, na.rm = TRUE)),
  Q3   = unname(stats::quantile(neval_vec, probs = 0.75, na.rm = TRUE)),
  Max  = max(neval_vec, na.rm = TRUE),
  MSE  = NA_real_,
  MAPE = NA_real_
)

tab_lines <- c(
  "\\begin{table}[h!]",
  "\\centering",
  "\\caption{Descriptive statistics for the simulation results based on converged replications (97.18\\% of 10,000) of the $\\beta$ARC(1) model with cosine covariate.}\\label{t:cov}\\vspace{0.4\\baselineskip}",
  "\\begin{tabular}{l|rrrrrr}",
  "\\hline",
  "Statistic & $\\alpha$ & $\\beta$ & $\\phi$ & $\\theta$ & $\\nu$ & neval \\\\",
  "\\hline"
)
for (rn in rownames(stat_rows)) {
  vals <- paste(sprintf("%.4f", stat_rows[rn, ]), collapse = " & ")
  nv_str <- if (is.na(neval_stats[[rn]])) "-" else sprintf("%.0f", neval_stats[[rn]])
  tab_lines <- c(tab_lines, sprintf("%s & %s & %s \\\\", rn, vals, nv_str))
}
tab_lines <- c(tab_lines, "\\hline", "\\end{tabular}", "\\end{table}")
writeLines(tab_lines, file.path(tab_dir, "table_S5_mc_covariate.tex"))
message("Saved ", file.path(tab_dir, "table_S5_mc_covariate.tex"))

# ------------------------------------------------------------------------------
# Figure S3 (Sample path, n = 365)
# ------------------------------------------------------------------------------
set.seed(978548L + 10L)
n_samp <- 365L
xreg_s <- matrix(cos(2 * pi * seq_len(n_samp) / 365), ncol = 1)
sim_s <- BTSR::btsr.sim(
  model = "BARC", n = n_samp, burn = 0L, complete = TRUE, xreg = xreg_s,
  coefs = list(alpha = 0.6, beta = 0.5, phi = 0.2, theta = 3.5, nu = 20, u0 = pi / 4),
  map = 3L, linkg = "logit", linkh = "linear"
)
pdf(file.path(supp_dir, "fig_S3_cov_sample.pdf"), width = 9, height = 7)
par(mfrow = c(4, 1), mar = c(2.5, 4.2, 1.5, 1))
plot.ts(sim_s$yt, ylab = expression(Y[t]), xlab = "", main = "Simulated BARC(1) sample (n = 365)")
plot.ts(sim_s$mut, ylab = expression(mu[t]), xlab = "", col = "red")
plot.ts(0.5 * xreg_s[, 1], ylab = expression(beta * x[t]), xlab = "", col = "blue")
plot.ts(sim_s$Tt, ylab = expression(T[theta]^{t-1}*(u[0])), xlab = "t", col = "darkgreen")
dev.off()

# ------------------------------------------------------------------------------
# Figures S3 (4 joint parameter scatter/histogram/boxplot figures)
# ------------------------------------------------------------------------------
pairs_spec <- list(
  list(file = "fig_S3_cov_alphabeta.pdf",  x = "alpha", y = "beta",  xt = 0.6, yt = 0.5),
  list(file = "fig_S3_cov_phibeta.pdf",    x = "ar",    y = "beta",  xt = 0.2, yt = 0.5),
  list(file = "fig_S3_cov_alphatheta.pdf", x = "alpha", y = "theta", xt = 0.6, yt = 3.5),
  list(file = "fig_S3_cov_phitheta.pdf",   x = "ar",    y = "theta", xt = 0.2, yt = 3.5)
)

for (sp in pairs_spec) {
  g <- plot_joint_pair(
    df = res_conv, x_col = sp$x, y_col = sp$y, color_col = "nu",
    x_true = sp$xt, y_true = sp$yt, color_mode = "continuous",
    palette = c("red", "blue", "black"),
    binwidth_x = 0.01, binwidth_y = 0.01, alpha_pts = 0.6
  )
  pdf(file.path(supp_dir, sp$file), width = 10, height = 10, onefile = FALSE)
  print(g)
  dev.off()
}

# ------------------------------------------------------------------------------
# Figure S3 (Log-likelihood profiles in theta for 3 simulated samples)
# ------------------------------------------------------------------------------
n_prof <- 3000L
xreg_p <- matrix(cos(2 * pi * seq_len(n_prof) / 365), ncol = 1)
r_samples <- c(1L, 3883L, 9282L)
th_grid   <- seq(3.2, 3.6, length.out = 200)
plts <- list()

for (idx_r in seq_along(r_samples)) {
  r_id <- r_samples[idx_r]
  set.seed(978548L + 10L * r_id)
  y_p <- BTSR::btsr.sim(
    model = "BARC", n = n_prof, burn = 0L, complete = FALSE, xreg = xreg_p,
    coefs = list(alpha = 0.6, beta = 0.5, phi = 0.2, theta = 3.5, nu = 20, u0 = pi / 4),
    map = 3L, linkg = "logit", linkh = "linear"
  )
  llk_vals <- vapply(th_grid, function(tt) {
    BTSR::btsr.extract(
      model = "BARC", yt = y_p, xreg = xreg_p, p = 1L,
      coefs = list(alpha = 0.6, beta = 0.5, phi = 0.2, theta = tt, nu = 20),
      fixed.values = list(u0 = pi / 4),
      map = 3L, linkg = "logit", linkh = "linear",
      llk = TRUE, sco = FALSE, info = FALSE
    )$sll
  }, numeric(1))

  df_p <- data.frame(theta = th_grid, llk = llk_vals)
  th_max <- th_grid[which.max(llk_vals)]
  plts[[idx_r]] <- ggplot(df_p, aes(x = theta, y = llk)) +
    geom_line() +
    geom_vline(xintercept = res_all$theta[r_id], colour = "red",   linetype = 2) +
    geom_vline(xintercept = th_max,              colour = "blue",  linetype = 2) +
    geom_vline(xintercept = 3.5,                 colour = "green", linetype = 2) +
    theme_bw() +
    labs(x = expression(theta), y = "Log-likelihood")
}

pdf(file.path(supp_dir, "fig_S3_cov_llk_profiles.pdf"), width = 15, height = 4, onefile = FALSE)
print(ggpubr::ggarrange(plotlist = plts, ncol = 3, nrow = 1, align = "hv"))
dev.off()

message("All covariate simulation tables and figures generated.")
