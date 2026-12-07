# ==============================================================================
# Step 4b: Real-data application tables and figures (Section 5)
#
# Reads `data/EA_mensal_2001a2016.txt` and `results/application_grid.rds` and
# generates:
#   tables/table_02_application_fitted.tex    (Table 2: Model 1 & Model 2)
#   tables/table_03_application_accuracy.tex  (Table 3: in/out-of-sample metrics)
#   figures/fig_06_stocked_energy.pdf         (Figure 6: observed + reserved series)
#   figures/fig_07a_forecast_model1.pdf       (Figure 7a: Model 1 fit & forecast)
#   figures/fig_07b_forecast_model2.pdf       (Figure 7b: Model 2 fit & forecast)
# ==============================================================================

source("00 - functions.R")

data_file <- file.path("data", "EA_mensal_2001a2016.txt")
res_dir   <- "results"
tab_dir   <- "tables"
fig_dir   <- "figures"
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

u <- as.numeric(utils::read.table(data_file, header = FALSE)$V1 / 100)
n_total <- length(u)
nnew    <- 6L
nfit    <- n_total - nnew
yfit    <- u[seq_len(nfit)]
yfor    <- u[(nfit + 1L):n_total]

app_grid <- readRDS(file.path(res_dir, "application_grid.rds"))
valid <- app_grid[
  !is.na(app_grid$LB) & app_grid$LB >= 0.04 &
  !is.na(app_grid$Neval) & app_grid$Neval < 1000 &
  !is.na(app_grid$p_alpha) & app_grid$p_alpha < 0.05 &
  !is.na(app_grid$p_phi1)  & app_grid$p_phi1  < 0.05,
]

m1 <- valid[which.min(valid$MAPE_IN), ]
m2 <- valid[which.max(valid$llk), ]

fmt_p <- function(p) if (p < 1e-5) "$<10^{-5}$" else sprintf("%.4f", p)

aic1 <- -2 * m1$llk + 2 * 4
bic1 <- -2 * m1$llk + log(nfit) * 4
aic2 <- -2 * m2$llk + 2 * 4
bic2 <- -2 * m2$llk + log(nfit) * 4

# ------------------------------------------------------------------------------
# Table 2: Fitted BARC(1) models
# ------------------------------------------------------------------------------
tab2 <- c(
  "\\begin{table}[h!]",
  "\\caption{Fitted $\\beta$ARC(1) models for the stocked energy data.}\\label{t:fitted}",
  "\\begin{center}",
  "\\begin{tabular}{crc|crc}",
  "\\hline",
  "\\multicolumn{3}{c|}{Model 1: smallest MAPE-IN} & \\multicolumn{3}{c}{Model 2: highest likelihood} \\\\",
  "\\hline",
  " & Estimate & $p$-value & & Estimate & $p$-value \\\\",
  "\\hline",
  sprintf("$\\alpha$ & %.4f & %s & $\\alpha$ & %.4f & %s \\\\",
          m1$alpha, fmt_p(m1$p_alpha), m2$alpha, fmt_p(m2$p_alpha)),
  sprintf("$\\phi_1$ & %.4f & %s & $\\phi_1$ & %.4f & %s \\\\",
          m1$phi1, fmt_p(m1$p_phi1), m2$phi1, fmt_p(m2$p_phi1)),
  sprintf("$s$ & %.4f & -- & $s$ & %.4f & -- \\\\", m1$theta, m2$theta),
  sprintf("$\\nu$ & %.4f & -- & $\\nu$ & %.4f & -- \\\\", m1$nu, m2$nu),
  "\\hline",
  sprintf("\\multicolumn{3}{c|}{$u_0 = %.4f$} & \\multicolumn{3}{c}{$u_0 = %.4f$} \\\\", m1$u0, m2$u0),
  sprintf("\\multicolumn{3}{c|}{Log-likelihood: $%.2f$} & \\multicolumn{3}{c}{Log-likelihood: $%.2f$} \\\\", m1$llk, m2$llk),
  sprintf("\\multicolumn{3}{c|}{AIC: $%.2f$ \\qquad BIC: $%.2f$} & \\multicolumn{3}{c}{AIC: $%.2f$ \\qquad BIC: $%.2f$} \\\\",
          aic1, bic1, aic2, bic2),
  "\\hline",
  "\\end{tabular}",
  "\\end{center}",
  "\\end{table}"
)
writeLines(tab2, file.path(tab_dir, "table_02_application_fitted.tex"))
message("Saved ", file.path(tab_dir, "table_02_application_fitted.tex"))

# ------------------------------------------------------------------------------
# Table 3: In-sample and out-of-sample forecasting accuracy measures
# ------------------------------------------------------------------------------
tab3 <- c(
  "\\begin{table}[h!]",
  "\\caption{In- and out-of-sample forecasting measures for the two fitted $\\beta$ARC(1) models presented in Table \\protect\\ref{t:fitted}.}\\label{t:forecast}",
  "\\begin{center}",
  "\\begin{tabular}{c|ccccc|ccccc}",
  "\\hline",
  " & \\multicolumn{5}{c|}{In-sample accuracy measures} & \\multicolumn{5}{c}{Out-of-sample accuracy measures} \\\\",
  "\\hline",
  " & MAPE & MPE & ME & MAE & RMSE & MAPE & MPE & ME & MAE & RMSE \\\\",
  "\\hline",
  sprintf("Model 1 & %.3f\\%% & %.4f\\%% & %.4f & %.4f & %.4f & %.4f\\%% & %.4f\\%% & %.4f & %.4f & %.4f \\\\",
          m1$MAPE_IN, m1$MPE_IN, m1$ME_IN, m1$MAE_IN, m1$RMSE_IN,
          m1$MAPE_OUT, m1$MPE_OUT, m1$ME_OUT, m1$MAE_OUT, m1$RMSE_OUT),
  sprintf("Model 2 & %.3f\\%% & %.4f\\%% & %.4f & %.4f & %.4f & %.4f\\%% & %.4f\\%% & %.4f & %.4f & %.4f \\\\",
          m2$MAPE_IN, m2$MPE_IN, m2$ME_IN, m2$MAE_IN, m2$RMSE_IN,
          m2$MAPE_OUT, m2$MPE_OUT, m2$ME_OUT, m2$MAE_OUT, m2$RMSE_OUT),
  "\\hline",
  "\\end{tabular}",
  "\\end{center}",
  "\\end{table}"
)
writeLines(tab3, file.path(tab_dir, "table_03_application_accuracy.tex"))
message("Saved ", file.path(tab_dir, "table_03_application_accuracy.tex"))

# ------------------------------------------------------------------------------
# Figure 6: Observed & reserved stocked hydroelectric energy series
# ------------------------------------------------------------------------------
at_ticks <- 1 + 12 * (0:16)
lbl_yrs  <- 2001:2017

pdf(file.path(fig_dir, "fig_06_stocked_energy.pdf"), width = 8, height = 5)
plot.ts(u[1:191], xlab = "", ylab = "", axes = FALSE,
        ylim = c(0.2, 1), xlim = c(0, 197), lwd = 2)
lines(191:196, u[191:196], col = "blue", lwd = 2, type = "b")
abline(v = 191, col = "blue", lty = 2, lwd = 1.9)
title(main = "Stocked Hydroelectric Energy", cex.main = 1.2,
      ylab = "Stocked Energy", xlab = "Time", cex.lab = 1.1)
axis(2)
axis(1, at = at_ticks, labels = lbl_yrs)
legend(x = 135, y = 0.34, legend = c("Observed data", "Reserved data"),
       col = c(1, "blue"), lty = c(1, 1), pch = c(NA, 1), box.col = "white", lwd = 2)
box()
dev.off()

# ------------------------------------------------------------------------------
# Figure 7a & 7b: Fitted and out-of-sample forecasts for Models 1 and 2
# ------------------------------------------------------------------------------
plot_app_model <- function(mrow, title_str, out_pdf) {
  ext <- BTSR::btsr.extract(
    model = "BARC", yt = yfit, nnew = nnew, p = 1L,
    coefs = list(alpha = mrow$alpha, phi = mrow$phi1,
                 theta = mrow$theta, nu = mrow$nu),
    fixed.values = list(u0 = mrow$u0),
    linkg = "cloglog", linkh = "linear", map = 4L, llk = TRUE
  )
  fit_obj <- list(
    coefficients  = c(alpha = mrow$alpha, "phi(1)" = mrow$phi1,
                      theta = mrow$theta, nu = mrow$nu),
    fixed.values  = list(u0 = mrow$u0),
    fitted.values = cbind(Tt = ext$Tt, mut = ext$mut),
    forecast      = ext$forecast
  )
  fc_mu <- forecast_barc(fit = fit_obj, yt = yfit, nnew = nnew, map = 4L,
                         linkg = "cloglog", linkh = "linear", u0 = mrow$u0)

  pdf(out_pdf, width = 8, height = 5)
  plot(seq_len(nfit), yfit, type = "l", xlim = c(1, n_total), ylim = c(0.1, 1),
       xlab = "", ylab = "", axes = FALSE, lwd = 2, main = title_str)
  lines(seq_len(nfit), ext$mut, lty = 2, col = "red", lwd = 2)
  lines((nfit + 1L):n_total, fc_mu, lty = 2, col = "green3", lwd = 2)
  lines((nfit + 1L):n_total, yfor,  lty = 1, col = "royalblue", lwd = 2)
  legend("bottomleft",
         legend = c("Observed data", "Fitted values", "Reserved data", "Forecasted values"),
         lty = c(1, 2, 1, 2), col = c("black", "red", "royalblue", "green3"),
         cex = 1, bty = "n", ncol = 2, lwd = 2)
  title(ylab = "Stocked Energy", xlab = "Time", cex.lab = 1.1)
  axis(2)
  axis(1, at = at_ticks, labels = lbl_yrs)
  box()
  dev.off()
}

plot_app_model(m1, "Out-of-sample Forecast for Model 1",
               file.path(fig_dir, "fig_07a_forecast_model1.pdf"))
plot_app_model(m2, "Out-of-sample Forecast for Model 2",
               file.path(fig_dir, "fig_07b_forecast_model2.pdf"))

message("All application tables and figures generated.")
