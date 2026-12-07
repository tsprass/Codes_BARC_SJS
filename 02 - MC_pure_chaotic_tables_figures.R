# ==============================================================================
# Step 2b: Tables and figures for pure chaotic BARC simulations
#
# Reads `results/mc_map1.rds`, `results/mc_logistic_fixed.rds`, and
# `results/mc_logistic_free.rds` and generates:
#   Main paper:
#     tables/table_01_mc_map1_nu40.tex             (Table 1)
#     figures/fig_05_mc_map1_nu40.pdf              (Figure 5: histograms & boxplots)
#   Supplementary Material (Section 2):
#     tables/table_S1_mc_map1_all.tex              (Map 1, nu in {10, 40, 120})
#     tables/table_S2_mc_logistic_fixed.tex        (Map 3 known theta)
#     tables/table_S3_mc_logistic_free_nu.tex      (Map 3 unknown theta: nu)
#     tables/table_S4_mc_logistic_free_theta.tex   (Map 3 unknown theta: theta)
#     figures/supplementary/fig_S2_map1_{hist,box}_nu{10,40,120}.pdf
#     figures/supplementary/fig_S2_logisticF_{hist,box}_nu{10,40,120}.pdf
#     figures/supplementary/fig_S2_logisticNF_nu{10,40,120}_theta{1,2,3,3.3}.pdf
# ==============================================================================

source("00 - functions.R")

suppressPackageStartupMessages({
  library(ggplot2)
  library(ggpubr)
})

res_dir  <- "results"
tab_dir  <- "tables"
fig_dir  <- "figures"
supp_dir <- file.path(fig_dir, "supplementary")
dir.create(tab_dir,  recursive = TRUE, showWarnings = FALSE)
dir.create(supp_dir, recursive = TRUE, showWarnings = FALSE)

ns    <- c(100L, 500L, 1000L)
nu_n  <- paste0("nu_", ns)
th_n  <- paste0("theta_", ns)
us    <- c(0.2, 0.5, 0.8)
prec  <- c(10, 40, 120)
cores <- c("red", "blue", "yellow")

# ------------------------------------------------------------------------------
# Helper: write pure-chaotic summary LaTeX table
# ------------------------------------------------------------------------------
write_pure_table <- function(df, theta_col, theta_vals, prec_vals,
                             est_prefix, true_target = c("nu", "theta"),
                             caption, label, out_file, single_nu = FALSE) {
  true_target <- match.arg(true_target)
  est_cols <- paste0(est_prefix, "_", ns)
  sym_bar <- if (true_target == "nu") "\\bar{\\nu}" else "\\bar{\\theta}"
  sym_sd  <- if (true_target == "nu") "sd_{\\nu}" else "sd_{\\theta}"
  param_lbl <- if (theta_col == "k_true") "k" else "\\theta"

  lines <- c(
    "\\begin{table}[h!]",
    "\\renewcommand{\\arraystretch}{1.1}",
    "\\centering",
    sprintf("\\caption{%s}\\label{%s}\\vspace{0.4\\baselineskip}", caption, label)
  )

  if (single_nu) {
    lines <- c(
      lines,
      "\\begin{tabular}{c|ccc|ccc|ccc}",
      "\\hline",
      " & \\multicolumn{3}{c|}{$n = 100$} & \\multicolumn{3}{c|}{$n = 500$} & \\multicolumn{3}{c}{$n = 1{,}000$} \\\\",
      "\\cline{2-10}",
      sprintf("$u_0$ & $%s$ & $%s$ & MAPE & $%s$ & $%s$ & MAPE & $%s$ & $%s$ & MAPE \\\\",
              sym_bar, sym_sd, sym_bar, sym_sd, sym_bar, sym_sd),
      "\\hline"
    )
    for (th in theta_vals) {
      lines <- c(lines, sprintf("\\multicolumn{10}{c}{$%s = %s$} \\\\", param_lbl, th), "\\hline")
      for (i in seq_along(us)) {
        sub <- df[df$nu_true == prec_vals[1] & df[[theta_col]] == th & df$u0_idx == i, est_cols]
        tgt <- if (true_target == "nu") prec_vals[1] else th
        med <- colMeans(sub, na.rm = TRUE)
        sds <- apply(sub, 2, stats::sd, na.rm = TRUE)
        mps <- apply(sub, 2, function(v) mean(abs((v - tgt) / tgt), na.rm = TRUE) * 100)
        vals <- unlist(lapply(seq_along(ns), function(l) {
          c(sprintf("%.2f", med[l]), sprintf("%.4f", sds[l]), sprintf("%.2f", mps[l]))
        }))
        lines <- c(lines, paste0(sprintf("$%.1f + \\frac{\\pi}{100}$", us[i]),
                                 paste(paste0(" & ", vals), collapse = ""), " \\\\"))
      }
      lines <- c(lines, "\\hline")
    }
  } else {
    lines <- c(
      lines,
      "\\setlength{\\tabcolsep}{3pt}",
      "\\begin{tabular}{c|c|rrr|rrr|rrr}",
      "\\hline",
      sprintf("\\multirow{2}{*}{$%s$} & \\multirow{2}{*}{$u_0$} & \\multicolumn{3}{c|}{$n = 100$} & \\multicolumn{3}{c|}{$n = 500$} & \\multicolumn{3}{c}{$n = 1{,}000$} \\\\", param_lbl),
      "\\cline{3-11}",
      sprintf(" & & $%s$ & $%s$ & MAPE & $%s$ & $%s$ & MAPE & $%s$ & $%s$ & MAPE \\\\",
              sym_bar, sym_sd, sym_bar, sym_sd, sym_bar, sym_sd)
    )
    for (nv in prec_vals) {
      lines <- c(lines, "\\hline", sprintf("\\multicolumn{11}{c}{$\\nu = %d$} \\\\", nv), "\\hline")
      for (th in theta_vals) {
        for (i in seq_along(us)) {
          sub <- df[df$nu_true == nv & df[[theta_col]] == th & df$u0_idx == i, est_cols]
          tgt <- if (true_target == "nu") nv else th
          med <- colMeans(sub, na.rm = TRUE)
          sds <- apply(sub, 2, stats::sd, na.rm = TRUE)
          mps <- apply(sub, 2, function(v) mean(abs((v - tgt) / tgt), na.rm = TRUE) * 100)
          vals <- unlist(lapply(seq_along(ns), function(l) {
            c(sprintf("%.2f", med[l]), sprintf("%.4f", sds[l]), sprintf("%.2f", mps[l]))
          }))
          prefix <- if (i == 1L) sprintf("\\multirow{3}{*}{%s}", th) else ""
          lines <- c(lines, paste0(prefix, sprintf(" & $%.1f + \\frac{\\pi}{100}$", us[i]),
                                   paste(paste0(" & ", vals), collapse = ""), " \\\\"))
        }
        lines <- c(lines, "\\hline")
      }
    }
  }

  lines <- c(lines, "\\end{tabular}", "\\end{table}")
  writeLines(lines, con = out_file)
  message("Saved ", out_file)
}

# ==============================================================================
# 1. Map 1: T_k(x) = (kx) mod 1
# ==============================================================================
mc_map1 <- readRDS(file.path(res_dir, "mc_map1.rds"))
k_vals  <- c(3, 5, 7)

# Main Paper Table 1 (nu = 40)
write_pure_table(
  df = mc_map1, theta_col = "k_true", theta_vals = k_vals, prec_vals = 40,
  est_prefix = "nu", true_target = "nu", single_nu = TRUE,
  caption = "Simulation results for parameter $\\nu$ considering the map $T_k(x)=(kx)(\\mathrm{mod}\\,1)$ with $k \\in \\{3,5,7\\}$, $\\nu = 40$, and $n \\in \\{100, 500, 1000\\}$ over 1,000 replications.",
  label = "t1", out_file = file.path(tab_dir, "table_01_mc_map1_nu40.tex")
)

# Print Section 4 Shapiro-Wilk p-values for k = 3, u0 = 0.5 + pi/100, nu = 40
sub_sw <- mc_map1[mc_map1$nu_true == 40 & mc_map1$k_true == 3 & mc_map1$u0_idx == 2, ]
message(sprintf(
  "Shapiro-Wilk p-values (k=3, u0=0.5+pi/100, nu=40): n=100: %.2e | n=500: %.4f | n=1000: %.4f",
  stats::shapiro.test(sub_sw$nu_100)$p.value,
  stats::shapiro.test(sub_sw$nu_500)$p.value,
  stats::shapiro.test(sub_sw$nu_1000)$p.value
))

# Supplementary Table S1 (all nu in {10, 40, 120})
write_pure_table(
  df = mc_map1, theta_col = "k_true", theta_vals = k_vals, prec_vals = prec,
  est_prefix = "nu", true_target = "nu", single_nu = FALSE,
  caption = "Simulation results for parameter $\\nu$ considering Map 1 with $k \\in \\{3,5,7\\}$, $\\nu \\in \\{10, 40, 120\\}$, and $n \\in \\{100, 500, 1000\\}$ over 1,000 replications.",
  label = "tS1", out_file = file.path(tab_dir, "table_S1_mc_map1_all.tex")
)

# Map 1 histograms & boxplots (Figure 5 in main paper + 6 Supplementary figures)
xmin_m1 <- c(6.8, 25, 80)
xmax_m1 <- c(17.3, 70, 220)
ymax_m1 <- c(235, 240, 240)

make_hist_box_pair <- function(sub_df, nv, param_sym, param_val, u_base,
                               xlim_v, ymax_v) {
  x <- stack(sub_df[, nu_n, drop = FALSE])
  colnames(x) <- c("nu", "n")
  x$n <- factor(x$n, levels = nu_n)

  lbl_nu <- deparse(bquote(nu == .(nv)))
  lbl_p  <- if (param_sym == "k") deparse(bquote(k == .(param_val))) else
    deparse(bquote(theta == .(param_val)))
  lbl_u0 <- deparse(bquote(u[0] == .(u_base) ~ "+" ~ pi / 100))

  g_hist <- ggplot(x, aes(x = nu, color = n, fill = n)) +
    geom_histogram(position = "identity", bins = 40, alpha = 0.5) +
    xlab("") + ylab("") +
    coord_cartesian(xlim = xlim_v, ylim = c(0, ymax_v)) +
    scale_color_manual(values = rep("black", 3), name = "Sample size (n): ",
                       breaks = nu_n, labels = as.character(ns)) +
    scale_fill_manual(values = cores, name = "Sample size (n): ",
                      breaks = nu_n, labels = as.character(ns)) +
    theme_bw() +
    theme(axis.text.x = element_text(size = 11, face = "bold"),
          axis.text.y = element_text(size = 11, face = "bold"),
          legend.direction = "horizontal",
          legend.title = element_text(size = 11, face = "bold"),
          legend.text  = element_text(size = 11, face = "bold")) +
    annotate("text", x = xlim_v[1] + 0.55 * diff(xlim_v), y = 0.80 * ymax_v,
             size = 3.8, hjust = 0, label = lbl_nu, parse = TRUE) +
    annotate("text", x = xlim_v[1] + 0.55 * diff(xlim_v), y = 0.71 * ymax_v,
             size = 3.8, hjust = 0, label = lbl_p, parse = TRUE) +
    annotate("text", x = xlim_v[1] + 0.55 * diff(xlim_v), y = 0.62 * ymax_v,
             size = 3.8, hjust = 0, label = lbl_u0, parse = TRUE)

  g_box <- ggplot(x, aes(x = 1, y = nu, color = n, fill = n)) +
    geom_boxplot(alpha = 0.4) +
    coord_flip(ylim = xlim_v) +
    xlab("") + ylab("") +
    scale_color_manual(values = rep("black", 3), name = "Sample size (n): ",
                       breaks = nu_n, labels = as.character(ns)) +
    scale_fill_manual(values = cores, name = "Sample size (n): ",
                      breaks = nu_n, labels = as.character(ns)) +
    theme_bw() +
    theme(axis.text.x = element_text(size = 11, face = "bold"),
          axis.text.y = element_blank(),
          legend.direction = "horizontal",
          legend.title = element_text(size = 11, face = "bold"),
          legend.text  = element_text(size = 11, face = "bold")) +
    annotate("text", y = xlim_v[1] + 0.55 * diff(xlim_v), x = 1.32,
             size = 3.8, hjust = 0, label = lbl_nu, parse = TRUE) +
    annotate("text", y = xlim_v[1] + 0.55 * diff(xlim_v), x = 1.24,
             size = 3.8, hjust = 0, label = lbl_p, parse = TRUE) +
    annotate("text", y = xlim_v[1] + 0.55 * diff(xlim_v), x = 1.16,
             size = 3.8, hjust = 0, label = lbl_u0, parse = TRUE)

  list(hist = g_hist, box = g_box)
}

for (j in seq_along(prec)) {
  nv <- prec[j]
  h_list <- list(); b_list <- list(); idx <- 0L
  for (i in seq_along(us)) {
    for (kv in k_vals) {
      idx <- idx + 1L
      sub <- mc_map1[mc_map1$nu_true == nv & mc_map1$u0_idx == i & mc_map1$k_true == kv, ]
      gb  <- make_hist_box_pair(sub, nv, "k", kv, us[i],
                                c(xmin_m1[j], xmax_m1[j]), ymax_m1[j])
      h_list[[idx]] <- gb$hist
      b_list[[idx]] <- gb$box
    }
  }

  # Main Paper Figure 5: nu = 40, u0 = 0.5 + pi/100 (indices 4, 5, 6), histograms + boxplots
  if (nv == 40) {
    pdf(file.path(fig_dir, "fig_05_mc_map1_nu40.pdf"), width = 12, height = 6.5, onefile = FALSE)
    print(ggpubr::ggarrange(
      h_list[[4]], h_list[[5]], h_list[[6]],
      b_list[[4]], b_list[[5]], b_list[[6]],
      ncol = 3, nrow = 2, align = "hv", common.legend = TRUE
    ))
    dev.off()
  }

  pdf(file.path(supp_dir, sprintf("fig_S2_map1_hist_nu%d.pdf", nv)),
      width = 10, height = 10, onefile = FALSE)
  print(ggpubr::ggarrange(plotlist = h_list, ncol = 3, nrow = 3,
                          align = "hv", common.legend = TRUE))
  dev.off()

  pdf(file.path(supp_dir, sprintf("fig_S2_map1_box_nu%d.pdf", nv)),
      width = 10, height = 10, onefile = FALSE)
  print(ggpubr::ggarrange(plotlist = b_list, ncol = 3, nrow = 3,
                          align = "hv", common.legend = TRUE))
  dev.off()
}

# ==============================================================================
# 2. Map 3 (Logistic, known theta)
# ==============================================================================
mc_log_f <- readRDS(file.path(res_dir, "mc_logistic_fixed.rds"))
th_all   <- c(1, 2, 3, 3.3, 3.6, 3.99)

write_pure_table(
  df = mc_log_f, theta_col = "theta_true", theta_vals = th_all, prec_vals = prec,
  est_prefix = "nu", true_target = "nu", single_nu = FALSE,
  caption = "Simulation results for parameter $\\nu$ considering the logistic map (known $\\theta$) with $\\theta \\in \\{1,2,3,3.3,3.6,3.99\\}$, $\\nu \\in \\{10, 40, 120\\}$, and $n \\in \\{100, 500, 1000\\}$ over 1,000 replications.",
  label = "tS2", out_file = file.path(tab_dir, "table_S2_mc_logistic_fixed.tex")
)

xmin_l <- c(5.5, 25, 75)
xmax_l <- c(18, 65, 205)
ymax_l <- c(235, 240, 240)

for (j in seq_along(prec)) {
  nv <- prec[j]
  h_list <- list(); b_list <- list()
  for (m in seq_along(th_all)) {
    sub <- mc_log_f[mc_log_f$nu_true == nv & mc_log_f$u0_idx == 2 &
                      abs(mc_log_f$theta_true - th_all[m]) < 1e-8, ]
    gb <- make_hist_box_pair(sub, nv, "theta", th_all[m], us[2],
                             c(xmin_l[j], xmax_l[j]), ymax_l[j])
    h_list[[m]] <- gb$hist
    b_list[[m]] <- gb$box
  }

  pdf(file.path(supp_dir, sprintf("fig_S2_logisticF_hist_nu%d.pdf", nv)),
      width = 11, height = 7, onefile = FALSE)
  print(ggpubr::ggarrange(plotlist = h_list, ncol = 3, nrow = 2,
                          align = "hv", common.legend = TRUE))
  dev.off()

  pdf(file.path(supp_dir, sprintf("fig_S2_logisticF_box_nu%d.pdf", nv)),
      width = 11, height = 7, onefile = FALSE)
  print(ggpubr::ggarrange(plotlist = b_list, ncol = 3, nrow = 2,
                          align = "hv", common.legend = TRUE))
  dev.off()
}

# ==============================================================================
# 3. Map 3 (Logistic, unknown theta)
# ==============================================================================
mc_log_nf <- readRDS(file.path(res_dir, "mc_logistic_free.rds"))
th_nf     <- c(1, 2, 3, 3.3)

write_pure_table(
  df = mc_log_nf, theta_col = "theta_true", theta_vals = th_nf, prec_vals = prec,
  est_prefix = "nu", true_target = "nu", single_nu = FALSE,
  caption = "Simulation results for parameter $\\nu$ considering the logistic map (unknown $\\theta$) with $\\theta \\in \\{1,2,3,3.3\\}$, $\\nu \\in \\{10, 40, 120\\}$, and $n \\in \\{100, 500, 1000\\}$ over 1,000 replications.",
  label = "tS3", out_file = file.path(tab_dir, "table_S3_mc_logistic_free_nu.tex")
)

write_pure_table(
  df = mc_log_nf, theta_col = "theta_true", theta_vals = th_nf, prec_vals = prec,
  est_prefix = "theta", true_target = "theta", single_nu = FALSE,
  caption = "Simulation results for parameter $\\theta$ considering the logistic map (unknown $\\theta$) with $\\theta \\in \\{1,2,3,3.3\\}$, $\\nu \\in \\{10, 40, 120\\}$, and $n \\in \\{100, 500, 1000\\}$ over 1,000 replications.",
  label = "tS4", out_file = file.path(tab_dir, "table_S4_mc_logistic_free_theta.tex")
)

for (nv in prec) {
  for (th in th_nf) {
    sub <- mc_log_nf[mc_log_nf$nu_true == nv & mc_log_nf$u0_idx == 2 &
                       abs(mc_log_nf$theta_true - th) < 1e-8, ]
    x1 <- stack(sub[, nu_n, drop = FALSE])
    x2 <- stack(sub[, th_n, drop = FALSE])
    df_j <- data.frame(
      nu    = x1$values,
      theta = x2$values,
      n     = factor(x1$ind, levels = nu_n)
    )
    g <- plot_joint_pair(
      df = df_j, x_col = "nu", y_col = "theta", color_col = "n",
      x_true = nv, y_true = th, color_mode = "discrete",
      palette = cores, discrete_labels = as.character(ns),
      discrete_name = "Sample size (n): ", alpha_pts = 0.4
    )
    fname <- sprintf("fig_S2_logisticNF_nu%d_theta%s.pdf", nv, th)
    pdf(file.path(supp_dir, fname), width = 9, height = 9, onefile = FALSE)
    print(g)
    dev.off()
  }
}

message("All pure-chaotic tables and figures generated.")
