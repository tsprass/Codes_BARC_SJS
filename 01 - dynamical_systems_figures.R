# ==============================================================================
# Step 1: Dynamical systems and unconditional density figures
#
# Generates:
#   Main paper:
#     figures/fig_01a_barc_nu6.pdf       (Figure 1a: BARC(1) MP, nu = 6)
#     figures/fig_01b_barc_nu120.pdf     (Figure 1b: BARC(1) MP, nu = 120)
#     figures/fig_02a_mp_map.pdf         (Figure 2a: Manneville-Pomeau map)
#     figures/fig_02b_mp_path.pdf        (Figure 2b: MP sample path)
#     figures/fig_02c_mp_hist.pdf        (Figure 2c: MP histogram, n = 100,000)
#     figures/fig_03a_map1_density.pdf   (Figure 3a: Map 1 unconditional densities)
#     figures/fig_03b_map1_hist.pdf      (Figure 3b: Map 1 sample histogram, nu = 15)
#     figures/fig_04a_map2_density.pdf   (Figure 4a: Map 2 unconditional densities)
#     figures/fig_04b_map2_hist.pdf      (Figure 4b: Map 2 sample histogram, nu = 15)
#   Supplementary Material (Section 1):
#     figures/supplementary/fig_S1_map1_{map,path,hist}.pdf
#     figures/supplementary/fig_S1_map2_{map,path,hist}.pdf
#     figures/supplementary/fig_S1_logistic_{period2,theta4_path,theta4_hist,grid}.pdf
#     figures/supplementary/fig_S1_lm_{map,path,hist}.pdf
# ==============================================================================

source("00 - functions.R")

fig_dir  <- "figures"
supp_dir <- file.path(fig_dir, "supplementary")
dir.create(supp_dir, recursive = TRUE, showWarnings = FALSE)

wf <- 6
hf <- 5

# ------------------------------------------------------------------------------
# Figure 1 (Main paper): BARC(1) with Manneville-Pomeau map (nu = 6 vs nu = 120)
# ------------------------------------------------------------------------------
set.seed(1982)
sim_nu6 <- BTSR::btsr.sim(
  model = "BARC", n = 50L, burn = 0L, complete = TRUE,
  coefs = list(alpha = 0, phi = 0.3, theta = 0.3, nu = 6, u0 = pi / 4),
  map = 4L, linkg = "logit", linkh = "linear"
)
pdf(file.path(fig_dir, "fig_01a_barc_nu6.pdf"), width = 8, height = 5)
plot(sim_nu6$yt, type = "b", pch = 16, ylim = c(0, 1), xlab = "", ylab = "",
     main = expression(paste("BARC model with ", nu == 6)))
lines(sim_nu6$mut, type = "b", pch = 15, col = "red")
legend("bottomleft", legend = c(expression(X[t]), expression(mu[t])),
       col = c("black", "red"), pch = c(16, 15), lty = 1, bty = "n")
dev.off()

set.seed(1982)
sim_nu120 <- BTSR::btsr.sim(
  model = "BARC", n = 50L, burn = 0L, complete = TRUE,
  coefs = list(alpha = 0, phi = 0.3, theta = 0.3, nu = 120, u0 = pi / 4),
  map = 4L, linkg = "logit", linkh = "linear"
)
pdf(file.path(fig_dir, "fig_01b_barc_nu120.pdf"), width = 8, height = 5)
plot(sim_nu120$yt, type = "b", pch = 16, ylim = c(0, 1), xlab = "", ylab = "",
     main = expression(paste("BARC model with ", nu == 120)))
lines(sim_nu120$mut, type = "b", pch = 15, col = "red")
legend("bottomleft", legend = c(expression(X[t]), expression(mu[t])),
       col = c("black", "red"), pch = c(16, 15), lty = 1, bty = "n")
dev.off()

# ------------------------------------------------------------------------------
# Figure 2 (Main paper): Manneville-Pomeau transformation (s = 0.75)
# ------------------------------------------------------------------------------
x_grid <- seq(0, 1, by = 1 / 1000)
mp_orb_300 <- map_orbit(u0 = pi / 4, n = 300L, map = 4L, theta = 0.75)
mp_orb_100k <- map_orbit(u0 = pi / 4, n = 100000L, map = 4L, theta = 0.75)

pdf(file.path(fig_dir, "fig_02a_mp_map.pdf"), width = wf, height = hf)
plot(x_grid, map_eval(x_grid, map = 4L, theta = 0.75),
     main = "Manneville-Pomeau transformation for s = 0.75",
     ylab = expression(bold(T[s](x))), xlab = expression(bold(x)))
dev.off()

pdf(file.path(fig_dir, "fig_02b_mp_path.pdf"), width = wf, height = hf)
par(mar = c(5, 4.6, 4, 2) + 0.1)
plot(mp_orb_300, main = "Sample path of the Manneville-Pomeau process for s = 0.75",
     xlab = expression(bold(t)),
     ylab = expression(bold(paste(T[s]^t, "(", u[0], ")", sep = ""))), col = "red")
lines(mp_orb_300)
dev.off()

pdf(file.path(fig_dir, "fig_02c_mp_hist.pdf"), width = wf, height = hf)
hist(mp_orb_100k, xlab = "",
     main = expression(bold("Histogram of the Manneville-Pomeau transformation")),
     breaks = 100)
dev.off()

# ------------------------------------------------------------------------------
# Figure 3 (Main paper): Unconditional density & histogram for Map 1 (kx mod 1)
# ------------------------------------------------------------------------------
y_grid <- seq(0.005, 0.995, by = 0.005)
nu_vals <- c(70, 35, 15, 5, 0.5, 0.1)
dens_m1 <- lapply(nu_vals, function(nv) uncond_density_map1(y_grid, nu = nv))

pdf(file.path(fig_dir, "fig_03a_map1_density.pdf"), width = wf, height = hf)
cols <- c("red", "blue", "green", "blueviolet", "burlywood", "black")
plot(y_grid, dens_m1[[6]], ylim = c(0, 2), type = "l", col = cols[6],
     ylab = expression(bold(f[Y[t]](x))), xlab = expression(bold(x)),
     main = "Unconditional density")
for (k in 1:5) lines(y_grid, dens_m1[[k]], col = cols[k])
legend(0.1, 2, col = cols, lty = 1, legend = nu_vals,
       title = expression(nu), cex = 0.8, adj = 0)
dev.off()

set.seed(1982)
orb_m1 <- map_orbit(u0 = pi / 4, n = 30000L, map = 1L, theta = 3)
st_m1  <- stats::rbeta(30000L, 15 * orb_m1, 15 * (1 - orb_m1))

pdf(file.path(fig_dir, "fig_03b_map1_hist.pdf"), width = wf, height = hf)
hist(st_m1, breaks = 100, freq = FALSE, main = "Histogram",
     xlab = expression(bold(x)), ylab = expression(bold(f[Y[t]](x))))
lines(y_grid, dens_m1[[3]], col = "green", lwd = 2)
dev.off()

# ------------------------------------------------------------------------------
# Figure 4 (Main paper): Unconditional density & histogram for Map 2 (Eq. 5)
# ------------------------------------------------------------------------------
dens_m2 <- lapply(nu_vals, function(nv) uncond_density_map2(y_grid, nu = nv, theta = 0.4))

pdf(file.path(fig_dir, "fig_04a_map2_density.pdf"), width = wf, height = hf)
plot(y_grid, dens_m2[[6]], ylim = c(0, 2.5), type = "l", col = cols[6],
     ylab = expression(bold(f[Y[t]](x))), xlab = expression(bold(x)),
     main = "Unconditional density")
for (k in 1:5) lines(y_grid, dens_m2[[k]], col = cols[k])
legend("topright", col = cols, lty = 1, legend = nu_vals,
       title = expression(nu), cex = 0.8)
dev.off()

set.seed(1982)
orb_m2 <- map_orbit(u0 = pi / 4, n = 30000L, map = 2L, theta = 0.4)
st_m2  <- stats::rbeta(30000L, 15 * orb_m2, 15 * (1 - orb_m2))

pdf(file.path(fig_dir, "fig_04b_map2_hist.pdf"), width = wf, height = hf)
hist(st_m2, breaks = 100, freq = FALSE, main = "Histogram",
     xlab = expression(bold(x)), ylab = expression(bold(f[Y[t]](x))))
lines(y_grid, dens_m2[[3]], col = "green", lwd = 2)
dev.off()

# ------------------------------------------------------------------------------
# Supplementary Material (Section 1): Dynamical system illustrations
# ------------------------------------------------------------------------------
# Map 1: T(x) = 3x mod 1
orb_3x <- map_orbit(u0 = pi / 10, n = 10000L, map = 1L, theta = 3)
pdf(file.path(supp_dir, "fig_S1_map1_map.pdf"), width = wf, height = hf)
plot(x_grid, map_eval(x_grid, map = 1L, theta = 3),
     main = "Map T(x) = 3x (mod 1)", xlab = "x", ylab = "T(x)")
dev.off()

pdf(file.path(supp_dir, "fig_S1_map1_path.pdf"), width = wf, height = hf)
plot(orb_3x[1:300], main = "Sample path of T(x) = 3x (mod 1)",
     xlab = "t", ylab = expression(T^t*(u[0])))
dev.off()

pdf(file.path(supp_dir, "fig_S1_map1_hist.pdf"), width = wf, height = hf)
hist(orb_3x, breaks = 20, xlab = "", main = "Histogram of T(x) = 3x (mod 1)")
dev.off()

# Map 2 (Eq. 5)
orb_dr <- map_orbit(u0 = pi / 4, n = 10000L, map = 2L, theta = 0.4)
pdf(file.path(supp_dir, "fig_S1_map2_map.pdf"), width = wf, height = hf)
plot(x_grid, map_eval(x_grid, map = 2L, theta = 0.4), main = "Map 2", ylab = "T(x)")
dev.off()

pdf(file.path(supp_dir, "fig_S1_map2_path.pdf"), width = wf, height = hf)
plot(orb_dr, main = "Sample path of Map 2", xlab = "t", ylab = "T(x)")
dev.off()

pdf(file.path(supp_dir, "fig_S1_map2_hist.pdf"), width = wf, height = hf)
hist(orb_dr, xlab = "", main = "Histogram of Map 2", breaks = 20)
dev.off()

# Map 3 (Logistic)
orb_log2 <- map_orbit(u0 = pi / 3.2, n = 40L, map = 3L, theta = 10 / 3)
pdf(file.path(supp_dir, "fig_S1_logistic_period2.pdf"), width = wf, height = hf)
par(mar = c(5, 4.6, 4, 2) + 0.1)
plot(orb_log2, main = expression(bold(paste("Sample path of the logistic map for ", theta == 10/3))),
     xlab = expression(bold(t)),
     ylab = expression(bold(paste(T[theta]^t, "(", u[0], ")", sep = ""))), col = "red")
lines(orb_log2)
dev.off()

orb_log4 <- map_orbit(u0 = pi / 10, n = 10000L, map = 3L, theta = 4)
pdf(file.path(supp_dir, "fig_S1_logistic_theta4_path.pdf"), width = wf, height = hf)
par(mar = c(5, 4.6, 4, 2) + 0.1)
plot(orb_log4, main = expression(bold(paste("Sample path of the Logistic map, for ", theta == 4))),
     xlab = expression(bold(t)),
     ylab = expression(bold(paste(T[theta]^t, "(", u[0], ")", sep = ""))))
dev.off()

pdf(file.path(supp_dir, "fig_S1_logistic_theta4_hist.pdf"), width = wf, height = hf)
hist(orb_log4, main = expression(bold(paste("Histogram of the Logistic map, for ", theta == 4))),
     xlab = "Orbit")
dev.off()

thetas_grid <- seq(3.55, 3.95, by = 0.05)
pdf(file.path(supp_dir, "fig_S1_logistic_grid.pdf"), width = 9, height = 9)
par(mfrow = c(3, 3))
for (th in thetas_grid) {
  orb_th <- map_orbit(u0 = pi / 10, n = 300L, map = 3L, theta = th)
  plot(orb_th, main = bquote(theta == .(th)), ylim = c(0, 1), ylab = "Orbit", xlab = "t", col = "red")
  lines(orb_th)
}
dev.off()

# Map 5 (Lasota-Mackey)
orb_lm <- map_orbit(u0 = pi / 4, n = 10000L, map = 5L)
pdf(file.path(supp_dir, "fig_S1_lm_map.pdf"), width = wf, height = hf)
plot(x_grid, map_eval(x_grid, map = 5L), main = "Lasota-Mackey's map", ylab = "T(x)")
dev.off()

pdf(file.path(supp_dir, "fig_S1_lm_path.pdf"), width = wf, height = hf)
par(mar = c(5, 4.6, 4, 2) + 0.1)
plot(orb_lm[1:300], main = "Sample path of the Lasota-Mackey's map",
     xlab = expression(bold(t)),
     ylab = expression(bold(paste(T^t, "(", u[0], ")", sep = ""))), col = "red")
lines(orb_lm[1:300])
dev.off()

pdf(file.path(supp_dir, "fig_S1_lm_hist.pdf"), width = wf, height = hf)
hist(orb_lm[1:500], xlab = "", main = expression(bold("Histogram of the Lasota-Mackey's map")),
     breaks = 200)
dev.off()

message("All dynamical systems figures generated.")
