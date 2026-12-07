# ==============================================================================
# Core helper functions for:
#   Pumi, G., Prass, T. S., & Souza, R. R. (2021). A dynamic model for double
#   bounded time series with chaotic driven conditional averages.
#   Scandinavian Journal of Statistics, 48(1), 68-86.
#   https://doi.org/10.1111/sjos.12439
#
# Built on top of the companion R package `BTSR` (`model = "BARC"`):
#   https://github.com/tsprass/BTSR
# ==============================================================================

suppressPackageStartupMessages({
  library(BTSR)
})

# ------------------------------------------------------------------------------
# Version check for BTSR chaotic multi-step forecasting fix
#
# In BTSR <= 1.1.1 (CRAN), mu_forecast_chaotic() mistakenly applied linkinv()
# instead of linkfun() when updating g12(mu_hat) in the AR recursion for h >= 2.
# This bug is fixed in BTSR > 1.1.1 (GitHub >= 1.1.1.9000).
# ------------------------------------------------------------------------------
btsr_needs_chaotic_forecast_fix <- function() {
  utils::packageVersion("BTSR") <= "1.1.1"
}

# ------------------------------------------------------------------------------
# Chaotic map evaluators (Maps 1 to 5 from the paper and BTSR)
#   1: T_k(x)     = (k * x) mod 1
#   2: T_theta(x) = x / theta if x < theta else theta * (x - theta) / (1 - theta)
#   3: Logistic   = theta * x * (1 - x)
#   4: Manneville-Pomeau = (x + x^(1 + theta)) mod 1
#   5: Lasota-Mackey     = x / (1 - x) if x <= 0.5 else 2 * x - 1
# ------------------------------------------------------------------------------
map_eval <- function(x, map = 4L, theta = 0.5) {
  switch(
    as.character(as.integer(map)),
    "1" = {
      v <- theta * x
      v - floor(v)
    },
    "2" = ifelse(x < theta, x / theta, theta * (x - theta) / (1 - theta)),
    "3" = theta * x * (1 - x),
    "4" = {
      v <- x + x^(1 + theta)
      v - floor(v)
    },
    "5" = ifelse(x <= 0.5, x / (1 - x), 2 * x - 1),
    stop("Unsupported map index: ", map, call. = FALSE)
  )
}

map_orbit <- function(u0, n, map = 4L, theta = 0.5) {
  orb <- numeric(n)
  orb[1] <- u0
  if (n >= 2L) {
    for (t in 2:n) {
      orb[t] <- map_eval(orb[t - 1L], map = map, theta = theta)
    }
  }
  orb
}

# ------------------------------------------------------------------------------
# Exact h-step-ahead BARC(p) forecast with automatic BTSR version guard
#
# - If installed BTSR > 1.1.1 (includes the mu_forecast_chaotic fix) and
#   `fit$forecast` already contains `nnew` steps, extracts `fit$forecast[, "mut"]`.
# - If installed BTSR <= 1.1.1 (or `force_r_fallback = TRUE`), computes the
#   exact h-step-ahead recursion in R matching BTSR's fixed Fortran routine.
# ------------------------------------------------------------------------------
forecast_barc <- function(fit, yt, nnew, map = 4L, linkg = "cloglog",
                          linkh = "linear", u0 = NULL, xreg = NULL,
                          xnew = NULL, xregar = TRUE,
                          force_r_fallback = FALSE) {
  if (nnew <= 0L) return(numeric(0))

  if (!force_r_fallback && !btsr_needs_chaotic_forecast_fix() &&
      !is.null(fit$forecast) && nrow(fit$forecast) >= nnew) {
    return(as.numeric(fit$forecast[seq_len(nnew), "mut"]))
  }

  # Extract fitted coefficients and fixed values
  coefs <- fit$coefficients
  fv    <- if (!is.null(fit$fixed.values)) fit$fixed.values else list()

  alpha <- if ("alpha" %in% names(coefs)) unname(coefs["alpha"]) else
    if (!is.null(fv$alpha)) as.numeric(fv$alpha) else 0

  phi_idx <- grep("^phi", names(coefs))
  phi <- if (length(phi_idx) > 0L) unname(coefs[phi_idx]) else numeric(0)
  p <- length(phi)

  beta_idx <- grep("^beta", names(coefs))
  beta <- if (length(beta_idx) > 0L) unname(coefs[beta_idx]) else numeric(0)

  theta <- if ("theta" %in% names(coefs)) unname(coefs["theta"]) else
    if (!is.null(fv$theta)) as.numeric(fv$theta) else 0

  if (is.null(u0)) {
    u0 <- if ("u0" %in% names(coefs)) unname(coefs["u0"]) else
      if (!is.null(fv$u0)) as.numeric(fv$u0) else pi / 4
  }

  g11 <- if (length(linkg) >= 1L) linkg[1] else "logit"
  g12 <- if (length(linkg) >= 2L) linkg[2] else g11

  n <- length(yt)
  Ts_last <- if (!is.null(fit$fitted.values) && "Tt" %in% colnames(fit$fitted.values)) {
    fit$fitted.values[n, "Tt"]
  } else {
    map_orbit(u0, n, map = map, theta = theta)[n]
  }

  XB <- numeric(n + nnew)
  if (length(beta) > 0L && !is.null(xreg)) {
    xreg_m <- as.matrix(xreg)
    xnew_m <- as.matrix(xnew)
    XB[seq_len(n)] <- as.numeric(xreg_m %*% beta)
    XB[(n + 1L):(n + nnew)] <- as.numeric(xnew_m %*% beta)
  }

  g11_obj <- BTSR::link.btsr(g11)
  g12_obj <- BTSR::link.btsr(g12)
  h_obj   <- BTSR::link.btsr(linkh)

  gy <- numeric(n + nnew)
  if (p > 0L) {
    gy[seq_len(n)] <- g12_obj$linkfun(yt)
  }

  mu_hat <- numeric(nnew)
  Ts_cur <- Ts_last
  for (h in seq_len(nnew)) {
    Ts_cur <- map_eval(Ts_cur, map = map, theta = theta)
    hT <- h_obj$linkfun(Ts_cur)
    eta_h <- alpha + XB[n + h] + hT
    if (p > 0L) {
      for (j in seq_len(p)) {
        eta_h <- eta_h + phi[j] * gy[n + h - j]
        if (xregar && length(beta) > 0L) {
          eta_h <- eta_h - phi[j] * XB[n + h - j]
        }
      }
    }
    mu_hat[h] <- g11_obj$linkinv(eta_h)
    if (p > 0L) {
      gy[n + h] <- if (g11 == g12) eta_h else g12_obj$linkfun(mu_hat[h])
    }
  }
  mu_hat
}

# ------------------------------------------------------------------------------
# Unconditional marginal densities of pure BARC models (Figures 3 and 4)
# ------------------------------------------------------------------------------
uncond_density_map1 <- function(y, nu) {
  vapply(y, function(yi) {
    g <- function(z) {
      stats::dbeta(yi, shape1 = nu * z, shape2 = nu * (1 - z))
    }
    stats::integrate(g, lower = 0, upper = 1)$value
  }, numeric(1))
}

uncond_density_map2 <- function(y, nu, theta = 0.4) {
  # ACIM density of Map 2 (Eq. 5):
  #   f_D(z) = 1 / (theta * (2 - theta)) for 0 <= z <= theta
  #   f_D(z) = 1 / (2 - theta)           for theta < z <= 1
  vapply(y, function(yi) {
    g <- function(z) {
      stats::dbeta(yi, shape1 = nu * z, shape2 = nu * (1 - z))
    }
    i1 <- stats::integrate(g, lower = 0, upper = theta)$value / (theta * (2 - theta))
    i2 <- stats::integrate(g, lower = theta, upper = 1)$value / (2 - theta)
    i1 + i2
  }, numeric(1))
}

# ------------------------------------------------------------------------------
# Likelihood-grid starting value selection for pure BARC simulation
# ------------------------------------------------------------------------------
select_barc_start <- function(yt, u0, map = 1L, precs = c(5, 50, 100),
                              thetas = 3, linkg = "linear", linkh = "linear") {
  llks <- matrix(-Inf, nrow = length(precs), ncol = length(thetas))
  for (i in seq_along(precs)) {
    for (j in seq_along(thetas)) {
      ext <- try(
        BTSR::btsr.extract(
          model = "BARC", yt = yt, p = 0L,
          coefs = list(alpha = 0, theta = thetas[j], nu = precs[i]),
          fixed.values = list(u0 = u0),
          linkg = linkg, linkh = linkh, map = map,
          llk = TRUE, sco = FALSE, info = FALSE
        ),
        silent = TRUE
      )
      if (!inherits(ext, "try-error") && is.finite(ext$sll)) {
        llks[i, j] <- ext$sll
      }
    }
  }
  w <- which(llks == max(llks), arr.ind = TRUE)
  list(nu = precs[w[1, 1]], theta = thetas[w[1, 2]])
}

# ------------------------------------------------------------------------------
# Two-stage (L-BFGS-B -> Nelder-Mead) BARC(p) estimation via BTSR
# ------------------------------------------------------------------------------
fit_barc_two_stage <- function(yt, nnew = 0L, p = 1L, u0, map = 4L,
                               linkg = "cloglog", linkh = "linear",
                               start0 = NULL,
                               lower = list(theta = 0, nu = 0),
                               upper = list(theta = 1),
                               maxit = 1000L, xreg = NULL, xnew = NULL) {
  if (is.null(start0)) {
    g_obj <- BTSR::link.btsr(linkg[1])
    start0 <- list(
      alpha = g_obj$linkfun(mean(yt)),
      phi   = rep(0, p),
      theta = 0.1,
      nu    = 20
    )
  }

  f1 <- try(suppressWarnings(BTSR::btsr.fit(
    model = "BARC", yt = as.numeric(yt), xreg = xreg,
    nnew = nnew, xnew = xnew, p = p,
    start = start0, fixed.values = list(u0 = u0),
    lower = lower, upper = upper,
    linkg = linkg, linkh = linkh, map = map,
    control = list(method = "L-BFGS-B", maxit = maxit,
                   factr = 1e7, pgtol = 1e-12, iprint = -1),
    report = FALSE, info = FALSE
  )), silent = TRUE)

  if (inherits(f1, "try-error") || is.null(f1$coefficients) ||
      any(!is.finite(f1$coefficients))) {
    s2 <- start0
  } else {
    c1 <- f1$coefficients
    s2 <- list(
      alpha = unname(c1["alpha"]),
      phi   = unname(c1[grep("^phi", names(c1))]),
      theta = unname(c1["theta"]),
      nu    = unname(c1["nu"])
    )
    if (!is.null(xreg)) {
      s2$beta <- unname(c1[grep("^beta", names(c1))])
    }
  }

  f2 <- try(suppressWarnings(BTSR::btsr.fit(
    model = "BARC", yt = as.numeric(yt), xreg = xreg,
    nnew = nnew, xnew = xnew, p = p,
    start = s2, fixed.values = list(u0 = u0),
    lower = lower, upper = upper,
    linkg = linkg, linkh = linkh, map = map,
    control = list(method = "Nelder-Mead", maxit = maxit,
                   stopcr = 1e-4, iprint = -1),
    report = FALSE, info = TRUE
  )), silent = TRUE)

  f2
}

# ------------------------------------------------------------------------------
# Forecast accuracy metrics (Table 3: MAPE%, MPE%, ME, MAE, RMSE)
# ------------------------------------------------------------------------------
calc_forecast_metrics <- function(obs, pred) {
  err <- obs - pred
  c(
    MAPE = mean(abs(err / obs)) * 100,
    MPE  = mean(err / obs) * 100,
    ME   = mean(err),
    MAE  = mean(abs(err)),
    RMSE = sqrt(mean(err^2))
  )
}

# ------------------------------------------------------------------------------
# 3x3 scatter + marginal density histograms + marginal boxplots layout
# (used for Supplementary Material joint parameter plots)
# ------------------------------------------------------------------------------
plot_joint_pair <- function(df, x_col, y_col, color_col,
                            x_true = NULL, y_true = NULL,
                            color_mode = c("continuous", "discrete"),
                            palette = c("red", "blue", "black"),
                            discrete_labels = NULL,
                            discrete_name = "Sample size (n): ",
                            binwidth_x = NULL, binwidth_y = NULL,
                            alpha_pts = 0.5) {
  color_mode <- match.arg(color_mode)

  if (is.null(binwidth_x)) binwidth_x <- 0.01 * diff(range(df[[x_col]], na.rm = TRUE))
  if (is.null(binwidth_y)) binwidth_y <- 0.01 * diff(range(df[[y_col]], na.rm = TRUE))
  if (!is.finite(binwidth_x) || binwidth_x <= 0) binwidth_x <- 0.01
  if (!is.finite(binwidth_y) || binwidth_y <= 0) binwidth_y <- 0.01

  if (color_mode == "continuous") {
    p1 <- ggpubr::ggscatter(df, x = x_col, y = y_col, size = 1,
                            alpha = alpha_pts, color = color_col) +
      ggpubr::border() +
      ggpubr::gradient_color(palette)
    p2 <- ggpubr::gghistogram(df, x = x_col, y = "density",
                              binwidth = binwidth_x, fill = "lightgray", xlab = "")
    p3 <- ggpubr::gghistogram(df, x = y_col, y = "density",
                              binwidth = binwidth_y, fill = "lightgray", xlab = "") +
      ggplot2::coord_flip()
    p4 <- ggpubr::ggboxplot(df[[x_col]], width = 0.3, fill = "lightgray", ylab = "") +
      ggplot2::coord_flip() +
      ggplot2::theme(axis.title.y = ggplot2::element_blank(),
                     axis.text.y  = ggplot2::element_blank(),
                     axis.ticks.y = ggplot2::element_blank())
    p5 <- ggpubr::ggboxplot(df[[y_col]], width = 0.3, fill = "lightgray", ylab = "") +
      ggplot2::theme(axis.title.x = ggplot2::element_blank(),
                     axis.text.x  = ggplot2::element_blank(),
                     axis.ticks.x = ggplot2::element_blank())
    widths  <- c(0.6, 2, 1)
    heights <- c(1, 2, 0.6)
  } else {
    lvls <- levels(factor(df[[color_col]]))
    if (is.null(discrete_labels)) discrete_labels <- lvls
    p1 <- ggpubr::ggscatter(df, x = x_col, y = y_col, size = 1,
                            alpha = alpha_pts, color = color_col) +
      ggpubr::border() +
      ggplot2::scale_color_manual(values = palette, name = discrete_name,
                                  breaks = lvls, labels = discrete_labels)
    p2 <- ggpubr::gghistogram(df, x = x_col, y = "density",
                              color = color_col, fill = color_col,
                              binwidth = binwidth_x, alpha = alpha_pts, xlab = "") +
      ggplot2::scale_color_manual(values = palette, name = discrete_name,
                                  breaks = lvls, labels = discrete_labels) +
      ggplot2::scale_fill_manual(values = palette, name = discrete_name,
                                 breaks = lvls, labels = discrete_labels)
    p3 <- ggpubr::gghistogram(df, x = y_col, y = "density",
                              color = color_col, fill = color_col,
                              binwidth = binwidth_y, alpha = alpha_pts, xlab = "") +
      ggplot2::scale_color_manual(values = palette) +
      ggplot2::scale_fill_manual(values = palette) +
      ggplot2::coord_flip() +
      ggplot2::theme(axis.title.x = ggplot2::element_blank(),
                     axis.text.x  = ggplot2::element_blank(),
                     axis.ticks.x = ggplot2::element_blank())
    p4 <- ggpubr::ggboxplot(df, x = color_col, y = x_col, width = 0.3,
                            fill = color_col, ylab = "", alpha = alpha_pts) +
      ggplot2::scale_fill_manual(values = palette) +
      ggplot2::coord_flip() +
      ggplot2::theme(axis.title.y = ggplot2::element_blank(),
                     axis.text.y  = ggplot2::element_blank(),
                     axis.ticks.y = ggplot2::element_blank())
    p5 <- ggpubr::ggboxplot(df, x = color_col, y = y_col, width = 0.3,
                            fill = color_col, ylab = "", alpha = alpha_pts) +
      ggplot2::scale_fill_manual(values = palette) +
      ggplot2::theme(axis.title.x = ggplot2::element_blank(),
                     axis.text.x  = ggplot2::element_blank(),
                     axis.ticks.x = ggplot2::element_blank())
    widths  <- c(1, 2, 1)
    heights <- c(1, 2, 1)
  }

  if (!is.null(x_true) && x_true > min(df[[x_col]], na.rm = TRUE) &&
      x_true < max(df[[x_col]], na.rm = TRUE)) {
    p1 <- p1 + ggplot2::geom_vline(xintercept = x_true)
  }
  if (!is.null(y_true) && y_true > min(df[[y_col]], na.rm = TRUE) &&
      y_true < max(df[[y_col]], na.rm = TRUE)) {
    p1 <- p1 + ggplot2::geom_hline(yintercept = y_true)
  }

  ggpubr::ggarrange(
    NULL, p2, NULL,
    p5,   p1, p3,
    NULL, p4, NULL,
    ncol = 3, nrow = 3, align = "hv",
    widths = widths, heights = heights,
    common.legend = TRUE
  )
}
