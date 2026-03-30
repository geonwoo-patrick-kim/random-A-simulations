# ============================================================================
# SimCodeHighDim.R
#
# Simulation: High-dimensional CSS design  —  Section 5.1, Figure 2(e)-(f)
#
# DGP:  Same as SimCodeCSS.R (Cox, Shi, and Shimizu, 2025)
#       X ~ N(mu, I_J),  C ~ N(nu, 2*I_J)
#       A0 = E[C],  A1 = I_J,  b = -E[X] - v*theta
#       Identified set: (-Inf, 0]
#
# Parameters: J in {200, 500}, n in {500, 2000}, n_sim = 1000, alpha = 0.05
#
# Dependencies: RandomAFuncs.R, gurobi, future, future.apply, Matrix,
#               ggplot2, ggpattern, progressr
# ============================================================================
rm(list = ls())

library(future)
library(future.apply)
library(gurobi)
library(MASS)
library(Matrix)
library(ggplot2)
library(ggpattern)
library(progressr)

source("RandomAFuncs.R")

# --------------------------------------------------------------------------
# Simulation engine
# --------------------------------------------------------------------------
run_power_curve_css_highdim <- function(theta_grid,
                                        n, n_sim,
                                        J, q = 0,
                                        prop = 0.5,
                                        alpha = 0.05,
                                        seed = 123) {

  out <- vector("list", length(theta_grid))

  progressr::with_progress({
    prog <- progressr::progressor(steps = length(theta_grid) * n_sim)

    for (i in seq_along(theta_grid)) {
      theta0 <- theta_grid[i]
      message(sprintf("[css-highdim] Running J = %d, theta0 = %g", J, theta0))

      results <- future.apply::future_lapply(seq_len(n_sim), function(s) {
        prog()
        sim_seed   <- seed + 100000L * i + s
        split_seed <- sim_seed + 999999L

        dat <- data_css(n = n, J = J, q = q, seed = sim_seed)

        Tn1 <- tryCatch(
          T_split_css(data = dat, prop = prop, theta0 = theta0,
                      solver = 1, seed = split_seed),
          error = function(e) NA_real_
        )
        Tn2 <- tryCatch(
          T_split_css(data = dat, prop = prop, theta0 = theta0,
                      solver = 2, seed = split_seed),
          error = function(e) NA_real_
        )

        ok1 <- !is.na(Tn1);  ok2 <- !is.na(Tn2)
        pval1 <- if (ok1) 1 - stats::pnorm(Tn1) else 1
        pval2 <- if (ok2) 1 - stats::pnorm(Tn2) else 1

        list(Tn1 = Tn1, ok1 = ok1, test1 = (ok1 && (pval1 <= alpha)),
             Tn2 = Tn2, ok2 = ok2, test2 = (ok2 && (pval2 <= alpha)))
      }, future.seed = TRUE)

      T1   <- vapply(results, `[[`, numeric(1), "Tn1")
      ok1  <- vapply(results, `[[`, logical(1), "ok1")
      rej1 <- vapply(results, `[[`, logical(1), "test1")

      T2   <- vapply(results, `[[`, numeric(1), "Tn2")
      ok2  <- vapply(results, `[[`, logical(1), "ok2")
      rej2 <- vapply(results, `[[`, logical(1), "test2")

      out[[i]] <- data.frame(
        grid_value   = theta0,
        power_s1     = mean(rej1),
        mean_T_s1    = if (any(ok1)) mean(T1[ok1]) else NA_real_,
        fail_rate_s1 = mean(!ok1),
        power_s2     = mean(rej2),
        mean_T_s2    = if (any(ok2)) mean(T2[ok2]) else NA_real_,
        fail_rate_s2 = mean(!ok2)
      )
    }
  })

  do.call(rbind, out)
}

# --------------------------------------------------------------------------
# Plotting
# --------------------------------------------------------------------------
plot_power_css_gg <- function(out,
                              theta_grid = out$grid_value,
                              id_lb = NULL, id_ub = NULL,
                              alpha_line = 0.05,
                              xlab = expression(theta),
                              ylab = "Rejection Probability",
                              title = NULL) {

  df <- rbind(
    data.frame(theta = out$grid_value, power = out$power_s1, solver = "Full"),
    data.frame(theta = out$grid_value, power = out$power_s2, solver = "Screen")
  )

  x_min <- min(theta_grid, na.rm = TRUE)
  x_max <- max(theta_grid, na.rm = TRUE)

  p <- ggplot(df, aes(theta, power, linetype = solver)) +
    geom_line(linewidth = 1.1, color = "black") +
    scale_linetype_manual(values = c("Full" = "solid", "Screen" = "dashed")) +
    coord_cartesian(xlim = c(x_min, x_max), ylim = c(0, 1.01), expand = FALSE) +
    labs(x = xlab, y = ylab, title = title, linetype = NULL) +
    theme_classic(base_size = 13) +
    theme(legend.position   = "none",
          legend.key.width  = grid::unit(4, "lines"),
          legend.key.height = grid::unit(1.3, "lines"),
          legend.text       = element_text(size = 13))

  if (!is.null(alpha_line))
    p <- p + geom_hline(yintercept = alpha_line, linetype = "dotted", color = "grey40")

  rects <- data.frame()
  if (!is.null(id_lb) && !is.null(id_ub))
    rects <- data.frame(xmin = id_lb, xmax = id_ub, ymin = 0, ymax = 1)
  else if (!is.null(id_lb))
    rects <- data.frame(xmin = id_lb, xmax = x_max, ymin = 0, ymax = 1)
  else if (!is.null(id_ub))
    rects <- data.frame(xmin = x_min, xmax = id_ub, ymin = 0, ymax = 1)

  if (nrow(rects) > 0) {
    p <- p +
      geom_rect_pattern(data = rects,
                        aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
                        inherit.aes = FALSE,
                        pattern = "stripe", pattern_angle = 45,
                        pattern_density = 0.1, pattern_spacing = 0.01,
                        pattern_fill = "grey20", pattern_alpha = 0.18,
                        fill = NA, color = NA)
  }

  if (!is.null(id_lb)) p <- p + geom_vline(xintercept = id_lb, linetype = "dotted", color = "grey40")
  if (!is.null(id_ub)) p <- p + geom_vline(xintercept = id_ub, linetype = "dotted", color = "grey40")

  p
}

# --------------------------------------------------------------------------
# Run
# --------------------------------------------------------------------------
future::plan(future::multisession, workers = max(1, future::availableCores() - 1))

theta_grid <- seq(-0.05, 0.3, by = 0.01)

for (J in c(200, 500)) {
  for (n in c(500, 2000)) {
    message(sprintf("=== Starting J = %d, n = %d ===", J, n))

    out <- run_power_curve_css_highdim(theta_grid,
                                       n = n, n_sim = 1000,
                                       J = J, q = 0,
                                       prop = 0.5, alpha = 0.05, seed = 123)

    p <- plot_power_css_gg(out,
                           id_lb = -0.05, id_ub = 0,
                           xlab = expression(theta),
                           title = bquote(italic(J) == .(J) * "," ~~
                                          italic(n) == .(format(n, big.mark = ","))))
    print(p)
  }
}
