# ============================================================================
# SimCodeNPIV.R
#
# Simulation: Freyberger and Horowitz (2015) design  —  Section 5.3, Figure 4
#
# DGP:  X in {2,...,7}, W in {0,1}, Z ~ N(0,1)
#       Y = g(X) + X*Z^2 - E[X|W]
#       g = (23,17,13,11,9,8)',  shape constraint: g decreasing
#       Functional: L(g) = g(2);  identified set: [20.21, 24.61]
#
# Parameters: n in {500, 2000, 5000}, n_sim = 1000, alpha = 0.05, prop = 0.5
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
run_power_curve_npiv <- function(L_grid,
                                 n, n_sim,
                                 g_vec,
                                 prop = 0.5,
                                 alpha = 0.05,
                                 seed = 123) {

  out <- vector("list", length(L_grid))

  progressr::with_progress({
    prog <- progressr::progressor(steps = length(L_grid) * n_sim)

    for (i in seq_along(L_grid)) {
      L_c <- L_grid[i]
      message(sprintf("[npiv] Running L_c = %g", L_c))

      results <- future.apply::future_lapply(seq_len(n_sim), function(s) {
        prog()
        sim_seed   <- seed + 100000L * as.integer(L_c) + s
        split_seed <- sim_seed + 999999L

        dat <- data_npiv(n = n, g_vec = g_vec, seed = sim_seed)

        Tn1 <- tryCatch(
          T_split_npiv(data = dat, prop = prop, L_c = L_c,
                       solver = 1, seed = split_seed),
          error = function(e) NA_real_
        )
        Tn2 <- tryCatch(
          T_split_npiv(data = dat, prop = prop, L_c = L_c,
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
        grid_value   = L_c,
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
plot_power_npiv_gg <- function(out,
                               L_grid = out$grid_value,
                               id_lb = NULL, id_ub = NULL,
                               alpha_line = 0.05,
                               xlab = expression(g[1]),
                               ylab = "Rejection Probability",
                               title = NULL) {

  df <- rbind(
    data.frame(L_c = out$grid_value, power = out$power_s1, solver = "Full"),
    data.frame(L_c = out$grid_value, power = out$power_s2, solver = "Screen")
  )

  x_min <- min(L_grid, na.rm = TRUE)
  x_max <- max(L_grid, na.rm = TRUE)

  p <- ggplot(df, aes(L_c, power, linetype = solver)) +
    geom_line(linewidth = 1.1, color = "black") +
    scale_linetype_manual(values = c("Full" = "solid", "Screen" = "dashed")) +
    coord_cartesian(xlim = c(x_min, x_max), ylim = c(0, 1.01), expand = FALSE) +
    labs(x = xlab, y = ylab, title = title, linetype = NULL) +
    theme_classic(base_size = 13) +
    theme(legend.position   = "none",
          legend.key.width  = grid::unit(3.5, "lines"))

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
# True identified set bounds
# --------------------------------------------------------------------------
L_bound <- function(c_vec, pi_mat, S, m, bound = "ub") {
  dir <- if (bound == "ub") "max" else "min"
  n_var  <- length(c_vec)
  A_eq   <- t(pi_mat)
  n_eq   <- length(m)
  A_ineq <- S
  b_ineq <- rep(0, nrow(S))

  model <- list(
    obj        = c_vec,
    A          = rbind(A_eq, A_ineq),
    rhs        = c(m, b_ineq),
    sense      = c(rep("=", n_eq), rep("<=", nrow(S))),
    modelsense = dir,
    lb         = rep(-Inf, n_var),
    ub         = rep( Inf, n_var),
    vtype      = rep("C", n_var)
  )
  gurobi::gurobi(model, params = list(OutputFlag = 0, Method = 1))
}

# --------------------------------------------------------------------------
# Run
# --------------------------------------------------------------------------
future::plan(future::multisession, workers = max(1, future::availableCores() - 1))

g_vec  <- c(23, 17, 13, 11, 9, 8)
L_grid <- seq(0, 60, by = 1)

out_npiv <- run_power_curve_npiv(L_grid,
                                 n = 5000, n_sim = 1000,
                                 g_vec = g_vec,
                                 prop = 0.5, alpha = 0.05, seed = 123)

# Compute true identified set
pi_true <- t(matrix(c(
  0.20, 0.10, 0.06, 0.05, 0.03, 0.03,
  0.15, 0.12, 0.07, 0.08, 0.06, 0.05
), nrow = 2, byrow = TRUE))
m_true <- t(pi_true) %*% g_vec
c_vec  <- c(1, rep(0, 5))
S      <- gen_S(6)

p_npiv <- plot_power_npiv_gg(out_npiv,
                             L_grid = L_grid,
                             id_lb = L_bound(c_vec, pi_true, S, m_true, "lb")$objval,
                             id_ub = L_bound(c_vec, pi_true, S, m_true, "ub")$objval,
                             title = "")
print(p_npiv)
