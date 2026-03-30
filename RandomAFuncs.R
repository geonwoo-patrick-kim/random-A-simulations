# ============================================================================
# RandomAFuncs.R
#
# Core functions for:
#   "Inference for Linear Systems with Unknown Coefficients"
#   Bai, Ponomarev, Tabord-Meehan, Santos, Shaikh, Torgovitsky (2026)
#
# Implements:
#   - Influence-function-based variance (Eq. 19, Lemma C.10)
#   - Tuning parameter c_n = sqrt(log(log(log(n)))) * d_1^{1/3}
# ============================================================================

# ============================================================================
# SECTION 1: DATA GENERATION
# ============================================================================

data_css <- function(n = 500, J = 3, q = 0, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)

  mu_true <- c(-1, 1, rep(1 - q / sqrt(n), J - 2L))
  C_true  <- c( 1, -1, rep(-1, J - 2L))

  mu_draws <- matrix(rnorm(n * J), n, J) +
    matrix(mu_true, n, J, byrow = TRUE)
  C_draws  <- sqrt(2) * matrix(rnorm(n * J), n, J) +
    matrix(C_true, n, J, byrow = TRUE)

  df_mu <- as.data.frame(mu_draws)
  names(df_mu) <- paste0("mu_", seq_len(J))
  df_C <- as.data.frame(C_draws)
  names(df_C) <- paste0("C_", seq_len(J))

  cbind(df_mu, df_C)
}

data_npiv <- function(n = 1000, g_vec, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)

  Wvals <- 0:1
  Xvals <- 2:7

  pi_matrix <- matrix(c(
    0.20, 0.10, 0.06, 0.05, 0.03, 0.03,
    0.15, 0.12, 0.07, 0.08, 0.06, 0.05
  ), nrow = 2, byrow = TRUE)

  pvec <- as.vector(pi_matrix)
  pW   <- rowSums(pi_matrix)
  EX_W0 <- sum(Xvals * pi_matrix[1, ]) / pW[1]
  EX_W1 <- sum(Xvals * pi_matrix[2, ]) / pW[2]

  idx   <- sample.int(length(pvec), size = n, replace = TRUE, prob = pvec)
  w_idx <- ((idx - 1L) %% 2L) + 1L
  x_idx <- ((idx - 1L) %/% 2L) + 1L

  W  <- Wvals[w_idx]
  X  <- Xvals[x_idx]
  Z  <- rnorm(n)
  EX <- ifelse(W == 0, EX_W0, EX_W1)
  U  <- X * Z^2 - EX
  Y  <- g_vec[x_idx] + U

  data.frame(Y = Y, X = X, W = W)
}

data_mst <- function(n, p0, p1, pars, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)

  Z  <- rbinom(n, 1, 0.5)
  U  <- runif(n)
  W  <- runif(n)
  pZ <- ifelse(Z == 0, p0, p1)
  D  <- as.integer(U <= pZ)
  m1 <- pars[1] + pars[2] * U + pars[3] * U^2
  Y1 <- as.integer(W <= m1)
  Y  <- D * Y1

  data.frame(Y = Y, D = D, Z = Z)
}

# ============================================================================
# SECTION 2: CONSTRUCTION OF A0 AND B = [A1 | -beta]
# ============================================================================

construct_AB_css <- function(data, theta0) {
  mu_cols <- grep("^mu_", names(data), value = TRUE)
  C_cols  <- grep("^C_",  names(data), value = TRUE)

  mu_hat <- colMeans(data[mu_cols])
  C_hat  <- colMeans(data[C_cols])
  J      <- length(mu_hat)
  e      <- c(1, 1, rep(0, J - 2L))

  A0 <- matrix(C_hat, nrow = J, ncol = 1)
  A1 <- diag(J)
  b  <- -mu_hat - e * theta0

  list(A0 = A0, B = cbind(A1, -b))
}

construct_AB_mst <- function(data, theta_0) {
  Y  <- data$Y;  D <- data$D;  Z <- data$Z
  YD <- Y * D

  p0 <- mean(D[Z == 0]);  p1 <- mean(D[Z == 1])
  m0 <- mean(YD[Z == 0]); m1 <- mean(YD[Z == 1])

  A0 <- matrix(0, nrow = 5, ncol = 1)
  A1 <- rbind(
    c( 2/3,  -1/6,  1/3, 0, 0),
    c( p0 - p0^3/3, p0^3/3 - p0^2/2, p0^3/3, 0, 0),
    c( p1 - p1^3/3, p1^3/3 - p1^2/2, p1^3/3, 0, 0),
    c( 1,     0,    0, 1, 0),
    c(-2,     1,    2, 0, 1)
  )
  b <- c(theta_0, m0, m1, 1, 0)

  list(A0 = A0, B = cbind(A1, -b))
}

m_est <- function(data) {
  W_vals <- sort(unique(data$W))
  colMeans(t(sapply(seq_len(nrow(data)), function(i) {
    data$Y[i] * (data$W[i] == W_vals)
  })))
}

pi_est <- function(data) {
  table(data$X, data$W) / nrow(data)
}

gen_S <- function(J) {
  S <- matrix(0, nrow = J - 1, ncol = J)
  for (i in seq_len(J - 1)) {
    S[i, i]     <- -1
    S[i, i + 1] <-  1
  }
  S
}

construct_AB_npiv <- function(data, L_c) {
  pi_hat <- pi_est(data)
  m_hat  <- m_est(data)
  S      <- gen_S(6)

  K <- nrow(pi_hat);  J <- ncol(pi_hat);  M <- nrow(S)

  A0 <- rbind(t(pi_hat), S, matrix(c(1, rep(0, K - 1L)), 1, K))
  A1 <- rbind(matrix(0, J, M), diag(M), matrix(0, 1, M))
  b  <- c(m_hat, rep(0, M), L_c)

  list(A0 = A0, B = cbind(A1, -b))
}

# ============================================================================
# SECTION 3: VARIANCE COMPUTATION (INFLUENCE FUNCTION APPROACH)
#
# Reference: Equation (19) and Lemma C.10.
#
# For each j in {1,...,d1+1}, we compute the per-observation scalar
#   s_{i,j} = xi_hat_j(Z_i)' y
# and return sigma_hat_j = sd(s_{.,j}).
#
# When d0 = 0 (MST), M0 = I and the Psi/A0-dagger terms vanish.
# ============================================================================

compute_sigma_css <- function(data, M0, A0, B, y) {
  J  <- nrow(M0)
  n  <- nrow(data)
  Jp <- ncol(B)

  mu_cols <- grep("^mu_", names(data), value = TRUE)
  C_cols  <- grep("^C_",  names(data), value = TRUE)
  X_cen   <- scale(as.matrix(data[mu_cols]), scale = FALSE)
  C_cen   <- scale(as.matrix(data[C_cols]),  scale = FALSE)

  u     <- as.numeric(A0) / sum(A0^2)
  psi   <- as.numeric(M0 %*% y)
  alpha <- sum(u * y)

  W <- C_cen %*% M0
  s <- as.numeric(C_cen %*% psi)

  sigmas <- numeric(Jp)

  for (j in seq_len(J)) {
    sigmas[j] <- sd(-u[j] * s - alpha * W[, j])
  }

  b_last <- B[, Jp]
  beta_b <- sum(u * b_last)
  r      <- as.numeric(C_cen %*% (M0 %*% b_last))
  t_vec  <- as.numeric(X_cen %*% psi)

  sigmas[Jp] <- sd(t_vec - beta_b * s - alpha * r)
  sigmas
}

compute_sigma_mst <- function(data, B, y) {
  Y  <- data$Y;  D <- data$D;  Z <- data$Z
  YD <- Y * D;   n <- length(Y)

  p0 <- mean(D[Z == 0]);  p1 <- mean(D[Z == 1])
  m0 <- mean(YD[Z == 0]); m1 <- mean(YD[Z == 1])
  pi0 <- mean(Z == 0);    pi1 <- mean(Z == 1)

  z0 <- as.numeric(Z == 0);  z1 <- as.numeric(Z == 1)
  IF_p0 <- z0 * (D  - p0) / pi0
  IF_p1 <- z1 * (D  - p1) / pi1
  IF_m0 <- z0 * (YD - m0) / pi0
  IF_m1 <- z1 * (YD - m1) / pi1

  gp0 <- 1 - p0^2;    gp1 <- 1 - p1^2
  hp0 <- -p0 + p0^2;  hp1 <- -p1 + p1^2
  kp0 <- p0^2;        kp1 <- p1^2

  sigmas <- numeric(ncol(B))

  sigmas[1] <- sd(y[2] * gp0 * IF_p0 + y[3] * gp1 * IF_p1)
  sigmas[2] <- sd(y[2] * hp0 * IF_p0 + y[3] * hp1 * IF_p1)
  sigmas[3] <- sd(y[2] * kp0 * IF_p0 + y[3] * kp1 * IF_p1)
  sigmas[4] <- 0
  sigmas[5] <- 0
  sigmas[6] <- sd(-y[2] * IF_m0 - y[3] * IF_m1)

  sigmas
}

compute_sigma_npiv <- function(data, M0, A0, B, y, S, L_c) {
  X_vals <- sort(unique(data$X))
  W_vals <- sort(unique(data$W))

  J_x <- length(X_vals);  K <- length(W_vals)
  p   <- nrow(M0);        d0 <- ncol(A0)
  n   <- nrow(data);      Jp <- ncol(B)

  A0_dag <- solve(crossprod(A0), t(A0))
  psi    <- as.numeric(M0 %*% y)
  eta    <- as.numeric(A0_dag %*% y)

  W_ind  <- outer(data$W, W_vals, "==") * 1
  X_ind  <- outer(data$X, X_vals, "==") * 1

  pi_hat <- as.matrix(table(factor(data$X, levels = X_vals),
                            factor(data$W, levels = W_vals))) / n
  m_hat  <- colMeans(data$Y * W_ind)

  make_Psi_v <- function(v) {
    Wv   <- as.numeric(W_ind %*% v[1:K])
    base <- as.numeric(pi_hat %*% v[1:K])
    sweep(X_ind * Wv, 2, base)
  }

  Psi_psi <- make_Psi_v(psi)

  sigmas <- numeric(Jp)

  for (j in seq_len(Jp)) {
    b_j    <- B[, j]
    a_j    <- as.numeric(A0_dag %*% b_j)
    c_j    <- as.numeric(M0 %*% b_j)
    Psi_cj <- make_Psi_v(c_j)

    term_a   <- as.numeric(Psi_psi %*% a_j)
    term_eta <- as.numeric(Psi_cj  %*% eta)

    if (j < Jp) {
      xi_j <- -term_a - term_eta
    } else {
      phi_psi <- numeric(n)
      for (k in seq_len(K)) {
        phi_psi <- phi_psi +
          psi[k] * (-(data$Y * W_ind[, k] - m_hat[k]))
      }
      xi_j <- phi_psi - term_a - term_eta
    }
    sigmas[j] <- sd(xi_j)
  }
  sigmas
}

sigma_css_fn <- function() {
  function(data, M0, B, A0, y_star)
    compute_sigma_css(data, M0, A0, B, y_star)
}

sigma_mst_fn <- function() {
  function(data, M0, B, A0, y_star)
    compute_sigma_mst(data, B, y_star)
}

sigma_npiv_fn <- function(S, L_c) {
  force(S); force(L_c)
  function(data, M0, B, A0, y_star)
    compute_sigma_npiv(data, M0, A0, B, y_star, S, L_c)
}

# ============================================================================
# SECTION 4: DIRECTION SELECTION (LINEAR PROGRAMS)
# ============================================================================

gu_params <- list(OutputFlag = 0, Threads = 1, TimeLimit = 10)

compute_c_n <- function(n, p, d1) {
  sqrt(log(log(log(n)))) * d1^(1/3)
}

# Direct method LP (Eq. 20 with (J*)^c = det_rows)
compute_y_star <- function(B, M0, n, sigma = 1, eps = 1e-8,
                           det_rows = NULL,
                           warm = NULL, params = gu_params,
                           return_basis = FALSE) {
  J <- ncol(B);  p <- nrow(B)

  s <- if (length(sigma) == 1) rep(sigma + eps, J) else (sigma + eps)

  Bscaled_t <- sqrt(n) * (t(B) %*% M0 / s)

  det_rows <- unique(det_rows[!is.na(det_rows)])
  det_rows <- det_rows[det_rows >= 1 & det_rows <= J]
  rnd_rows <- setdiff(seq_len(J), det_rows)

  A_rnd <- if (length(rnd_rows) > 0) {
    Matrix::Matrix(cbind(Bscaled_t[rnd_rows, , drop = FALSE],
                         -Bscaled_t[rnd_rows, , drop = FALSE], -1),
                   sparse = TRUE)
  } else {
    Matrix::Matrix(0, 0, 2 * p + 1, sparse = TRUE)
  }

  A_det <- if (length(det_rows) > 0) {
    Matrix::Matrix(cbind(Bscaled_t[det_rows, , drop = FALSE],
                         -Bscaled_t[det_rows, , drop = FALSE], 0),
                   sparse = TRUE)
  } else {
    Matrix::Matrix(0, 0, 2 * p + 1, sparse = TRUE)
  }

  A_norm <- Matrix::Matrix(matrix(c(rep(1, 2 * p), 0), 1), sparse = TRUE)

  model <- list(
    A          = rbind(A_rnd, A_det, A_norm),
    rhs        = c(rep(0, length(rnd_rows)), rep(eps, length(det_rows)), 1),
    sense      = c(rep(">=", length(rnd_rows) + length(det_rows)), "="),
    obj        = c(rep(0, 2 * p), 1),
    lb         = c(rep(0, 2 * p), -Inf),
    modelsense = "max"
  )

  if (!is.null(warm)) {
    if (!is.null(warm$vbasis) && length(warm$vbasis) == 2 * p + 1)
      model$vbasis <- warm$vbasis
    if (!is.null(warm$cbasis) && length(warm$cbasis) == nrow(model$A))
      model$cbasis <- warm$cbasis
  }

  res <- gurobi::gurobi(model, params = params)
  if (!isTRUE(res$status %in% c("OPTIMAL", "SUBOPTIMAL")))
    return(rep(NA_real_, p))

  y <- res$x[1:p] - res$x[(p + 1):(2 * p)]
  if (return_basis) list(y = y, vbasis = res$vbasis, cbasis = res$cbasis)
  else y
}

# Screening method LP (Eq. 20 with J* = {d1+1})
compute_y_star2 <- function(B, M0, n, c_n,
                            sigma = 1, eps = 1e-8,
                            warm = NULL, params = gu_params,
                            return_basis = FALSE) {
  J <- ncol(B);  p <- nrow(B)
  if (J < 1L) stop("B must have at least one column")

  s <- if (length(sigma) == 1L) rep(sigma + eps, J) else (sigma + eps)
  Btilde <- sqrt(n) * (t(B) %*% M0)

  if (J > 1L) {
    A_rnd <- Matrix::Matrix(
      cbind(Btilde[1:(J - 1), , drop = FALSE],
            -Btilde[1:(J - 1), , drop = FALSE]),
      sparse = TRUE)
    rhs_rnd   <- c_n * s[1:(J - 1)]
    sense_rnd <- rep(">=", J - 1L)
  } else {
    A_rnd <- Matrix::Matrix(0, 0, 2 * p, sparse = TRUE)
    rhs_rnd <- numeric(0); sense_rnd <- character(0)
  }

  A_norm <- Matrix::Matrix(matrix(1, 1, 2 * p), sparse = TRUE)
  obj    <- c(Btilde[J, ], -Btilde[J, ])

  model <- list(
    A = rbind(A_rnd, A_norm), rhs = c(rhs_rnd, 1),
    sense = c(sense_rnd, "="), obj = obj,
    lb = rep(0, 2 * p), modelsense = "max"
  )

  if (!is.null(warm)) {
    model$vbasis <- warm$vbasis
    model$cbasis <- warm$cbasis
  }

  res <- gurobi::gurobi(model, params = params)
  if (!isTRUE(res$status %in% c("OPTIMAL", "SUBOPTIMAL")))
    return(rep(NA_real_, p))

  y <- res$x[1:p] - res$x[(p + 1):(2 * p)]
  if (return_basis) list(y = y, vbasis = res$vbasis, cbasis = res$cbasis)
  else y
}

# Two-stage direction selection (Eqs. 20-21)
y_star_twostage <- function(data, B, A0, M0, n,
                            det_rows = NULL, solver = 1,
                            sigma_fn, params = gu_params) {
  p  <- nrow(B)
  d1 <- ncol(B) - 1

  if (solver == 1) {
    s1    <- compute_y_star(B, M0, n, sigma = 1, det_rows = det_rows,
                            warm = NULL, params = params, return_basis = TRUE)
    y_pre <- s1$y
    if (bad_y(y_pre, p)) return(rep(NA_real_, p))

    denom <- sigma_fn(data, M0, B, A0, y_pre)
    compute_y_star(B, M0, n, sigma = denom, det_rows = det_rows,
                   warm = s1, params = params, return_basis = FALSE)
  } else {
    s1    <- compute_y_star2(B, M0, n, c_n = 0, sigma = 1,
                             warm = NULL, params = params, return_basis = TRUE)
    y_pre <- s1$y
    if (bad_y(y_pre, p)) return(rep(NA_real_, p))

    denom <- sigma_fn(data, M0, B, A0, y_pre)
    c_n   <- compute_c_n(n, p, d1)

    compute_y_star2(B, M0, n, c_n = c_n, sigma = denom,
                    warm = s1, params = params, return_basis = FALSE)
  }
}

# ============================================================================
# SECTION 5: TEST STATISTICS
# ============================================================================

# Remark 4.1: a/0 = -Inf if a<0, 0/0 = 0, a/0 = +Inf if a>0
safe_ratio <- function(num, denom, tol = 1e-12) {
  out <- numeric(length(num))
  for (i in seq_along(num)) {
    if (abs(denom[i]) > tol) {
      out[i] <- num[i] / denom[i]
    } else if (abs(num[i]) <= tol) {
      out[i] <- 0
    } else if (num[i] > 0) {
      out[i] <- Inf
    } else {
      out[i] <- -Inf
    }
  }
  out
}

T_split_css <- function(data, prop, theta0, solver = 1, seed = NULL) {
  sp  <- split_rows(data, prop = prop, seed = seed)
  n_1 <- nrow(sp$sub_1);  n_2 <- nrow(sp$sub_2)

  AB1 <- construct_AB_css(sp$sub_1, theta0)
  M01 <- proj_M0(AB1$A0)

  y_star <- y_star_twostage(sp$sub_1, AB1$B, AB1$A0, M01, n_1,
                            solver = solver, sigma_fn = sigma_css_fn())
  if (bad_y(y_star, nrow(AB1$B))) return(-Inf)

  AB2 <- construct_AB_css(sp$sub_2, theta0)
  M02 <- proj_M0(AB2$A0)

  num   <- as.numeric(sqrt(n_2) * t(AB2$B) %*% M02 %*% y_star)
  denom <- compute_sigma_css(sp$sub_2, M02, AB2$A0, AB2$B, y_star)
  Tvec  <- safe_ratio(num, denom)

  if (solver == 1) min(Tvec)
  else             Tvec[length(Tvec)]
}

T_split_mst <- function(data, prop, theta0, solver = 1, seed = NULL) {
  sp  <- split_rows(data, prop = prop, seed = seed)
  n_1 <- nrow(sp$sub_1);  n_2 <- nrow(sp$sub_2)

  AB1 <- construct_AB_mst(sp$sub_1, theta0)
  M01 <- diag(nrow(AB1$B))

  y_star <- y_star_twostage(sp$sub_1, AB1$B, AB1$A0, M01, n_1,
                            det_rows = c(4, 5), solver = solver,
                            sigma_fn = sigma_mst_fn())
  if (bad_y(y_star, nrow(AB1$B))) return(NA_real_)

  AB2 <- construct_AB_mst(sp$sub_2, theta0)
  M02 <- diag(nrow(AB2$B))

  num   <- as.numeric(sqrt(n_2) * t(AB2$B) %*% M02 %*% y_star)
  denom <- compute_sigma_mst(sp$sub_2, AB2$B, y_star)
  Tvec  <- safe_ratio(num, denom)

  if (solver == 1) {
    keep <- setdiff(seq_along(Tvec), c(4, 5))
    min(Tvec[keep])
  } else {
    Tvec[length(Tvec)]
  }
}

T_split_npiv <- function(data, prop, L_c, solver = 1, seed = NULL) {
  sp  <- split_rows(data, prop = prop, seed = seed)
  n_1 <- nrow(sp$sub_1);  n_2 <- nrow(sp$sub_2)

  S <- gen_S(6)

  AB1 <- construct_AB_npiv(sp$sub_1, L_c)
  M01 <- proj_M0(AB1$A0)

  y_star <- y_star_twostage(sp$sub_1, AB1$B, AB1$A0, M01, n_1,
                            solver = solver,
                            sigma_fn = sigma_npiv_fn(S, L_c))
  if (bad_y(y_star, nrow(AB1$B))) return(-Inf)

  AB2 <- construct_AB_npiv(sp$sub_2, L_c)
  M02 <- proj_M0(AB2$A0)

  num   <- as.numeric(sqrt(n_2) * t(AB2$B) %*% M02 %*% y_star)
  denom <- compute_sigma_npiv(sp$sub_2, M02, AB2$A0, AB2$B, y_star, S, L_c)
  Tvec  <- safe_ratio(num, denom)

  if (solver == 1) min(Tvec)
  else             Tvec[length(Tvec)]
}

# ============================================================================
# SECTION 6: UTILITIES
# ============================================================================

split_rows <- function(df, prop = 0.5, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  idx <- sample.int(nrow(df), floor(prop * nrow(df)))
  list(sub_1 = df[idx, , drop = FALSE],
       sub_2 = df[-idx, , drop = FALSE])
}

proj_M0 <- function(A0) {
  diag(nrow(A0)) - A0 %*% solve(crossprod(A0)) %*% t(A0)
}

bad_y <- function(y, p) {
  !is.numeric(y) || length(y) != p || any(!is.finite(y))
}
