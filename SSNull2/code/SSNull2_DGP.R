# SSNull2 retains the Alt2 covariate distribution and control logits.
simulate_DGP2_SSNull_single <- function(n, seed = NULL, Delta_ind = 0) {
  if (!is.null(seed)) set.seed(seed)

  ID <- seq_len(n)

  X1 <- rbinom(n, 1, 0.4); X2 <- rbinom(n, 1, 0.5); X3 <- rbinom(n, 1, 0.60)
  X4 <- rnorm(n); X5 <- rnorm(n)
  X  <- cbind(X1, X2, X3, X4, X5)

  Trt <- rbinom(n, 1, 0.5)

  # baseline main effects
  mD  <- c( 0.35, -0.40, 0.05, 0.20, -0.21)
  mY  <- c( 0.40, -0.38, 0.03, 0.19, -0.22)

  # The top 5% of X4 form the sensitive subgroup.
  cutoff_X4 <- qnorm(0.95)
  g <- as.integer(X4 > cutoff_X4)
  baseline_D <- drop(X %*% mD)
  baseline_Y <- drop(X %*% mY)

  tauD <- -0.21
  tauY <- -0.12
  # Fixed population calibration: E[plogis(base) - plogis(base - delta) | S] = 0.15.
  # Average over all covariates conditional on X4 > cutoff_X4.
  delta_hat <- 0.6249312342
  deltaY_hat <- 0.43

  base <- tauD + baseline_D
  pD0 <- plogis(base)
  pD1 <- plogis(base - delta_hat * g)
  RD <- pD0 - pD1
  pD <- ifelse(Trt == 1, pD1, pD0)
  pY <- plogis(tauY + baseline_Y + Trt * deltaY_hat * g)
  D <- rbinom(n, 1, pD)
  Y <- rbinom(n, 1, pY)

  S_true <- as.integer(RD > Delta_ind)
  H_true <- as.integer(RD < -Delta_ind)
  pair_id <- ifelse(g == 1, 2, 1)

  data.frame(
    ID,
    X1, X2, X3, X4, X5, Trt, D, Y,
    S = S_true, H = H_true, pair_id,
    ate_true = RD,
    pHIV = pD, pTcell = pY,
    delta_D = delta_hat, delta_Y = deltaY_hat , tauD = tauD, tauY=tauY
  )%>%  mutate(J = case_when(
    D == 0 & Y == 1 ~ 1L,  # Best : No HIV, T-cell response
    D == 0 & Y == 0 ~ 2L,  # (Unlikely:) No HIV, T-cell no response
    D == 1 & Y == 1 ~ 3L,
    D == 1 & Y == 0 ~ 4L,  # Worst : HIV, T-cell no response
    TRUE ~ NA_integer_
  ))
}

simulate_current <- function(n, seed) {
  simulate_DGP2_SSNull_single(n = n, seed = seed)
}
