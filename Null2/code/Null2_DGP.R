simulate_DGP2_Null_single <- function(n, seed = NULL,
                                      target_prevD = 0.4,
                                      target_prevY = 0.5) {
  
  if (!is.null(seed)) set.seed(seed)
  
  ID <- seq_len(n)
  
  X1 <- rbinom(n, 1, 0.4); X2 <- rbinom(n, 1, 0.5); X3 <- rbinom(n, 1, 0.6)
  X4 <- rnorm(n);          X5 <- rnorm(n)
  X  <- cbind(X1, X2, X3, X4, X5)
  
  Trt <- rbinom(n, 1, 0.5)  # keep it for downstream pipeline, but it won't affect D/Y
  
  # baseline main effects (keep yours)
  mD <- c( 0.35, -0.40, 0.05, 0.20, -0.21)
  mY <- c( 0.40, -0.38, 0.03, 0.19, -0.22)
  
  # ---- NULL: no sensitive subgroup and no treatment effect ----
  g <- rep(0L, n)          # no sensitive indicator under null
  delta_hat  <- 0          # D treatment effect
  deltaY_hat <- 0          # Y treatment effect
  
  # helper: safe uniroot with widening interval if needed
  safe_uniroot <- function(fn, lower, upper, widen = 2, max_widen = 6) {
    fL <- fn(lower); fU <- fn(upper)
    k <- 0
    while (sign(fL) == sign(fU) && k < max_widen) {
      lower <- lower - widen
      upper <- upper + widen
      fL <- fn(lower); fU <- fn(upper)
      k <- k + 1
    }
    if (sign(fL) == sign(fU)) stop("Failed to bracket root; try different intervals.")
    uniroot(fn, interval = c(lower, upper))$root
  }
  
  # ---- calibrate tauD to hit target prevalence (Trt term is 0 anyway) ----
  f_tauD <- function(tau) {
    etaD <- tau + drop(X %*% mD)
    mean(plogis(etaD)) - target_prevD
  }
  tauD <- safe_uniroot(f_tauD, lower = -12, upper = 6)
  
  # generate D
  etaD <- tauD + drop(X %*% mD)
  pD   <- plogis(etaD)
  D    <- rbinom(n, 1, pD)
  
  # potential outcomes + RD (all zero under null)
  baseD <- tauD + drop(X %*% mD)
  pD1   <- plogis(baseD + delta_hat * g)  # == pD0
  pD0   <- plogis(baseD)
  RD    <- pD1 - pD0                      # identically 0
  
  # ---- calibrate tauY to hit target prevalence ----
  f_tauY <- function(tau) {
    etaY <- tau + drop(X %*% mY)
    mean(plogis(etaY)) - target_prevY
  }
  tauY <- safe_uniroot(f_tauY, lower = -12, upper = 6)
  
  # generate Y
  etaY <- tauY + drop(X %*% mY)
  pY   <- plogis(etaY)
  Y    <- rbinom(n, 1, pY)
  
  baseY <- tauY + drop(X %*% mY)
  pY1   <- plogis(baseY + deltaY_hat * g)  # == pD0
  pY0   <- plogis(baseY)
  RY    <- pY1 - pY0                      # identically 0
  
  # bookkeeping: no sensitive subgroup under null
  S_true  <- rep(0L, n)
  H_true  <- rep(0L, n)
  pair_id <- rep(1L, n)
  
  data.frame(
    ID, X1, X2, X3, X4, X5, Trt, D, Y,
    S = S_true, H = H_true, pair_id,
    RD = RD,
    pHIV = pD, pTcell = pY,
    delta_true = delta_hat, tauD = tauD, tauY = tauY
  ) %>%
    dplyr::mutate(J = dplyr::case_when(
      D == 0 & Y == 1 ~ 1L,
      D == 0 & Y == 0 ~ 2L,
      D == 1 & Y == 1 ~ 3L,
      D == 1 & Y == 0 ~ 4L,
      TRUE ~ NA_integer_
    ))%>% 
    mutate(ate_true = 0)
}


simulate_current <- function(n, seed) {
  simulate_DGP2_Null_single(
    n = n,
    seed = seed
  )
}
