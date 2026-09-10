simulate_DGP2_Alt_single  <- function(n, seed = NULL,
                                       sigmaU = 0.5, rho    = 0.6,
                                       target_prevD = 0.4, target_RD_sens = 0.15,
                                       target_prevY  =  0.5 , target_RD_sensY = 0.1 ,
                                       Delta_ind = 0
                                       
) {
  if (!is.null(seed)) set.seed(seed)
  
  ID <- seq_len(n)
  
  X1 <- rbinom(n, 1, 0.4); X2 <- rbinom(n, 1, 0.5); X3 <- rbinom(n, 1, 0.6)
  X4 <- rnorm(n); X5 <- rnorm(n)
  X  <- cbind(X1, X2, X3, X4, X5)
  
  Trt <- rbinom(n, 1, 0.5)
  
  # baseline main effects (keep yours)
  mD  <- c( 0.35, -0.40, 0.05, 0.20, -0.21)
  mY  <- c( 0.40, -0.38, 0.03, 0.19, -0.22)
  
  # shared residual
  U <- if (sigmaU > 0) rnorm(n, 0, sigmaU) else rep(0, n)
  
  # ---- define the *single* interaction feature g (0/1) ----
  g <- as.integer(X3 == 1)        # ~60% sensitive
  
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
  
  # for a given delta, calibrate tauD to hit target prevalence
  tauD_given_delta <- function(delta) {
    f_tau <- function(tau) {
      etaD <- tau + drop(X %*% mD) - Trt * (delta * g) + U
      mean(plogis(etaD)) - target_prevD
    }
    safe_uniroot(f_tau, lower = -12, upper = 6)
  }
  
  # objective for delta: mean RD among sensitive equals target_RD_sens
  f_delta <- function(delta) {
    tauD <- tauD_given_delta(delta)         # using the SAME etaD form inside tau-calibration
    base <- tauD + drop(X %*% mD) + U       # Trt=0 linear predictor
    
    # sensitive-group risk REDUCTION (positive)
    red_s <- mean(plogis(base[g==1]) - plogis(base[g==1] - delta))
    
    red_s - target_RD_sens  # target_reduction = 0.15
  }
  
  # solve for delta (treatment effect on logit scale for sensitive)
  delta_hat <- safe_uniroot(f_delta, lower = 0, upper = 10)
  
  # final tauD with that delta
  tauD <- tauD_given_delta(delta_hat)
  
  # generate HIV outcome D
  etaD <- tauD + drop(X %*% mD) - Trt * (delta_hat * g) + U
  pD   <- plogis(etaD)
  D    <- rbinom(n, 1, pD)
  
  # risk difference definition (potential outcomes, by construction)
  base <- tauD + drop(X %*% mD) + U
  pD1  <- plogis(base - delta_hat * g)
  pD0  <- plogis(base)
  RD   <- abs(pD1 - pD0)  # =0 if g=0
  
  # ---- secondary outcome Y (unchanged treatment effect structure here) ----
  # If you ALSO want "only one interaction" for Y, tell me and we can mirror the same delta*g form.
  
  tauY_given_delta <- function(deltaY) {
    f_tau <- function(tau) {
      etaY <- tau + drop(X %*% mY) + Trt * (deltaY * g) + rho * U
      mean(plogis(etaY)) - target_prevY
    }
    safe_uniroot(f_tau, lower = -12, upper = 6)
  }
  
  # solve deltaY so mean RD among sensitive equals target_RD_sensY
  f_deltaY <- function(deltaY) {
    tauY <- tauY_given_delta(deltaY)
    baseY <- tauY + drop(X %*% mY) + rho * U   # Trt=0
    RD_sY <- mean(plogis(baseY[g == 1] + deltaY) - plogis(baseY[g == 1]))
    RD_sY - target_RD_sensY
  }
  
  deltaY_hat <- safe_uniroot(f_deltaY, lower = 0, upper = 10)
  tauY <- tauY_given_delta(deltaY_hat)
  
  etaY <- tauY + drop(X %*% mY) + Trt * (deltaY_hat * g) + rho * U
  pY   <- plogis(etaY)
  Y    <- rbinom(n, 1, pY)
  
  # "sensitive" bookkeeping to match your convention
  S_true  <- as.integer(g == 1)          # 1 = sensitive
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
  simulate_DGP2_Alt_single(
    n = n,
    seed = seed,
    sigmaU = 0.5, rho    = 0.7,
    target_prevD = 0.4, target_RD_sens = 0.15,
    target_prevY  =  0.5 , target_RD_sensY = 0.1 ,
    Delta_ind = 0
  )
}

# check

dat_NAN <- simulate_current(n = 1e6, seed = 2002)



mean(dat_NAN$S) 
with(dat_NAN, tapply(D, list(pair_id, Trt), mean))
with(dat_NAN, tapply(Y, list(pair_id, Trt), mean))
ATE_true <- ifelse(sum(dat_NAN$S == 1)==0, 0 , mean(dat_NAN$ate_true[dat_NAN$S == 1]))

