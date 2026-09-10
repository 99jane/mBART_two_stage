simulate_DGP3_Null_single <- function(
    n,
    seed = NULL,
    sigma_b = 0.8,
    target_prevD = 0.4,
    target_prevY = 0.5,
    aD = -0.2,
    aY = -0.25,
    mu_q = 1,
    pi_sense = 0.6,
    lambda_q = 0.5,
    c0 = 0.5
) {
  n <- as.integer(n)
  set.seed(seed)
  
  ID <- seq_len(n)
  
  # X1--X3 are observed noise covariates and have no effect on D or Y.
  X1 <- rbinom(n, 1, 0.4); X2 <- rbinom(n, 1, 0.5); X3 <- rbinom(n, 1, 0.6)
  X4 <- rnorm(n); X5 <- rnorm(n)
  Trt <- rbinom(n, 1, 0.5)
  
  # The same b enters both endpoint predictors, as specified in Scenario 3.
  b <- if (sigma_b > 0) rnorm(n, mean = 0, sd = sigma_b) else rep(0, n)
  
  sigmoid <- function(x) stats::plogis(x)
  radial_basis <- function(x, mu, lambda) {
    exp(-((x - mu)^2) / (2 * lambda^2))
  }
  
  # Only X5 contributes to nonlinear baseline risk.
  fD <- aD * sigmoid(X5)
  fY <- aY * sigmoid(X5)
  
  # Fixed region from the alternative DGP: P(X4 > Phi^-1(0.40)) = 0.60.
  subgroup_cutoff <- stats::qnorm(1-pi_sense)
  structural_region <- as.integer(X4 > subgroup_cutoff)
  qX4 <- c0 + radial_basis(X4, mu = mu_q, lambda = lambda_q)
  
  # Global null: neither endpoint has a treatment effect.
  theta_D <- 0
  theta_Y <- 0
  hD <- theta_D * qX4 * structural_region
  hY <- theta_Y * qX4 * structural_region
  
  safe_uniroot <- function(fn, lower = -12, upper = 12,
                           widen = 2, max_widen = 6L) {
    f_lower <- fn(lower)
    f_upper <- fn(upper)
    n_widen <- 0L
    
    while (sign(f_lower) == sign(f_upper) && n_widen < max_widen) {
      lower <- lower - widen
      upper <- upper + widen
      f_lower <- fn(lower)
      f_upper <- fn(upper)
      n_widen <- n_widen + 1L
    }
    
    if (!is.finite(f_lower) || !is.finite(f_upper) ||
        sign(f_lower) == sign(f_upper)) {
      stop("Failed to bracket the calibration root")
    }
    stats::uniroot(
      fn,
      interval = c(lower, upper),
      tol = 1e-12
    )$root
  }
  
  # Under the null, baseline and treatment-marginal event rates coincide.
  tauD <- safe_uniroot(function(tau) {
    mean(stats::plogis(tau + fD + b)) - target_prevD
  })
  tauY <- safe_uniroot(function(tau) {
    mean(stats::plogis(tau + fY + b)) - target_prevY
  })
  
  baseD <- tauD + fD + b
  baseY <- tauY + fY + b
  
  # D = 1 is unfavorable, whereas Y = 1 is favorable.
  pD0 <- stats::plogis(baseD)
  pD1 <- stats::plogis(baseD - hD)
  pY0 <- stats::plogis(baseY)
  pY1 <- stats::plogis(baseY + hY)
  
  pD <- ifelse(Trt == 1, pD1, pD0)
  pY <- ifelse(Trt == 1, pY1, pY0)
  D <- rbinom(n, 1, pD)
  Y <- rbinom(n, 1, pY)
  
  # Benefit-oriented individual effects; both are exactly zero under the null.
  RD <- pD0 - pD1
  RY <- pY1 - pY0
  
  S_true <- rep(0L, n)
  H_true <- rep(0L, n)
  pair_id <- rep(1L, n)
  group_true <- factor(
    rep("neutral", n),
    levels = c("harm", "neutral", "benefit")
  )
  
  out <- data.frame(
    ID,
    X1, X2, X3, X4, X5,
    Trt,
    D, Y,
    S = S_true,
    H = H_true,
    pair_id,
    group_true,
    RD,
    RY,
    pD,
    pY,
    pHIV = pD,
    pTcell = pY,
    delta_true = rep(0, n),
    ate_true = RD,
    tauD = rep(tauD, n),
    tauY = rep(tauY, n)
  )
  
  out$J <- ifelse(
    out$D == 0 & out$Y == 1, 1L,
    ifelse(
      out$D == 0 & out$Y == 0, 2L,
      ifelse(out$D == 1 & out$Y == 1, 3L, 4L)
    )
  )
  
  attr(out, "design") <- list(
    scenario = "DGP3_null",
    noise_covariates = c("X1", "X2", "X3"),
    prognostic_covariate = "X5",
    treatment_effect_covariate = "X4",
    subgroup_cutoff = subgroup_cutoff,
    structural_region_prevalence = mean(structural_region),
    theta_D = theta_D,
    theta_Y = theta_Y,
    mu_q = mu_q,
    lambda_q = lambda_q,
    c0 = c0,
    sigma_b = sigma_b,
    target_prevD = target_prevD,
    target_prevY = target_prevY,
    model_prevD = mean(pD),
    model_prevY = mean(pY)
  )
  
  out
}


simulate_current <- function(n, seed) {
  simulate_DGP3_Null_single(
    n = n,
    seed = seed
  )
}

#dat_NAN <- simulate_current(n = 1e6, seed = 2002)
#
#mean(dat_NAN$S) 
#with(dat_NAN, tapply(D, list(pair_id, Trt), mean))
#with(dat_NAN, tapply(Y, list(pair_id, Trt), mean))
#ATE_true <- ifelse(sum(dat_NAN$S == 1)==0, 0 , mean(dat_NAN$ate_true[dat_NAN$S == 1]))

