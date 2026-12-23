# Small-subgroup null version of Scenario 3: nonlinear X5 prognostic effects and a
# smooth, non-monotone X4 treatment-effect signal within a fixed subgroup.

simulate_DGP3_SSNull_single <- function(
    n,
    seed = NULL,
    sigma_b = 0.8,
    target_prevD = 0.4,
    target_prevY = 0.5,
    aD = -0.2,
    aY = -0.25,
    mu_q = qnorm(0.975),  # median of X4 conditional on X4 > qnorm(0.95)
    pi_sense = 0.05,
    lambda_q = 0.5,
    c0 = 0.5,
    # Calibrated once on n = 1e6, seed = 2002. See calibrate.R.
    theta_D = 0.589693719500,
    theta_Y = 0.727283582952
) {
  n <- as.integer(n)
  if (length(n) != 1L || is.na(n) || n <= 0L) {
    stop("n must be one positive integer")
  }
  if (!is.null(seed)) {
    set.seed(seed)
  }

  scalar_parameters <- c(
    sigma_b = sigma_b,
    target_prevD = target_prevD,
    target_prevY = target_prevY,
    aD = aD,
    aY = aY,
    mu_q = mu_q,
    pi_sense = pi_sense,
    lambda_q = lambda_q,
    c0 = c0,
    theta_D = theta_D,
    theta_Y = theta_Y
  )
  if (length(scalar_parameters) != 11L || anyNA(scalar_parameters) ||
      any(!is.finite(scalar_parameters))) {
    stop("All DGP parameters must be finite non-missing scalars")
  }
  if (sigma_b < 0) {
    stop("sigma_b must be non-negative")
  }
  if (target_prevD <= 0 || target_prevD >= 1 ||
      target_prevY <= 0 || target_prevY >= 1) {
    stop("Target prevalences must lie strictly between 0 and 1")
  }
  if (pi_sense <= 0 || pi_sense >= 1) {
    stop("pi_sense must lie strictly between 0 and 1")
  }
  if (lambda_q <= 0) {
    stop("lambda_q must be positive")
  }
  if (theta_D <= 0 || theta_Y <= 0) {
    stop("theta_D and theta_Y must be positive within the sensitive subgroup")
  }

  ID <- seq_len(n)

  # X1--X3 remain observed noise covariates and affect neither endpoint.
  X1 <- rbinom(n, 1, 0.4)
  X2 <- rbinom(n, 1, 0.5)
  X3 <- rbinom(n, 1, 0.6)
  X4 <- rnorm(n)
  X5 <- rnorm(n)
  Trt <- rbinom(n, 1, 0.5)

  # A common random intercept induces positive residual dependence.
  b <- if (sigma_b > 0) rnorm(n, mean = 0, sd = sigma_b) else rep(0, n)

  sigmoid <- function(x) stats::plogis(x)
  radial_basis <- function(x, mu, lambda) {
    exp(-((x - mu)^2) / (2 * lambda^2))
  }

  # Only X5 contributes to nonlinear baseline risk.
  fD <- aD * sigmoid(X5)
  fY <- aY * sigmoid(X5)

  # Fixed population boundary: Pr(X4 > cutoff) = pi_sense.
  subgroup_cutoff <- stats::qnorm(1 - pi_sense)
  structural_region <- as.integer(X4 > subgroup_cutoff)
  if (!any(structural_region == 1L)) {
    stop("No sensitive-subgroup observations were generated; increase n")
  }

  # The radial basis makes effect magnitude vary smoothly and non-monotonically
  # with X4 within the sensitive subgroup.
  qX4 <- c0 + radial_basis(X4, mu = mu_q, lambda = lambda_q)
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
      stop("Failed to bracket the baseline calibration root")
    }

    stats::uniroot(
      fn,
      interval = c(lower, upper),
      tol = 1e-12
    )$root
  }

  # Calibrate control-arm marginal event probabilities. Treatment effects are
  # added only after these common baseline intercepts have been determined.
  tauD <- safe_uniroot(function(tau) {
    mean(stats::plogis(tau + fD + b)) - target_prevD
  })
  tauY <- safe_uniroot(function(tau) {
    mean(stats::plogis(tau + fY + b)) - target_prevY
  })

  baseD <- tauD + fD + b
  baseY <- tauY + fY + b

  # D = 1 is unfavorable: treatment subtracts hD from its event log odds.
  # Y = 1 is favorable: treatment adds hY to its response log odds.
  pD0 <- stats::plogis(baseD)
  pD1 <- stats::plogis(baseD - hD)
  pY0 <- stats::plogis(baseY)
  pY1 <- stats::plogis(baseY + hY)

  pD <- ifelse(Trt == 1, pD1, pD0)
  pY <- ifelse(Trt == 1, pY1, pY0)
  D <- rbinom(n, 1, pD)
  Y <- rbinom(n, 1, pY)

  # Both individual effects use the clinical-benefit orientation.
  RD <- pD0 - pD1
  RY <- pY1 - pY0

  S_true <- as.integer(RD > 0)
  H_true <- as.integer(RD < 0)
  pair_id <- 1L + structural_region
  group_true <- factor(
    ifelse(H_true == 1L, "harm",
           ifelse(S_true == 1L, "benefit", "neutral")),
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
    delta_true = hD,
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

  sensitive_idx <- which(S_true == 1L)
  attr(out, "design") <- list(
    scenario = "SSNull3",
    noise_covariates = c("X1", "X2", "X3"),
    prognostic_covariate = "X5",
    treatment_effect_covariate = "X4",
    subgroup_cutoff = subgroup_cutoff,
    structural_region_prevalence = mean(structural_region),
    theta_D = theta_D,
    theta_Y = theta_Y,
    reference_target_ATE_D = 0.15,
    reference_target_ATE_Y = 0.20,
    achieved_ATE_D = mean(RD[sensitive_idx]),
    achieved_ATE_Y = mean(RY[sensitive_idx]),
    mu_q = mu_q,
    lambda_q = lambda_q,
    c0 = c0,
    sigma_b = sigma_b,
    target_prevD = target_prevD,
    target_prevY = target_prevY,
    model_prevD_control = mean(pD0),
    model_prevY_control = mean(pY0),
    model_prevD_treated = mean(pD1),
    model_prevY_treated = mean(pY1)
  )

  out
}


simulate_current <- function(n, seed) {
  simulate_DGP3_SSNull_single(
    n = n,
    seed = seed
  )
}
