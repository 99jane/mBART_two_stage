simulate_hiv_trial<- function(
    n = 800,
    seed = 1,
    
    # Baseline covariate prevalences.
    # Replace these with exact Phambili summary values if you have them.
    p_male = 0.55,
    p_ad5_pos = 0.80,
    p_hsv2 = 0.30,
    p_circ_given_male = 0.30,
    
    # Age range motivated by Phambili: 18--35
    age_min = 18,
    age_max = 35,
    
    # Marginal anchors from Phambili report
    # Infection: placebo 28/401, vaccine 34/400
    pD0_marg = 28 / 401,
    pD1_marg = 34 / 400,
    
    # Clade-B ELISpot response: placebo 4/93, vaccine 83/93
    pY0_marg = 4/ 93,
    pY1_marg = 83 / 93,
    
    # Vaccine-arm T-cell response probability within the harmful subgroup.
    # Strong harm fixes the outside-H response at 0.91 by default.
    # Supplying pY1_marg explicitly requests marginal calibration instead.
    pY1_harm = 0.78,
    
    # Moderate dependence keeps Y informative for mBART while avoiding
    # near-empty joint outcome cells in the multinomial model.
    rho = 0.40,
    null = FALSE,
    scenario = c("calibrated", "strong")
) {
  scenario <- match.arg(scenario)
  if (!is.null(seed)) set.seed(seed)
  
  ID <- seq_len(n)
  
  # -----------------------------
  # Baseline covariates
  # -----------------------------
  male <- rbinom(n, 1, p_male)
  
  age <- runif(n, min = age_min, max = age_max)
  
  ad5_pos <- rbinom(n, 1, p_ad5_pos)
  
  hsv2 <- rbinom(n, 1, p_hsv2)
  
  # Circumcision only meaningful among males
  circumcised <- ifelse(
    male == 1,
    rbinom(n, 1, p_circ_given_male),
    0
  )
  
  # Treatment: 1:1 randomization
  Trt <- rbinom(n, 1, 0.5)
  
  # -----------------------------
  # True two-leaf tree. Leaf 2 is the harmful subgroup
  # H = {uncircumcised men who are Ad5 seropositive at baseline}.
  # -----------------------------
  H_region <- as.integer(male == 1 & ad5_pos  == 1 & circumcised == 0)
  
  pi_harm <- p_male * p_ad5_pos * (1 - p_circ_given_male)
  
  pi_harm_realized <- mean(H_region)
  
  pair_id <- ifelse(H_region == 1, 2L, 1L)
  L <- 2L
  
  
  if (pi_harm <= 0 || pi_harm >= 1) {
    stop("Harmful subgroup prevalence is 0 or 1. Check p_male, p_ad5_pos, and p_circ_given_male.")
  }
  
  # -----------------------------
  # Null setting
  # -----------------------------
  if (isTRUE(null)) {
    pD1_marg <- pD0_marg
    pY1_marg <- pY0_marg
  }
  
  # -----------------------------
  # Leaf-specific probabilities
  # -----------------------------
  
  # Control arm: same baseline risk in both leaves
  pD0 <- rep(pD0_marg, L)
  pY0 <- rep(pY0_marg, L)
  
  if (isTRUE(null)) {
    pD1 <- pD0
    pY1 <- pY0
    H_true <- rep(0L, n)
  } else {
    # Both scenarios impose zero HIV treatment effect outside H.
    pD1_nonharm <- pD0_marg
    if (scenario == "strong") {
      # Fix the absolute risk increase in H and derive the vaccine-arm marginal.
      pD1_harm <- pD0_marg + 0.09
      pD1_marg <- (1 - pi_harm) * pD1_nonharm + pi_harm * pD1_harm
    } else {
      # Match the trial-informed vaccine-arm marginal risk.
      pD1_harm <- (pD1_marg - (1 - pi_harm) * pD1_nonharm) / pi_harm
    }
    pD1 <- c(pD1_nonharm, pD1_harm)
    
    if (scenario == "strong" && missing(pY1_marg)) {
      # With 30.8% in H and 78% response in H, the marginal is 86.996%.
      pY1_nonharm <- 0.91
      pY1_marg <- (1 - pi_harm) * pY1_nonharm + pi_harm * pY1_harm
    } else {
      # Match the calibrated target or an explicitly supplied marginal.
      pY1_nonharm <- (pY1_marg - pi_harm * pY1_harm) / (1 - pi_harm)
    }
    pY1 <- c(pY1_nonharm, pY1_harm)
    H_true <- H_region
  }
  
  # Safety check
  probs <- c(pD0, pD1, pY0, pY1)
  
  if (any(probs < 0 | probs > 1)) {
    stop(
      paste0(
        "Some leaf-specific probabilities are outside [0,1]. ",
        "Check the marginal anchors, pY1_harm, and subgroup prevalence."
      )
    )
  }
  
  
  muD <- ifelse(Trt == 0, pD0[pair_id], pD1[pair_id])
  muY <- ifelse(Trt == 0, pY0[pair_id], pY1[pair_id])
  
  # -----------------------------
  # Correlated binary outcomes
  # -----------------------------
  if (abs(rho) > 0) {
    k1 <- rnorm(n)
    k2 <- rho * k1 + sqrt(1 - rho^2) * rnorm(n)
    
    D <- as.integer(pnorm(k1) < muD)
    Y <- as.integer(pnorm(k2) < muY)
  } else {
    D <- rbinom(n, 1, muD)
    Y <- rbinom(n, 1, muY)
  }
  # Primary-endpoint effect on the favourable-outcome scale:
  # Pr(D=0 | Trt=1) - Pr(D=0 | Trt=0) = pD0 - pD1.
  ite_true <- pD0[pair_id] - pD1[pair_id]
  S_true <- rep(0L, n)
  
  out <- data.frame( ID, X1 = male, X2 = age, X3=ad5_pos, X4=hsv2, X5=circumcised,
                     male = male, age = age, ad5_pos = ad5_pos, hsv2 = hsv2, circumcised = circumcised, Trt = Trt, 
                     pair_id = pair_id, pD = muD, pY = muY, D = D, Y = Y,
                     S = S_true, H = H_true, ate_true = ite_true) %>%
    dplyr::mutate(
      J = dplyr::case_when(
        D == 0 & Y == 1 ~ 1L,  # no HIV + T-cell response
        D == 0 & Y == 0 ~ 2L,  # no HIV + no T-cell response
        D == 1 & Y == 1 ~ 3L,  # HIV + T-cell response
        D == 1 & Y == 0 ~ 4L,  # HIV + no T-cell response
        TRUE ~ NA_integer_
      )
    )
  
  attr(out, "design") <- list(
    pi_harm = pi_harm,
    pi_harm_realized = pi_harm_realized,
    harmful_leaf = "male == 1 & ad5_pos == 1 & circumcised == 0",
    pD0 = pD0,
    pD1 = pD1,
    pY0 = pY0,
    pY1 = pY1,
    pD0_marg = pD0_marg,
    pD1_marg = pD1_marg,
    pY0_marg = pY0_marg,
    pY1_marg = pY1_marg,
    ATE_H = pD0[2L] - pD1[2L],
    ATE_Hc = pD0[1L] - pD1[1L],
    scenario = if (isTRUE(null)) "null" else scenario
  )
  
  return(out)
}



# Trial scripts default to strong harm. "calibrated" matches 34/400 and 83/93.
simulate_current <- function(n, seed, scenario = "strong") {
  simulate_hiv_trial(
    n = n,
    seed = seed,
    
    # Baseline covariate prevalences.
    # Replace these with exact Phambili summary values if you have them.
    p_male = 0.55,
    p_ad5_pos = 0.80,
    p_hsv2 = 0.30,
    p_circ_given_male = 0.30,
    
    # Age range motivated by Phambili: 18--35
    age_min = 18,
    age_max = 35,
    
    # Marginal anchors from Phambili report
    # Infection: placebo 28/401, vaccine 34/400
    pD0_marg = 28 / 401,
    pD1_marg = 34 / 400,
    
    # Omit pY1_marg to use the scenario-specific T-cell response settings.
    pY0_marg = 4 / 93,
    pY1_harm = 0.78,
    
    # Moderate dependence keeps Y informative for mBART while avoiding
    # near-empty joint outcome cells in the multinomial model.
    rho = 0.40,
    null = FALSE,
    scenario = scenario
  ) 
}

N_total <- 5000
N_stage1 <- N_total*0.4      # 40%
m_enroll1 <- N_total*0.2     # 60%
m_enroll2 <- N_total*0.4      # 100%

n_min <- N_stage1 * 0.1   # 180
n_external <- 5000


Delta_ind <- Delta_trial <- 0


dat_NAN <- simulate_current(n = 1e6, seed = 2002)
