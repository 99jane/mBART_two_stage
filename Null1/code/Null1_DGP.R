
simulate_DGP1_Alt_single <- function(
    n = 4500, seed = 1,
    n_bin = 3, n_cont = 2, 
    pi_sens = 0.6,
    pD0 = NULL,  pY0 = NULL, 
    Delta_ind = 0,
    rho = 0.6,
    sens_pairs = 2L,
    delta_D = 0.15,
    delta_Y = 0.2, eps_D = 0.0, eps_Y = 0.0,
    null =  FALSE
){
  ID <- seq(n)
  if (!is.null(seed)) set.seed(seed)
  
  # Covariates: 3 Bernoulli(0.5), 2 N(0,1)
  X1 <- rbinom(n, 1, 0.4); X2 <- rbinom(n, 1, 0.5); X3 <- rbinom(n, 1, 0.6)
  X4 <- rnorm(n); X5 <- rnorm(n)
  X  <- cbind(X1, X2, X3, X4, X5)
  
  # Treatment: Bernoulli(0.5)
  Trt <- rbinom(n, 1, 0.5)
  
  Xc <- cbind(X4,X5)
  colnames(Xc) <- paste0("x", 1:n_cont)
  Xb <- cbind(X1, X2, X3)
  #if (n_bin > 0) colnames(Xb) <- paste0("z", seq_len(n_bin))
  
  
  # ----- coefficients (from paper's binary outcomes) -----
  # split threshold -> prevalence of "right leaf" approx pi_sens
  c1 <- qnorm(1 - pi_sens)
  L1 <- (Xc[,1] <= c1)
  pair_id <- 1L + (!L1) * 1L
  L <- 2L
  
  # ---------- NULL OVERRIDE ----------
  if (isTRUE(null)) {
    delta_D <- 0; delta_Y <- 0; eps_D <- 0; eps_Y <- 0
  }
  # ----------------------------------
  
  if (is.null(pD0) || is.null(pY0)) {
    stop("pD0 and pY0 must both be supplied")
  }
  
  if (!is.null(pD0) || !is.null(pY0) ) {
    
    # baseline risks per leaf (pick anything reasonable)
    baseD <- rep(pD0, L)
    baseY <- rep(pY0, L)
    
    pD0 <- baseD
    pY0 <- baseY
    
    # start equal
    pD1 <- pD0
    pY1 <- pY0
    
    if (is.character(sens_pairs)) {
      map <- c("LL"=1L,"LR"=2L,"RL"=3L,"RR"=4L)
      sens_pairs <- unname(map[sens_pairs])
    }
    
    sens_idx <- sens_pairs
    nonsens_idx <- setdiff(seq_len(L), sens_idx)
    
    # ONLY changes if not null (since deltas set to 0 under null)
    pD1[sens_idx]    <- pmax(0.005, pD0[sens_idx] - delta_D)
    pD1[nonsens_idx] <- pmax(0.005, pD0[nonsens_idx] - eps_D)
    #pD1 <- pmin(0.15, pD1)
    
    pY1[sens_idx]    <- pmin(0.95, pY0[sens_idx] + delta_Y)
    pY1[nonsens_idx] <- pmin(0.95, pY0[nonsens_idx] + eps_Y)
    
  } else {
    stopifnot(length(pD0)==L, length(pD1)==L, length(pY0)==L, length(pY1)==L)
  }
  
  tauD <- pD0 - pD1
  tauY <- pY1 - pY0
  
  muD <- ifelse(Trt==0, pD0[pair_id], pD1[pair_id])
  muY <- ifelse(Trt==0, pY0[pair_id], pY1[pair_id])
  
  # correlated sampling
  if (abs(rho) > 0) {
    k1 <- rnorm(n); k2 <- rho*k1 + sqrt(1-rho^2)*rnorm(n)
    D <- as.integer(pnorm(k1) < muD)
    Y <- as.integer(pnorm(k2) < muY)
  } else {
    D <- rbinom(n, 1, muD)
    Y <- rbinom(n, 1, muY)
  }
  
  ITE_true <- tauD[pair_id]  # pD0 - pD1，正值代表 benefit
  
  S_true <- as.integer(ITE_true >  Delta_ind)
  H_true <- as.integer(ITE_true < -Delta_ind)
  
  group_true <- factor(
    ifelse(H_true == 1, "harm",
           ifelse(S_true == 1, "benefit", "neutral")),
    levels = c("harm", "neutral", "benefit")
  )
  
  out <- data.frame(ID, X, Trt=Trt, pair_id=pair_id, pD=muD, pY=muY, D=D, Y=Y, 
                    S=S_true ,H=H_true,  group_true, ate_true = ITE_true) %>% 
    mutate(J = case_when(
      D == 0 & Y == 1 ~ 1L,  # Best : No HIV, T-cell response
      D == 0 & Y == 0 ~ 2L,  # (Unlikely:) No HIV, T-cell no response
      D == 1 & Y == 1 ~ 3L,
      D == 1 & Y == 0 ~ 4L,  # Worst : HIV, T-cell no response
      TRUE ~ NA_integer_
    )) 
  
  attr(out, "design") <- list(
    thresholds = c(c1=c1),
    pD0=pD0, pD1=pD1, pY0=pY0, pY1=pY1,
    tauD=tauD, tauY=tauY,
    sens_pairs = sens_pairs
  )
  return(out)
}


simulate_current <- function(n, seed) {
  simulate_DGP1_Alt_single(
    n = n,
    seed = seed,
    pi_sens = 0.6,
    pD0 = 0.4,
    pY0 = 0.5,
    delta_D = 0.15,
    delta_Y = 0.20,
    Delta_ind = Delta_ind,
    sens_pairs = 2L,
    null =  TRUE
  )
}