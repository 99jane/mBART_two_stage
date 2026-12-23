make_test <- function(df) {
  df0 <- df; df0$Trt <- 0
  df1 <- df; df1$Trt <- 1
  rbind(df0, df1)
}

scale_train <- function(train_df, Xnames) {
  X <- scale(as.matrix(train_df[, Xnames, drop=FALSE]))
  list(X = X,
       center = attr(X, "scaled:center"),
       scale  = attr(X, "scaled:scale"))
}

scale_apply <- function(df, Xnames, scaler) {
  scale(as.matrix(df[, Xnames, drop=FALSE]),
        center = scaler$center, scale = scaler$scale)
}

phi_from_PTE <- function(PTE, Delta_ind = 0) colMeans(PTE > Delta_ind, na.rm = TRUE)

# PTE_mcmc is M x n (one column per candidate)
compute_phi_benefit <- function(PTE_mcmc, Delta_ind = 0) {
  # returns length n vector: phi_i^+ = P(ITE_i > Delta_ind | data)
  colMeans(PTE_mcmc > Delta_ind, na.rm = TRUE)
}

# PTE_mcmc is M x n (one column per candidate)
compute_phi_harm <- function(PTE_mcmc, Delta_ind = 0) {
  # returns length n vector: phi_i^- = P(ITE_i < Delta_ind | data)
  colMeans(PTE_mcmc < - Delta_ind, na.rm = TRUE)
}

pte_tauD_draws <- function(fit, X_test, test_Trt) {
  post <- rstan::extract(fit)
  M <- dim(post$beta)[1]
  N <- nrow(X_test)
  P <- ncol(X_test)
  
  # sanity: beta_star, sigma_beta are length P+1; z_beta is M x K x (P+1)
  stopifnot(length(post$beta_star[1, ]) == P + 1)
  stopifnot(length(post$sigma_beta[1, ]) == P + 1)
  
  logit_inv <- function(z) 1/(1+exp(-z))
  
  # helper: linear predictor for outcome k (k=1 is D in your convention)
  linpred_k <- function(s, k, tvec, Xmat) {
    tau_k <- post$tau[s, k]           # scalar
    m_k   <- post$m[s, k, ]           # length P
    
    # reconstruct beta_k (length P+1): [treatment main effect, interactions...]
    beta_k <- post$beta_star[s, ] + post$sigma_beta[s, ] * post$z_beta[s, k, ]
    b0_k   <- beta_k[1]
    b_k    <- beta_k[-1]              # length P
    
    as.vector(tau_k + Xmat %*% m_k + tvec * (b0_k + as.vector(Xmat %*% b_k)))
  }
  
  t1 <- rep(1L, N)
  t0 <- rep(0L, N)
  t_real <- as.integer(test_Trt)
  
  pD1 <- pD0 <- pD_real <- matrix(NA_real_, M, N)
  for (s in 1:M) {
    pD1[s, ]    <- logit_inv(linpred_k(s, 1, t1, X_test))
    pD0[s, ]    <- logit_inv(linpred_k(s, 1, t0, X_test))
    pD_real[s,] <- logit_inv(linpred_k(s, 1, t_real, X_test))
  }
  
  # PTE = P(D=0|T=1) - P(D=0|T=0) = pD0 - pD1
  list(PTE = pD0 - pD1, pD_real = pD_real)
}

# One subgroup ATE per posterior draw. An empty subgroup has no defined ATE.
subgroup_ate_draws <- function(PTE_mcmc, idx) {
  if (length(idx) == 0L) return(rep(NA_real_, nrow(PTE_mcmc)))
  rowMeans(PTE_mcmc[, idx, drop = FALSE], na.rm = TRUE)
}

posterior_prob_eff <- function(ATE_s_samples, Delta_trial = 0) {
  mean(ATE_s_samples > Delta_trial, na.rm = TRUE)
}

# compute ATESk posterior samples based on subgroup defined by pi^+ > eta
compute_ATESk_benefit <- function(PTE_mcmc, eta =eta, n_min = 40, Delta_ind = Delta_ind) {
  phi_benefit <- compute_phi_benefit(PTE_mcmc, Delta_ind = Delta_ind)
  idx_sens <- which(phi_benefit >= eta)
  nS_sens  <- length(idx_sens)
  ATE_sens <- rowMeans(PTE_mcmc[, idx_sens, drop = FALSE], na.rm = TRUE)
  Futil <-   mean(ATE_sens < Delta_trial, na.rm = TRUE)

  if (nS_sens < n_min | is.na (Futil)) 
    return(list(ATE_s = rep(NA_real_, nrow(PTE_mcmc)), idx = idx_sens, nS= nS_sens , Futil = TRUE, Futil_status = "Ful_sens"))
  
  if (Futil > 0.8) 
    return(list(ATE_s =  ATE_sens, idx = idx_sens, nS= nS_sens , Futil = TRUE, Futil_status = "Ful_treat"))
  
  list(ATE_s = ATE_sens, idx = idx_sens, nS = nS_sens, Futil = FALSE)
}

# compute ATESk posterior samples based on subgroup defined by pi^- > eta
compute_ATESk_harm <- function(PTE_mcmc, eta=eta, n_min_eligible = 40, Delta_ind = Delta_ind) {
  phi_harm <- compute_phi_harm(PTE_mcmc, Delta_ind = Delta_ind)
  idx_harm <- which(phi_harm  >= eta)
  nS_harm  <- length(idx_harm)
  if (ncol(PTE_mcmc) - nS_harm < n_min_eligible) {
    ATE_harm <- rowMeans(PTE_mcmc[, idx_harm, drop = FALSE], na.rm = TRUE)
    return(list(ATE_s = ATE_harm, idx = idx_harm , nS= nS_harm , Futil = TRUE, Futil_status = "Ful_ineligible"))
  }
  list(ATE_s = rep(NA_real_, nrow(PTE_mcmc)), idx = idx_harm , nS = nS_harm, Futil = FALSE)
}



# compute ATESk posterior samples based on subgroup defined by pi_i > eta
compute_ATESk_tree <- function(PTE_mcmc, phi_vec, eta, n_min = 50, period =0 ) {
  idx <- which(phi_vec >= eta)
  nS  <- length(idx)
  ATE_s_samples <- rowMeans(PTE_mcmc[, idx, drop = FALSE], na.rm = TRUE)
  Futil <-   mean(ATE_s_samples < Delta_trial, na.rm = TRUE) 
  if (length(idx) < n_min | Futil > 0.8 |is.na (Futil)) 
    return(list(ATE_s = rep(NA_real_, nrow(PTE_mcmc)), idx = idx, nS= nS, Futil = TRUE))
  list(ATE_s = ATE_s_samples, idx = idx, nS = nS, Futil = FALSE)
}

select_next_m_sensitive <- function(phi_vec, eta, m = 250, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  eligible <- which(phi_vec >= eta)
  
  if (length(eligible) >= m) {
    sel <- sample(eligible, m, replace = FALSE)
  } else {
    sel <- NA
  }
  sel
}

select_next_m_nonharm <- function(phi_harm, eta_harm, m = 250, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  
  eligible <- which(phi_harm < eta_harm)
  
  if (length(eligible) >= m) {
    sel <- sample(eligible, m, replace = FALSE)
  } else {
    sel <- NA
  }
  
  sel
}


compute_BART_Joint <- function(train, test, test_origin, seed = time) {
  set.seed(seed)
  pos <- match("Trt", names(test))
  vars <- grep("^X[0-9]+$", names(test), value = TRUE)
  
  post <- mbart( x.train = as.matrix(train[, c(vars,"Trt")]),
                 y.train = as.matrix(train[, c("J")]), 
                 x.test  = as.matrix(test[,  c(vars,"Trt")]),
                 printevery = 1000000,   # Set to a very large number instead of 0
                 ntree = 200L,numcut = 100L,
                 ndpost = 10000L,   nskip = 2000L,
                 k=2, power=2, base=0.95, sparse=FALSE, augment=FALSE, 
                 keepevery = 1L, mc.cores = 1L
  )
  
  n_test <- nrow(test)/2
  
  ################
  prob_array <- array(post$prob.test, dim = c(nrow(post$prob.test), 4, 2*n_test))  
  #for every posterior draw (dim 1) and every test point (dim 3), the probabilities over the 4 classes (dim 2) sum to 1.
  prob.test.mean <- apply(prob_array , c(3,2), mean)  #  2n_test*4
  prob_success <- prob_array[, 1, ] + prob_array[, 2, ]  # dim: M × 2n_test p(D=0)
  ### calculate average posterior prob that test patient belongs to class 1, 2, 3, or 4
  head(prob.test.mean) #1400*4
  
  # Split into two parts
  p0 <-  prob_success[, 1:n_test]
  p1 <-  prob_success[, (n_test+1):(2*n_test)]
  PTE_mcmc <-  prob_success[,(n_test+1):(2*n_test)]-prob_success[,1:n_test]  # M * N
  
  # Individualized treatment rule (ITR) #  Pr(p1-p0 > δ) ≥ γ
  delta <- 0
  ATE_draws <- rowMeans(PTE_mcmc)
  phi <- colMeans(PTE_mcmc > delta)  # Pr(b_i>delta)
  itr.pick <- as.integer(phi >= eta)  # M*2N
  table(itr.pick)
  
  all0 <- apply(p0, 1, mean)
  all1 <- apply(p1, 1, mean)
  Origin <- apply(prob_success[ , c(which(test_origin$Trt==0),
                                    n_test+which(test_origin$Trt==1))], 1, mean) ## for row, has length M
  
  return(list(
    model = post,
    Train_post = Origin,
    PTE_mcmc = PTE_mcmc,
    itr_rule = itr.pick,
    all0 =all0, all1=all1
  ))
}


compute_BART_MONO<- function(train, test, test_origin, seed = time) {
  # Fit BART model
  set.seed(seed)
  pos <- match("Trt", names(test))
  vars <- grep("^X[0-9]+$", names(test), value = TRUE)
  p0 <- 1 - mean(train$D)
  eps <- 1e-6
  p0 <- max(min(p0, 1 - eps), eps)
  
  binaryOffset = qnorm(mean(train$D))
  
  post_mono <- pbart(
    x.train = as.matrix(train[, c(vars,"Trt")  , drop = FALSE]),
    y.train = as.matrix(train$D),
    x.test  = as.matrix(test[, c(vars,"Trt"),drop = FALSE]),
    ntree = 200L,
    numcut = 100L,
    printevery = 1000000L,
    ndpost = 10000L,
    nskip = 2000L,
    keepevery = 1L,
    sparse = FALSE,augment = FALSE,
    binaryOffset = binaryOffset # 0.9 in real HIV example
  )
  
  prob.test <- 1 - pnorm( post_mono$yhat.test)  # Pr(D=0 | x) M*2N
  n_test <- nrow(test)/2
  
  # Posterior draws of PTE for each patient (retained draws × N)
  p0_mono <-  prob.test[, 1:n_test]
  p1_mono <-  prob.test[, (n_test+1):(2*n_test)]
  PTE_mcmc_mono <- p1_mono - p0_mono # M*N
  
  # Individualized treatment rule (ITR) #  Pr(p1-p0 > δ) ≥ γ
  delta_mono <- 0
  # delta_mono <-  ifelse(mean(rowMeans(PTE_mcmc_mono)) < 0 ,0, mean(rowMeans(PTE_mcmc_mono)))
  phi_mono <- colMeans(PTE_mcmc_mono > delta_mono )  # Pr(b_i>delta)
  itr_mono.pick <- as.integer(phi_mono >= eta) # M*2N
  table(itr_mono.pick)
  
  # Compute posterior probability: P(PTE_i > Delta | D) for each patient length = 700
  # diff._mono <- apply(PTE_mcmc_mono, 2, mean)
  Origin_mono <- apply(prob.test[ , c(which(test_origin$Trt==0),
                                      n_test+which(test_origin$Trt==1))], 1, mean)
  
  return(list(
    model = post_mono,
    Train_post = Origin_mono,
    PTE_mcmc = PTE_mcmc_mono,
    itr_rule = itr_mono.pick
  ))
}

# Stan counts warm-up in iter. Each chain retains 10,000 draws after 2,000 warm-up iterations.
fit_bhm_once <- function(stan_file, train_df, Xnames,
                         chains=3, iter=12000, warmup=2000, seed=time) {
  set.seed(seed)
  sc <- scale_train(train_df, Xnames)
  stan_data <- list(
    N = nrow(train_df),
    P = ncol(sc$X),
    X = sc$X,
    T = as.integer(train_df$Trt),
    Y = cbind(as.integer(train_df$D), as.integer(train_df$Y)),
    outcome_sign = c(-1L, 1L)
  )
  fit <- rstan::stan(
    file = stan_file, data = stan_data,
    chains = chains, iter = iter, warmup = warmup, thin = 1L, seed = seed,
    control = list(adapt_delta = 0.99, max_treedepth = 10)
  )
  list(fit = fit, scaler = sc)
}


quiet <- function(expr) {
  invisible(capture.output(
    result <- eval.parent(substitute(expr)),
    file = "/dev/null"
  ))
  result
}
