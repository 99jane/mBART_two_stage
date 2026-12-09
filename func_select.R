# Candidate-screening helpers for the adaptive-enrichment simulations.

# Predict posterior individual treatment effects for a new candidate batch
# without refitting an already fitted mBART model.
predict_PTE_model <- function(model, candidate_data,
                              mc.cores = getOption("mc.cores", 1L)) {
  candidate_data <- as.data.frame(candidate_data)
  
  if (nrow(candidate_data) == 0L) {
    stop("candidate_data must contain at least one candidate")
  }
  
  test_data <- make_test(candidate_data)
  vars <- grep("^X[0-9]+$", names(test_data), value = TRUE)
  
  pred <- predict(
    model,
    newdata = as.matrix(test_data[, c(vars, "Trt"), drop = FALSE]),
    mc.cores = mc.cores
  )
  
  n_candidate <- nrow(candidate_data)
  n_draw <- nrow(pred$prob.test)
  
  prob_array <- array(
    pred$prob.test,
    dim = c(n_draw, 4L, 2L * n_candidate)
  )
  
  # Classes 1 and 2 correspond to D = 0; benefit is
  # Pr(D = 0 | Trt = 1) - Pr(D = 0 | Trt = 0).
  prob_success <- matrix(
    prob_array[, 1L, ] + prob_array[, 2L, ],
    nrow = n_draw,
    ncol = 2L * n_candidate
  )
  
  p0 <- prob_success[, seq_len(n_candidate), drop = FALSE]
  p1 <- prob_success[, n_candidate + seq_len(n_candidate), drop = FALSE]
  
  PTE = p1 - p0
  Origin_post <- apply(prob_success[ , c(which(candidate_data$Trt==0),
                                         nrow(candidate_data)+which(candidate_data$Trt==1))], 1, mean)
  
  list (PTE = PTE, Train_post= Origin_post)
}


# Screen independent candidate batches until exactly m eligible participants
# have been accumulated. Reaching max_batches is a simulation safeguard, not
# a clinical-trial stopping rule.
screen_until_m <- function(initial_pool, m, eligibility_fn, draw_more_fn,
                           selection_seed = NULL, max_batches = 100L) {
  initial_pool <- as.data.frame(initial_pool)
  m <- as.integer(m)
  max_batches <- as.integer(max_batches)
  
  if (nrow(initial_pool) == 0L) {
    stop("initial_pool must contain at least one candidate")
  }
  if (length(m) != 1L || is.na(m) || m <= 0L) {
    stop("m must be one positive integer")
  }
  if (length(max_batches) != 1L || is.na(max_batches) || max_batches <= 0L) {
    stop("max_batches must be one positive integer")
  }
  
  enrolled <- initial_pool[0, , drop = FALSE]
  current_pool <- initial_pool
  n_screened <- 0L
  batch_id <- 1L
  
  repeat {
    eligible <- eligibility_fn(current_pool)
    
    if (!is.logical(eligible) || length(eligible) != nrow(current_pool) ||
        anyNA(eligible)) {
      stop("eligibility_fn must return one non-missing logical value per candidate")
    }
    
    eligible_idx <- which(eligible)
    n_needed <- m - nrow(enrolled)
    
    if (length(eligible_idx) > 0L) {
      if (length(eligible_idx) > n_needed) {
        if (!is.null(selection_seed)) {
          set.seed(as.integer(selection_seed) + batch_id - 1L)
        }
        eligible_idx <- sample(eligible_idx, n_needed, replace = FALSE)
      }
      
      enrolled <- rbind(
        enrolled,
        current_pool[eligible_idx, , drop = FALSE]
      )
    }
    
    n_screened <- n_screened + nrow(current_pool)
    
    if (nrow(enrolled) == m) {
      break
    }
    
    if (batch_id >= max_batches) {
      stop(
        "Screening reached max_batches before the enrollment target. ",
        "Check the eligibility rule or increase max_batches."
      )
    }
    
    batch_id <- batch_id + 1L
    current_pool <- as.data.frame(draw_more_fn(batch_id))
    
    if (nrow(current_pool) == 0L) {
      stop("draw_more_fn returned an empty candidate batch")
    }
  }
  
  rownames(enrolled) <- NULL
  
  list(
    enroll = enrolled,
    n_screened = n_screened,
    n_batches = batch_id
  )
}


# Apply the fixed Stage I eligibility rule and the current benefit rule to the same rows.
benefit_membership_in_A <- function(phi_benefit, in_A, eta) {
  if (!is.logical(in_A) || length(in_A) != length(phi_benefit) || anyNA(in_A)) {
    stop("in_A must contain one non-missing logical value per benefit score")
  }
  in_A & (phi_benefit >= eta)
}

# Compute posterior subgroup-ATE draws for the Stage II subgroup
# S_k = A_hat_1 intersect {phi_k^+ >= eta}. The logical vector in_A fixes the
# Stage I harm-exclusion decision; it must not be re-estimated at later looks.
compute_ATESk_benefit_in_A <- function(PTE_mcmc, in_A, eta, n_min = 40,
                                       Delta_ind = 0, Delta_trial = 0,
                                       gamma_futil = 0.8) {
  PTE_mcmc <- as.matrix(PTE_mcmc)
  
  if (nrow(PTE_mcmc) == 0L || ncol(PTE_mcmc) == 0L) {
    stop("PTE_mcmc must be a non-empty posterior-draw matrix")
  }
  phi_benefit <- compute_phi_benefit(PTE_mcmc, Delta_ind)
  idx_sens <- which(benefit_membership_in_A(phi_benefit, in_A, eta))
  nS_sens <- length(idx_sens)
  
  if (nS_sens < n_min) {
    return(list(
      ATE_s = rep(NA_real_, nrow(PTE_mcmc)),
      idx = idx_sens,
      nS = nS_sens,
      Futil = TRUE,
      Futil_status = "Ful_sens"
    ))
  }
  
  ATE_sens <- subgroup_ate_draws(PTE_mcmc, idx_sens)
  Futil_prob <- mean(ATE_sens < Delta_trial, na.rm = TRUE)
  
  if (Futil_prob > gamma_futil) {
    return(list(
      ATE_s = ATE_sens,
      idx = idx_sens,
      nS = nS_sens,
      Futil = TRUE,
      Futil_status = "Ful_treat"
    ))
  }
  
  list(
    ATE_s = ATE_sens,
    idx = idx_sens,
    nS = nS_sens,
    Futil = FALSE
  )
}


pool1_eligibility <- function(candidate_batch) {
  PTE_batch <- predict_PTE_model(
    model_stage1,
    candidate_batch
  )$PTE
  
  phi_harm_batch <- compute_phi_harm(
    PTE_batch,
    Delta_ind
  )
  
  phi_harm_batch < eta
}


draw_more_pool1 <- function(batch_id) {
  extra_pool <- simulate_current(
    n = Pool1,
    seed = as.integer(time * 10000 + 1000 + batch_id)
  )
  
  # Keep candidate IDs unique across replenishment batches.
  extra_pool$ID <- N_total +
    (batch_id - 2L) * Pool1 +
    seq_len(nrow(extra_pool))
  
  extra_pool
}


# Pool 2 eligibility is evaluated sequentially. Candidates predicted harmful
# by the fixed Stage I model are excluded first. The Stage II model is then
# applied only to the remaining candidates to identify members of S_2.
pool2_eligibility <- function(candidate_batch, stage1_model, stage2_model,
                              eta, Delta_ind = 0,
                              mc.cores = getOption("mc.cores", 1L)) {
  candidate_batch <- as.data.frame(candidate_batch)
  
  if (nrow(candidate_batch) == 0L) {
    stop("candidate_batch must contain at least one candidate")
  }
  
  stage1_prediction <- predict_PTE_model(
    stage1_model,
    candidate_batch,
    mc.cores = mc.cores
  )
  
  phi_harm_stage1 <- compute_phi_harm(
    stage1_prediction$PTE,
    Delta_ind
  )
  nonharm_idx <- which(phi_harm_stage1 < eta)
  
  eligible <- rep(FALSE, nrow(candidate_batch))
  if (length(nonharm_idx) == 0L) {
    return(eligible)
  }
  
  stage2_prediction <- predict_PTE_model(
    stage2_model,
    candidate_batch[nonharm_idx, , drop = FALSE],
    mc.cores = mc.cores
  )
  
  phi_benefit_stage2 <- compute_phi_benefit(
    stage2_prediction$PTE,
    Delta_ind
  )
  eligible[nonharm_idx] <- phi_benefit_stage2 >= eta
  
  eligible
}


draw_more_pool2 <- function(batch_id) {
  extra_pool <- simulate_current(
    n = Pool2,
    seed = as.integer(time * 10000 + 2000 + batch_id)
  )
  
  # Reserve the Pool 1 replenishment ID range so that candidate IDs remain
  # unique across both enrichment stages under max_batches = 100.
  extra_pool$ID <- N_total +
    100L * Pool1 +
    (batch_id - 2L) * Pool2 +
    seq_len(nrow(extra_pool))
  
  extra_pool
}


# -----------------------------------------------------------------------------
# BHM-specific prediction and screening helpers.
#
# These functions intentionally do not modify or dispatch through the mBART
# helpers above. prepare_bhm_prediction_model() extracts only the posterior
# quantities needed for prediction so that the full stanfit object can be
# released before candidate screening.
# -----------------------------------------------------------------------------

prepare_bhm_prediction_model <- function(fitted_bhm, Xnames) {
  if (!is.list(fitted_bhm) || is.null(fitted_bhm$fit) ||
      is.null(fitted_bhm$scaler)) {
    stop("fitted_bhm must be the list returned by fit_bhm_once()")
  }
  
  Xnames <- as.character(Xnames)
  if (length(Xnames) == 0L || anyNA(Xnames) || any(!nzchar(Xnames))) {
    stop("Xnames must contain at least one non-empty covariate name")
  }
  
  scaler <- fitted_bhm$scaler
  if (length(scaler$center) != length(Xnames) ||
      length(scaler$scale) != length(Xnames) ||
      anyNA(scaler$center) || anyNA(scaler$scale) ||
      any(!is.finite(scaler$center)) || any(!is.finite(scaler$scale)) ||
      any(scaler$scale <= 0)) {
    stop("fitted_bhm contains an invalid covariate scaler")
  }
  
  post <- rstan::extract(
    fitted_bhm$fit,
    pars = c("tau", "m", "beta"),
    permuted = TRUE
  )
  
  n_draw <- dim(post$tau)[1L]
  n_covariate <- length(Xnames)
  
  if (is.null(n_draw) || n_draw == 0L ||
      !identical(dim(post$m), c(n_draw, 2L, n_covariate)) ||
      !identical(dim(post$beta), c(n_draw, 2L, n_covariate + 1L))) {
    stop("Unexpected posterior dimensions for tau, m, or beta")
  }
  
  # Outcome 1 is D. Stan's transformed parameter beta is already on the
  # observed-event scale and therefore already includes outcome_sign[1] = -1.
  model <- list(
    tau_D = as.numeric(post$tau[, 1L]),
    m_D = matrix(post$m[, 1L, ], nrow = n_draw, ncol = n_covariate),
    beta_D = matrix(
      post$beta[, 1L, ],
      nrow = n_draw,
      ncol = n_covariate + 1L
    ),
    scaler = list(
      center = stats::setNames(as.numeric(scaler$center), Xnames),
      scale = stats::setNames(as.numeric(scaler$scale), Xnames)
    ),
    Xnames = Xnames
  )
  class(model) <- "bhm_prediction_model"
  model
}


predict_PTE_model_bhm <- function(model, candidate_data, chunk_size = 1000L) {
  if (!inherits(model, "bhm_prediction_model")) {
    stop("model must be created by prepare_bhm_prediction_model()")
  }
  
  candidate_data <- as.data.frame(candidate_data)
  if (nrow(candidate_data) == 0L) {
    stop("candidate_data must contain at least one candidate")
  }
  if (!all(model$Xnames %in% names(candidate_data))) {
    missing_names <- setdiff(model$Xnames, names(candidate_data))
    stop("candidate_data is missing covariate(s): ",
         paste(missing_names, collapse = ", "))
  }
  if (!"Trt" %in% names(candidate_data)) {
    stop("candidate_data must contain Trt to compute Train_post")
  }
  if (anyNA(candidate_data[, c(model$Xnames, "Trt"), drop = FALSE])) {
    stop("candidate_data covariates and Trt must not contain missing values")
  }
  if (any(!candidate_data$Trt %in% c(0, 1))) {
    stop("candidate_data$Trt must contain only 0 and 1")
  }
  
  chunk_size <- as.integer(chunk_size)
  if (length(chunk_size) != 1L || is.na(chunk_size) || chunk_size <= 0L) {
    stop("chunk_size must be one positive integer")
  }
  
  X <- scale_apply(candidate_data, model$Xnames, model$scaler)
  X <- as.matrix(X)
  if (anyNA(X) || any(!is.finite(X))) {
    stop("Scaled candidate covariates must be finite")
  }
  
  n_draw <- length(model$tau_D)
  n_candidate <- nrow(candidate_data)
  PTE <- matrix(NA_real_, nrow = n_draw, ncol = n_candidate)
  success_sum <- numeric(n_draw)
  
  chunk_starts <- seq.int(1L, n_candidate, by = chunk_size)
  for (chunk_start in chunk_starts) {
    idx <- seq.int(
      chunk_start,
      min(chunk_start + chunk_size - 1L, n_candidate)
    )
    X_chunk <- X[idx, , drop = FALSE]
    
    eta0 <- tcrossprod(model$m_D, X_chunk)
    eta0 <- sweep(eta0, 1L, model$tau_D, FUN = "+")
    
    treatment_effect <- tcrossprod(
      model$beta_D[, -1L, drop = FALSE],
      X_chunk
    )
    treatment_effect <- sweep(
      treatment_effect,
      1L,
      model$beta_D[, 1L],
      FUN = "+"
    )
    
    pD0 <- stats::plogis(eta0)
    pD1 <- stats::plogis(eta0 + treatment_effect)
    
    # Benefit for D is Pr(D = 0 | T = 1) - Pr(D = 0 | T = 0).
    PTE[, idx] <- pD0 - pD1
    
    trt_chunk <- as.integer(candidate_data$Trt[idx])
    idx0 <- which(trt_chunk == 0L)
    idx1 <- which(trt_chunk == 1L)
    if (length(idx0) > 0L) {
      success_sum <- success_sum + rowSums(1 - pD0[, idx0, drop = FALSE])
    }
    if (length(idx1) > 0L) {
      success_sum <- success_sum + rowSums(1 - pD1[, idx1, drop = FALSE])
    }
  }
  
  list(
    PTE = PTE,
    Train_post = success_sum / n_candidate
  )
}


# The accumulation rule itself is model-agnostic. This BHM entry point keeps
# BHM call sites separate while retaining the already validated batching rule.
screen_until_m_bhm <- function(initial_pool, m, eligibility_fn, draw_more_fn,
                               selection_seed = NULL, max_batches = 100L) {
  screen_until_m(
    initial_pool = initial_pool,
    m = m,
    eligibility_fn = eligibility_fn,
    draw_more_fn = draw_more_fn,
    selection_seed = selection_seed,
    max_batches = max_batches
  )
}


pool1_eligibility_bhm <- function(candidate_batch, stage1_model, eta,
                                  Delta_ind = 0, chunk_size = 1000L) {
  PTE_batch <- predict_PTE_model_bhm(
    stage1_model,
    candidate_batch,
    chunk_size = chunk_size
  )$PTE
  
  compute_phi_harm(PTE_batch, Delta_ind) < eta
}


# Apply the fixed Stage I non-harm rule first, then evaluate Stage II benefit
# only among candidates who passed Stage I.
pool2_eligibility_bhm <- function(candidate_batch, stage1_model, stage2_model,
                                  eta, Delta_ind = 0,
                                  chunk_size = 1000L) {
  candidate_batch <- as.data.frame(candidate_batch)
  if (nrow(candidate_batch) == 0L) {
    stop("candidate_batch must contain at least one candidate")
  }
  
  stage1_prediction <- predict_PTE_model_bhm(
    stage1_model,
    candidate_batch,
    chunk_size = chunk_size
  )
  phi_harm_stage1 <- compute_phi_harm(
    stage1_prediction$PTE,
    Delta_ind
  )
  nonharm_idx <- which(phi_harm_stage1 < eta)
  
  eligible <- rep(FALSE, nrow(candidate_batch))
  if (length(nonharm_idx) == 0L) {
    return(eligible)
  }
  
  stage2_prediction <- predict_PTE_model_bhm(
    stage2_model,
    candidate_batch[nonharm_idx, , drop = FALSE],
    chunk_size = chunk_size
  )
  phi_benefit_stage2 <- compute_phi_benefit(
    stage2_prediction$PTE,
    Delta_ind
  )
  eligible[nonharm_idx] <- phi_benefit_stage2 >= eta
  eligible
}


# -----------------------------------------------------------------------------
# Primary-endpoint-only BART prediction and screening helpers.
#
# These functions are separate from the existing mBART and BHM helpers. The
# fitted model must be the pbart object returned by compute_BART_MONO().
# -----------------------------------------------------------------------------

predict_PTE_model_mono <- function(model, candidate_data,
                                   mc.cores = getOption("mc.cores", 1L)) {
  if (!inherits(model, "pbart")) {
    stop("model must be the pbart object returned by compute_BART_MONO()")
  }
  
  candidate_data <- as.data.frame(candidate_data)
  if (nrow(candidate_data) == 0L) {
    stop("candidate_data must contain at least one candidate")
  }
  if (!"Trt" %in% names(candidate_data)) {
    stop("candidate_data must contain Trt to compute Train_post")
  }
  if (anyNA(candidate_data$Trt) ||
      any(!candidate_data$Trt %in% c(0, 1))) {
    stop("candidate_data$Trt must contain only non-missing 0 and 1")
  }
  
  test_data <- make_test(candidate_data)
  vars <- grep("^X[0-9]+$", names(test_data), value = TRUE)
  if (length(vars) == 0L) {
    stop("candidate_data must contain covariates named X1, X2, ...")
  }
  if (anyNA(test_data[, vars, drop = FALSE])) {
    stop("candidate_data covariates must not contain missing values")
  }
  
  pred <- predict(
    model,
    newdata = as.matrix(test_data[, c(vars, "Trt"), drop = FALSE]),
    mc.cores = mc.cores
  )
  
  n_candidate <- nrow(candidate_data)
  prob_event <- as.matrix(pred$prob.test)
  if (nrow(prob_event) == 0L || ncol(prob_event) != 2L * n_candidate) {
    stop("Unexpected pbart prediction dimensions")
  }
  
  # pbart models D directly, so prob.test is Pr(D = 1). Convert to the
  # favorable primary outcome Pr(D = 0) before forming the treatment effect.
  prob_success <- 1 - prob_event
  p0 <- prob_success[, seq_len(n_candidate), drop = FALSE]
  p1 <- prob_success[, n_candidate + seq_len(n_candidate), drop = FALSE]
  
  origin_idx <- c(
    which(candidate_data$Trt == 0),
    n_candidate + which(candidate_data$Trt == 1)
  )
  
  list(
    PTE = p1 - p0,
    Train_post = rowMeans(prob_success[, origin_idx, drop = FALSE])
  )
}


pool1_eligibility_mono <- function(candidate_batch, stage1_model, eta,
                                   Delta_ind = 0,
                                   mc.cores = getOption("mc.cores", 1L)) {
  PTE_batch <- predict_PTE_model_mono(
    stage1_model,
    candidate_batch,
    mc.cores = mc.cores
  )$PTE
  
  compute_phi_harm(PTE_batch, Delta_ind) < eta
}


# Pool 2 first applies the fixed Stage I non-harm rule. The Stage II
# primary-only BART model is evaluated only for candidates who pass Stage I.
pool2_eligibility_mono <- function(candidate_batch, stage1_model, stage2_model,
                                   eta, Delta_ind = 0,
                                   mc.cores = getOption("mc.cores", 1L)) {
  candidate_batch <- as.data.frame(candidate_batch)
  if (nrow(candidate_batch) == 0L) {
    stop("candidate_batch must contain at least one candidate")
  }
  
  stage1_prediction <- predict_PTE_model_mono(
    stage1_model,
    candidate_batch,
    mc.cores = mc.cores
  )
  phi_harm_stage1 <- compute_phi_harm(
    stage1_prediction$PTE,
    Delta_ind
  )
  nonharm_idx <- which(phi_harm_stage1 < eta)
  
  eligible <- rep(FALSE, nrow(candidate_batch))
  if (length(nonharm_idx) == 0L) {
    return(eligible)
  }
  
  stage2_prediction <- predict_PTE_model_mono(
    stage2_model,
    candidate_batch[nonharm_idx, , drop = FALSE],
    mc.cores = mc.cores
  )
  phi_benefit_stage2 <- compute_phi_benefit(
    stage2_prediction$PTE,
    Delta_ind
  )
  eligible[nonharm_idx] <- phi_benefit_stage2 >= eta
  eligible
}
