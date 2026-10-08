args <- commandArgs(trailingOnly = TRUE)
iter_start       <- as.numeric(args[1])
iter_end  <- as.numeric(args[2])
Pool1     <- as.numeric(args[3])
Pool2     <- as.numeric(args[4])
eta       <- as.numeric(args[5])
c <- as.numeric(args[6])
# c = 0.005 <- as.numeric(args[5])
r=c(0,1,2)
gamma_eff <- 1 - c *r
R <- iter_end - iter_start + 1

cores <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "1"))
options(mc.cores = cores)

Sys.setenv(OMP_NUM_THREADS = cores,
           OPENBLAS_NUM_THREADS = cores,
           MKL_NUM_THREADS = cores,
           NUMEXPR_NUM_THREADS = cores)

# assume in SLURM use SCRATCH
outdir <- Sys.getenv("SCRATCH")
figure_outdir <- file.path(outdir, "mBART_two_stage", "Harm","figures")
data_outdir <- file.path(outdir, "mBART_two_stage", "Harm", "data","subgroup")
results_outdir <- file.path(outdir, "mBART_two_stage", "Harm", "results","subgroup")

# create directory if not exist
dir.create(data_outdir, recursive = TRUE, showWarnings = FALSE)
setwd(data_outdir)


library(MASS)
library(BART)
library(dplyr)
library(rpart)
library(rpart.plot)
library(ggplot2)
library(tidyr)
library(pROC)

source("/scratch/jiayin99/mBART_two_stage/Harm/code/Harm_DGP.R")
source("/scratch/jiayin99/mBART_two_stage/func.R")
source("/scratch/jiayin99/mBART_two_stage/func_select.R")

simulate_current <- function(n, seed) {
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
    
    # Clade-B ELISpot response: placebo 4/93, vaccine 83/93
    pY0_marg = 4/ 93,
    pY1_marg = 83 / 93,
    
    # Harmful-subgroup T-cell response probability under vaccine.
    pY1_harm = 0.78,
    
    # Moderate dependence keeps Y informative for mBART while avoiding
    # near-empty joint outcome cells in the multinomial model.
    rho = 0.40,
    null = TRUE
  ) 
}

N_total <- 5000
N_stage1 <- N_total*0.4      # 40%
m_enroll1 <- N_total*0.2     # 60%
m_enroll2 <- N_total*0.4      # 100%

n_min <- N_stage1 * 0.1   # 180
n_external <- 5000


Delta_ind <- Delta_trial <- 0


dat_NAN <- simulate_hiv_trial(n = 1e6, seed = 2002, null = TRUE)

mean(dat_NAN$D); mean(dat_NAN$Y); mean(dat_NAN$S) 
with(dat_NAN, tapply(D, list(pair_id, Trt), mean))
with(dat_NAN, tapply(Y, list(pair_id, Trt), mean))
ATE_true <- ifelse(sum(dat_NAN$S == 1)==0, 0 , mean(dat_NAN$ate_true[dat_NAN$S == 1]))


ATE_list <- vector("list", R)
PTE_list <- vector("list", R)
####set datset simulation summary
result <- data.frame(id = rep(NA_integer_, R), 
                     # Stage I subgroup identification assessed on external dataset + harmful subgroup detect proportion for check
                     H_accuracy = rep(NA_integer_, R), H_precision = rep(NA_integer_, R), H_sensitivity = rep(NA_integer_, R),
                     H_specificity= rep(NA_integer_, R), H_ATE_true = rep(NA_integer_, R), H_ATE_hatS = rep(NA_integer_, R), H_AUC = rep(NA_integer_, R),
                     H_predH_rate = rep(NA_integer_, R), 
                     
                     # Stage II subgroup identification assessed on external dataset
                     Bias = rep(NA_integer_, R), Bias_lcl = rep(NA_integer_, R), Bias_ucl = rep(NA_integer_, R), SD = rep(NA_integer_, R),
                     Accuracy = rep(NA_integer_, R), Precision = rep(NA_integer_, R), Sensitivity = rep(NA_integer_, R), Specificity = rep(NA_integer_, R),
                     TP= rep(NA_integer_, R), TN= rep(NA_integer_, R), FP= rep(NA_integer_, R), FN= rep(NA_integer_, R),
                     ATE = rep(NA_integer_, R),  ATE_lcl = rep(NA_integer_, R),  ATE_ucl = rep(NA_integer_, R),  ATE_hatS = rep(NA_integer_, R),
                     MSE= rep(NA_integer_, R), MSE_est =  rep(NA_integer_, R), MSE_sel =  rep(NA_integer_, R), 
                     AUC = rep(NA_integer_, R), AUC_stage2 = rep(NA_integer_, R),AUC_stage3 = rep(NA_integer_, R),
                     # At first and second enrichment prop in external population; true sensitive prop (hope to see increase)
                     S1_true_prop_enrolled= rep(NA_integer_, R), S2_true_prop_enrolled = rep(NA_integer_, R), 
                     
                     
                     # Whole AED status + N_end 
                     P_true = rep(NA_integer_, R),  ATE_true = rep(NA_integer_, R), power= rep(NA_integer_, R),  
                     status = rep(NA_character_, R), eta = rep(NA_integer_, R), N_end = rep(NA_integer_, R),
                     
                     runtime_min = rep(NA_real_, R)
)



for (time in iter_start :iter_end){
  sim_start_time <- proc.time()[["elapsed"]]
  
  cat("The ",time,"th data simulation result starts ! \n")
  
  new_time <- time - iter_start + 1
  result$id[new_time] <- time
  result$eta[new_time] = (eta)
  result$ATE_true[new_time] <- ATE_true
  
  dat <- simulate_current(n = (N_stage1 + Pool1 + Pool2), seed = time)
  
  set.seed(time)
  dat_stage1 <- dat[1:N_stage1 ,]
  dat_pool1 <- dat[(N_stage1 + 1):( N_stage1 + Pool1),]
  dat_pool2 <- dat[(N_stage1 + Pool1 + 1):(N_stage1 + Pool1 + Pool2),]
  
  dat_external <- dat_NAN[1:n_external ,]
  test_external <- make_test(as.data.frame(dat_external))
  # =========================
  # First stage : Harm Exclusion
  # =========================
  interim <- 0
  train_stage1 <- as.data.frame(dat_stage1)
  test_stage1 <- make_test(train_stage1)
  
  Fit_stage1 <-  quiet(compute_BART_MONO(train_stage1 , test_stage1 , train_stage1 , seed = time))
  model_stage1 <- Fit_stage1$model
  PTE_stage1 <- Fit_stage1$PTE_mcmc
  phi_stage1_harm <- compute_phi_harm(PTE_stage1, Delta_ind)
  # Fixed Stage I membership in A for the original 400 participants.
  in_A_stage1 <- phi_stage1_harm < eta
  ATESk_stage1 <- compute_ATESk_harm(PTE_stage1, eta=eta, n_min_eligible = nrow(train_stage1)*0.1 , Delta_ind = Delta_ind)
  ## After performance assessed on external data, now make decision
  futil_stage1 <- ATESk_stage1$Futil
  
  # whether meet Futility due to insufficient eligible or not; record harm detection result
  { # Compute Harmful subgroup identification and AUC on external data.
    PTE_External <- quiet(predict_PTE_model_mono(model_stage1, dat_external)$PTE)
    phi_External_harm <- compute_phi_harm(PTE_External, Delta_ind)
    in_A_external <- phi_External_harm < eta
    
    harm_subgroup_idx <-  which(dat_external$H == 1) 
    harm_subgroup_pred <- which(phi_External_harm >= eta)
    
    harm_c_true <- which(dat_external$H == 0) 
    harm_c_pred <-  which(phi_External_harm < eta)
    
    H_TP <- length(intersect(harm_subgroup_pred, harm_subgroup_idx))
    H_TN <- length(intersect(harm_c_true, harm_c_pred))
    result$H_accuracy[new_time] = (H_TP + H_TN) / nrow(dat_external)
    result$H_precision[new_time] = ifelse(length(harm_subgroup_pred) == 0, NA, H_TP/length(harm_subgroup_pred)  )
    result$H_sensitivity[new_time] = ifelse(length(harm_subgroup_idx)  == 0, NA, H_TP/length(harm_subgroup_idx)  )
    result$H_specificity[new_time] = ifelse(length(harm_c_true)   == 0, NA,
                                            H_TN / length(harm_c_true))
    
    result$H_ATE_hatS[new_time] <- ifelse(length(harm_subgroup_pred) == 0L, NA, mean(dat_external$ate_true[harm_subgroup_pred]))
    result$H_ATE_true[new_time] <- ifelse(length(harm_subgroup_idx) == 0L, NA, mean(dat_external$ate_true[harm_subgroup_idx]))
    
    result$H_predH_rate[new_time] <- length(harm_subgroup_pred)/nrow(dat_external)
    # If no true harmful subgroup exist; then set as NA
    result$H_AUC[new_time] = ifelse (length(unique(dat_external$H)) == 2L,
                                     as.numeric(pROC::auc(pROC::roc(dat_external$H, phi_External_harm,direction = "<"))),
                                     NA_real_)
  }
  
  if (futil_stage1){ #
    result$status[new_time] = "Ful_ineligible"
    result$power[new_time] <- 0
    result$N_end[new_time] <- nrow(dat_stage1)
    ATE_list[[new_time]] <- rep(NA_real_, nrow(PTE_stage1))
    PTE_list[[new_time]] <- colMeans(PTE_stage1)
    rm(Fit_stage1, PTE_stage1, ATESk_stage1, test_stage1,PTE_External,phi_External_harm)
    gc()
    cat("Trial stops at ", time,"th iteration due to ineligible recuitment fultility at stage I \n")
    result$runtime_min[new_time] <- (proc.time()[["elapsed"]] - sim_start_time)/60
    next
  }
  
  rm(Fit_stage1, PTE_stage1, ATESk_stage1, test_stage1,PTE_External,phi_External_harm)
  gc()
  
  interim <- interim + 1 
  cat(time,"th simulation continue to Interim ", interim ,"\n")
  # =========================
  # Time 1: screen Pool 1, stage1 + enroll1
  # =========================
  
  screen1 <- quiet(screen_until_m(
    initial_pool = dat_pool1,
    m = m_enroll1,
    eligibility_fn = function(candidate_batch) {
      pool1_eligibility_mono(
        candidate_batch = candidate_batch,
        stage1_model = model_stage1,
        eta = eta,
        Delta_ind = Delta_ind
      )
    },
    draw_more_fn = draw_more_pool1,
    selection_seed = time,
    max_batches = 100L
  ))
  
  enroll1 <- screen1$enroll
  
  cat(time,
      "th simulation on Pool 1 enrollment completed: ", m_enroll1,
      " participants enrolled after screening ", screen1$n_screened,
      " candidates in ", screen1$n_batches, " batch(es).\n",
      sep = ""
  )
  
  
  # accrue to stage2
  train_stage2 <- rbind(dat_stage1, enroll1)
  train_stage2 <- as.data.frame(train_stage2)
  # All newly enrolled participants passed the fixed Stage I non-harm rule.
  in_A_stage2 <- c(in_A_stage1, rep(TRUE, nrow(enroll1)))
  stopifnot(length(in_A_stage2) == nrow(train_stage2))
  test_stage2 <- make_test(as.data.frame(train_stage2))
  # =========================
  # Look stage II
  # =========================
  Fit_stage2 <- quiet(compute_BART_MONO(train_stage2 , test_stage2 ,train_stage2 , seed = time))
  model_stage2 <- Fit_stage2$model
  PTE_stage2 <- Fit_stage2$PTE_mcmc
  phi_stage2 <- compute_phi_benefit(PTE_stage2, Delta_ind = 0) 
  ATESk_stage2 <- compute_ATESk_benefit_in_A(
    PTE_stage2, in_A = in_A_stage2, eta = eta,
    n_min = nrow(train_stage2) * 0.1,
    Delta_ind = Delta_ind, Delta_trial = Delta_trial
  )
  
  post_eff_stage2 <- posterior_prob_eff(ATESk_stage2$ATE_s, Delta_trial)
  eff_stage2 <- isTRUE(!is.na(post_eff_stage2) && post_eff_stage2  > gamma_eff[interim + 1])
  futil_stage2 <- ATESk_stage2$Futil
  dat_stage2 <- train_stage2
  
  result$S1_true_prop_enrolled[new_time] <- mean(enroll1$S)
  
  # Record beneficial result on when meet Futility or Efficacy stopping rule
  if (futil_stage2 | eff_stage2){
    # Compute sensitive subgroup identification and AUC on external data.
    External_stage2 <- quiet(predict_PTE_model_mono(model_stage2, dat_external))
    PTE_External <- External_stage2$PTE
    External_post <- External_stage2$Train_post
    phi_External_benefit <- compute_phi_benefit(PTE_External, Delta_ind)
    score_External_benefit_in_A <- phi_External_benefit
    
    ATESk_External <- compute_ATESk_benefit_in_A(
      PTE_External,
      in_A = in_A_external,
      eta = eta,
      n_min = 1,
      Delta_ind = Delta_ind,
      Delta_trial = Delta_trial
    )
    
    subgroup_idx <-  which(dat_external$S==1) 
    subgroup_pred <- ATESk_External$idx
    Sc_true <- which(dat_external$S==0) 
    Sc_pred <- setdiff(seq_len(nrow(dat_external)), subgroup_pred)
    
    
    result$P_true[new_time] = mean(dat_NAN$D) # Pr(D=1)
    marginal_error_draws <- (1 - External_post) - mean(dat_NAN$D)
    
    result$Bias[new_time] = mean(marginal_error_draws) # Pr(D=1) 
    result$Bias_lcl[new_time] = quantile(marginal_error_draws, probs = 0.025, na.rm=TRUE) 
    result$Bias_ucl[new_time] = quantile(marginal_error_draws, probs = 0.975, na.rm=TRUE) 
    result$SD[new_time] = sd(marginal_error_draws) 
    
    TP <- length(intersect(subgroup_pred, subgroup_idx))
    TN <- length(intersect(Sc_true, Sc_pred))
    FP <- length(intersect(subgroup_pred, Sc_true))
    FN <- length(intersect(Sc_pred, subgroup_idx))
    
    result$Accuracy[new_time] = (TP + TN) / nrow(dat_external)
    
    result$Precision[new_time] = ifelse(length(subgroup_pred) == 0, NA,
                                        length(intersect(subgroup_pred, subgroup_idx))/length(subgroup_pred)  )
    
    result$Sensitivity[new_time] = ifelse(length(subgroup_idx)  == 0, NA,
                                          length(intersect(subgroup_pred, subgroup_idx))/length(subgroup_idx)  )
    
    result$Specificity[new_time] = ifelse(length(Sc_true)  == 0, NA,
                                          length(intersect(Sc_true, Sc_pred))/length(Sc_true)  )
    result$TP[new_time]<- TP; result$FP[new_time]<- FP; result$FN[new_time]<- FN; result$TN[new_time]<- TN;
    
    result$ATE_hatS[new_time] <- ifelse (length(subgroup_pred) == 0L, NA, mean(dat_external$ate_true[subgroup_pred]))
    result$ATE[new_time] = mean(ATESk_External$ATE_s)
    result$ATE_lcl[new_time] = quantile(ATESk_External$ATE_s, probs = 0.025, na.rm=TRUE) 
    result$ATE_ucl[new_time] = quantile(ATESk_External$ATE_s, probs = 0.975, na.rm=TRUE) 
    
    result$MSE_est[new_time] <- mean((ATESk_External$ATE_s- result$ATE_hatS[new_time])^2)
    result$MSE_sel[new_time] <- mean(result$ATE_hatS[new_time]- ATE_true)^2
    result$MSE[new_time] <-  mean((ATESk_External$ATE_s- ATE_true)^2) # ()^2/M
    
    # If no true sensitive subgroup exist; then set as NA
    result$AUC[new_time] <- result$AUC_stage2[new_time] <-  ifelse(length(unique(dat_external$S)) == 2L,
                                                                   as.numeric(pROC::auc(pROC::roc(dat_external$S, score_External_benefit_in_A,direction = "<"))),
                                                                   NA_real_)
    
    rm(External_stage2,PTE_External,External_post,phi_External_benefit,score_External_benefit_in_A,ATESk_External )
  }
  
  if (futil_stage2){
    result$status[new_time] = ATESk_stage2$Futil_status
    result$power[new_time] <- 0
    result$N_end[new_time] <- nrow( dat_stage2 )
    ATE_list[[new_time]] <- ATESk_stage2$ATE_s
    PTE_list[[new_time]] <- colMeans(PTE_stage2)
    #ATE/RMSE futility trial set as NA
    result$ATE[new_time] <-result$ATE_hatS[new_time] <- result$ATE_lcl[new_time] <- result$ATE_ucl[new_time] <-NA
    result$MSE_est[new_time] <-result$MSE_sel[new_time] <- result$MSE[new_time] <- NA
    rm( Fit_stage2, PTE_stage2, phi_stage2, ATESk_stage2, test_stage2 )
    cat("Trial stops at ", time,"th iteration due to fultility in ",interim + 1 ," interim \n")
    result$runtime_min[new_time] <- (proc.time()[["elapsed"]] - sim_start_time)/60
    next
  } else if (eff_stage2) {
    result$status[new_time] = "efficacy"
    result$power[new_time] <- 1
    result$N_end[new_time] <- nrow( dat_stage2 )
    ATE_list[[new_time]] <- ATESk_stage2$ATE_s
    PTE_list[[new_time]] <- colMeans(PTE_stage2)
    rm( Fit_stage2, PTE_stage2, phi_stage2, ATESk_stage2, test_stage2 )
    result$runtime_min[new_time] <- (proc.time()[["elapsed"]] - sim_start_time)/60
    cat("Trial stops at ", time,"th iteration due to efficacy in ",interim + 1 ," interim \n")
    next
  } 
  
  
  # Release objects from the stage II ; enrich I analysis
  rm( Fit_stage2, PTE_stage2, phi_stage2, ATESk_stage2, test_stage2 )
  gc()
  
  interim <- interim + 1 
  cat(time,"th simulation continue to Interim ", interim ,"\n")
  # =========================
  # Time 2: screen Pool 2, stage 1+ enroll1 +enroll2
  # =========================
  screen2 <- quiet(screen_until_m(
    initial_pool = dat_pool2,
    m = m_enroll2,
    eligibility_fn = function(candidate_batch) {
      pool2_eligibility_mono(
        candidate_batch = candidate_batch,
        stage1_model = model_stage1,
        stage2_model = model_stage2,
        eta = eta,
        Delta_ind = Delta_ind
      )
    },
    draw_more_fn = draw_more_pool2,
    selection_seed = time + 1000L,
    max_batches = 100L
  ))
  
  enroll2 <- screen2$enroll
  
  cat(time,
      "th simulation on Pool 2 enrollment completed: ", m_enroll2,
      " participants enrolled after screening ", screen2$n_screened,
      " candidates in ", screen2$n_batches, " batch(es).\n",
      sep = ""
  )
  
  
  # =========================
  # Final stage
  # =========================
  train_stage3 <- rbind(train_stage2, enroll2)
  train_stage3 <- as.data.frame(train_stage3)
  # Pool 2 enrollment also used A intersect the Stage II benefit subgroup.
  in_A_stage3 <- c(in_A_stage2, rep(TRUE, nrow(enroll2)))
  stopifnot(length(in_A_stage3) == nrow(train_stage3))
  test_stage3 <- make_test(as.data.frame(train_stage3))
  Fit_stage3 <-  quiet(compute_BART_MONO(train_stage3 , test_stage3 ,train_stage3 , seed = time))
  model_stage3 <- Fit_stage3$model
  PTE_stage3 <- Fit_stage3$PTE_mcmc
  phi_stage3 <- compute_phi_benefit(PTE_stage3, Delta_ind = 0) 
  ATESk_stage3 <- compute_ATESk_benefit_in_A(
    PTE_stage3,
    in_A = in_A_stage3,
    eta = eta,
    n_min = nrow(train_stage3) * 0.1,
    Delta_ind = Delta_ind,
    Delta_trial = Delta_trial
  )
  
  post_eff_stage3 <- posterior_prob_eff(ATESk_stage3$ATE_s, Delta_trial)
  eff_stage3 <- isTRUE(  !is.na(post_eff_stage3 ) && post_eff_stage3  > gamma_eff[interim + 1] &&  ATESk_stage3$nS >= nrow(train_stage3) * 0.1)
  dat_stage3 <- train_stage3
  
  
  External_stage3 <- quiet(predict_PTE_model_mono(model_stage3, dat_external))
  PTE_External <- External_stage3$PTE
  External_post <- External_stage3$Train_post
  phi_External_benefit <- compute_phi_benefit(PTE_External, Delta_ind)
  score_External_benefit_in_A <-phi_External_benefit
  ATESk_External <- compute_ATESk_benefit_in_A(
    PTE_External,
    in_A = in_A_external,
    eta = eta,
    n_min = 1,
    Delta_ind = Delta_ind,
    Delta_trial = Delta_trial
  )
  
  subgroup_idx <-  which(dat_external$S==1) 
  subgroup_pred <- ATESk_External$idx
  Sc_true <- which(dat_external$S==0) 
  Sc_pred <- setdiff(seq_len(nrow(dat_external)), subgroup_pred)
  
  
  result$P_true[new_time] = mean(dat_NAN$D) # Pr(D=1)
  marginal_error_draws <- (1 - External_post) - mean(dat_NAN$D)
  
  result$Bias[new_time] = mean(marginal_error_draws) # Pr(D=1) 
  result$Bias_lcl[new_time] = quantile(marginal_error_draws, probs = 0.025, na.rm=TRUE) 
  result$Bias_ucl[new_time] = quantile(marginal_error_draws, probs = 0.975, na.rm=TRUE) 
  result$SD[new_time] = sd(marginal_error_draws) 
  
  TP <- length(intersect(subgroup_pred, subgroup_idx))
  TN <- length(intersect(Sc_true, Sc_pred))
  FP <- length(intersect(subgroup_pred, Sc_true))
  FN <- length(intersect(Sc_pred, subgroup_idx))
  
  result$Accuracy[new_time] = (TP + TN) / nrow(dat_external)
  
  result$Precision[new_time] = ifelse(length(subgroup_pred) == 0, NA,
                                      length(intersect(subgroup_pred, subgroup_idx))/length(subgroup_pred)  )
  
  result$Sensitivity[new_time] = ifelse(length(subgroup_idx)  == 0, NA,
                                        length(intersect(subgroup_pred, subgroup_idx))/length(subgroup_idx)  )
  
  result$Specificity[new_time] = ifelse(length(Sc_true)  == 0, NA,
                                        length(intersect(Sc_true, Sc_pred))/length(Sc_true)  )
  result$TP[new_time]<- TP; result$FP[new_time]<- FP; result$FN[new_time]<- FN; result$TN[new_time]<- TN;
  
  result$ATE_hatS[new_time] <- ifelse (length(subgroup_pred) == 0L, NA, mean(dat_external$ate_true[subgroup_pred]))
  result$ATE[new_time] = mean(ATESk_External$ATE_s)
  result$ATE_lcl[new_time] = quantile(ATESk_External$ATE_s, probs = 0.025, na.rm=TRUE) 
  result$ATE_ucl[new_time] = quantile(ATESk_External$ATE_s, probs = 0.975, na.rm=TRUE) 
  
  result$MSE_est[new_time] <- mean((ATESk_External$ATE_s- result$ATE_hatS[new_time])^2)
  result$MSE_sel[new_time] <- mean(result$ATE_hatS[new_time]- ATE_true)^2
  result$MSE[new_time] <-  mean((ATESk_External$ATE_s- ATE_true)^2) # ()^2/M
  
  result$S2_true_prop_enrolled[new_time] <- mean(enroll2$S)
  # If no true sensitive subgroup exist; then set as NA
  result$AUC[new_time] <- result$AUC_stage3[new_time] <-  ifelse(length(unique(dat_external$S)) == 2L,
                                                                 as.numeric(pROC::auc(pROC::roc(dat_external$S, score_External_benefit_in_A,direction = "<"))),
                                                                 NA_real_)
  
  size_futil_stage3 <- ATESk_stage3$nS < nrow(train_stage3) * 0.1
  
  result$N_end[new_time] <- nrow(dat_stage3)
  
  if (size_futil_stage3) {
    result$status[new_time] <- "Ful_sens"
    result$power[new_time] <- 0
    result$ATE[new_time] <- result$ATE_hatS[new_time] <- result$ATE_lcl[new_time] <- result$ATE_ucl[new_time] <- NA
    result$MSE_est[new_time] <-result$MSE_sel[new_time] <-result$MSE[new_time] <- NA
    cat("Trial stops at ", time,"th iteration due to final non-efficacy in ",interim + 1 ," interim \n")
  } else if (eff_stage3) {
    result$status[new_time] = "efficacy"
    result$power[new_time] <- 1
    cat("Trial stops at ", time,"th iteration due to efficacy in ",interim + 1 ," interim \n")
  } else {
    result$status[new_time] ="Ful_final"
    result$power[new_time] <- 0
    cat("Trial stops at ", time,"th iteration due to final non-efficacy in ",interim + 1 ," interim \n")
  } 
  
  result$runtime_min[new_time] <- (proc.time()[["elapsed"]] - sim_start_time)/60
  
  ATE_list[[new_time]] <- ATESk_stage3$ATE_s
  PTE_list[[new_time]] <- colMeans(PTE_stage3)
  
  rm( Fit_stage3, PTE_stage3, phi_stage3, ATESk_stage3, test_stage3 )
  rm(External_stage3,PTE_External,External_post,phi_External_benefit,score_External_benefit_in_A,ATESk_External )
  gc()
  
  dir.create(data_outdir, recursive = TRUE, showWarnings = FALSE)
  saveRDS(list(ATE_list, PTE_list),
          file = file.path(data_outdir, 
                           paste0("Harm_null_Tree_eta",as.integer(eta*100),"_eff", as.integer(c*1000), "_train",Pool1,"_test",Pool2,"_s",iter_start,"_e",iter_end, ".rds")
          ))
  
  dir.create(results_outdir, recursive = TRUE, showWarnings = FALSE)
  saveRDS(list(result),
          file = file.path(results_outdir, paste0("Harm_null_Tree_eta",as.integer(eta*100),"_eff", as.integer(c*1000),"_train",Pool1,"_test",Pool2, "_s",iter_start,"_e",iter_end, ".rds")
          ))
  
  cat("Succesfully saved ! \n")
}


dir.create(data_outdir, recursive = TRUE, showWarnings = FALSE)
saveRDS(list(ATE_list,PTE_list),
        file = file.path(data_outdir, paste0("Harm_null_Tree_eta",as.integer(eta*100),"_eff", as.integer(c*1000), "_train",Pool1,"_test",Pool2,"_s",iter_start,"_e",iter_end, ".rds")
        ))


dir.create(results_outdir, recursive = TRUE, showWarnings = FALSE)
saveRDS(list(result),
        file = file.path(results_outdir, paste0("Harm_null_Tree_eta",as.integer(eta*100),"_eff", as.integer(c*1000), "_train",Pool1,"_test",Pool2, "_s",iter_start,"_e",iter_end, ".rds")
        ))
cat("Whole code result Succesfully saved ! \n")
