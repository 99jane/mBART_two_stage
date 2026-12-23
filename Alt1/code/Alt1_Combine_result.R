library(dplyr)

# assume in SLURM use SCRATCH
outdir <- Sys.getenv("SCRATCH")

scenario_name <- "Alt1"

# Construct your output directories
sub_result_outdir <- file.path(outdir, "mBART_two_stage", scenario_name, "results", "subgroup")
result_outdir     <- file.path(outdir, "mBART_two_stage", scenario_name, "results")

setwd(sub_result_outdir)

GP_threshold <- 0.7; GP_F1_threshold <- 0.75; Acc_threshold <- 0.6
result_sense <- list()

for (eta in c(60,65,70, 75, 80, 85, 90)) {
  pattern_mtree <- sprintf("^Alt1_mBART_eta%d_eff5_train3000_test3000_s[0-9]+_e[0-9]+\\.rds$", eta)
  
  files_mtree <- list.files(pattern = pattern_mtree, full.names = TRUE)
  if (!length(files_mtree)) stop("No matching results: ", pattern_mtree)
  list_of_mtree_lists <- lapply(files_mtree, readRDS)
  merged_mtree_list <- do.call(base::c, list_of_mtree_lists)
  result_mtree <- do.call(rbind, merged_mtree_list)
  stopifnot(!anyDuplicated(na.omit(result_mtree$id)))
  
  result_mtree <- result_mtree %>% 
    mutate(Balanced_Acc = (Sensitivity + Specificity) / 2,
           F1 = 2 * TP / (2 * TP + FP + FN),
           Bias_ATE_overall = ATE - ATE_true,
           Bias_ATE_est = ATE - ATE_hatS,
           Bias_ATE_sel = ATE_hatS - ATE_true,
           Coverage = (0 >= Bias_lcl) & (0 <= Bias_ucl),
           Coverage_ATE = (ATE_true >= ATE_lcl) & (ATE_true <= ATE_ucl),
           Fult = ifelse(status != "efficacy", 1,0) ,
           GP =  ifelse(power==1 & Sensitivity > GP_threshold  &Precision >  GP_threshold,  1,0) ,
           GP1 =  ifelse(power==1 & Accuracy > GP_threshold  ,  1,0) ,
           GP2 =  ifelse(power==1 & Precision >  GP_threshold, 1,0) ,
           GP3 =  ifelse(power==1 & Sensitivity >  GP_threshold, 1,0),
           GP_Acc =  ifelse(power==1 & Balanced_Acc >  Acc_threshold,  1,0) ,
           GP_F1 = ifelse(power == 1 & F1 > GP_F1_threshold, 1, 0)
    )  %>% filter(!is.na(id)) 
  
  summary_mtree_row <- colMeans(result_mtree %>% dplyr::select(-status), na.rm = TRUE) %>%
    t() %>% as.data.frame() %>%
    mutate(eta = .env$eta / 100, RMSE = sqrt(MSE), RMSE_est = sqrt(MSE_est), RMSE_sel = sqrt(MSE_sel),
           n_completed = nrow(result_mtree), n_stage2 = sum(!is.na(result_mtree$rho_hat_stage2)),
           n_stage3 = sum(!is.na(result_mtree$rho_hat_stage3)), n_ATE = sum(!is.na(result_mtree$ATE)))
  result_sense[[length(result_sense) + 1]] <- summary_mtree_row
}

final_result_mBART <- do.call(rbind, result_sense)%>% mutate(Model="mBART")
final_result_mBART




########## BART result summary
result_sense_BART <- list()
for (eta in c(60,65,70, 75, 80, 85, 90)) {
  pattern_tree <- sprintf("^Alt1_Tree_eta%d_eff5_train3000_test3000_s[0-9]+_e[0-9]+\\.rds$", eta)
  
  files_tree <- list.files(pattern = pattern_tree, full.names = TRUE)
  if (!length(files_tree)) stop("No matching results: ", pattern_tree)
  list_of_tree_lists <- lapply(files_tree, readRDS)
  merged_tree_list <- do.call(base::c, list_of_tree_lists)
  result_tree <- do.call(rbind, merged_tree_list)
  stopifnot(!anyDuplicated(na.omit(result_tree$id)))
  
  result_tree <- result_tree %>% 
    mutate(Balanced_Acc = (Sensitivity + Specificity) / 2,
           F1 = 2 * TP / (2 * TP + FP + FN),
           Bias_ATE_overall = ATE - ATE_true,
           Bias_ATE_est = ATE - ATE_hatS,
           Bias_ATE_sel = ATE_hatS - ATE_true,
           Coverage = (0 >= Bias_lcl) & (0 <= Bias_ucl),
           Coverage_ATE = (ATE_true >= ATE_lcl) & (ATE_true <= ATE_ucl),
           Fult = ifelse(status != "efficacy", 1,0) ,
           GP =  ifelse(power==1 & Sensitivity > GP_threshold  &Precision >  GP_threshold,  1,0) ,
           GP1 =  ifelse(power==1 & Accuracy > GP_threshold  ,  1,0) ,
           GP2 =  ifelse(power==1 & Precision >  GP_threshold, 1,0) ,
           GP3 =  ifelse(power==1 & Sensitivity >  GP_threshold, 1,0),
           GP_Acc =  ifelse(power==1 & Balanced_Acc >  Acc_threshold,  1,0) ,
           GP_F1 = ifelse(power == 1 & F1 > GP_F1_threshold, 1, 0)
    )  %>% filter(!is.na(id) ) 
  
  summary_tree_row <- colMeans(result_tree %>% dplyr::select(-status), na.rm = TRUE) %>%
    t() %>% as.data.frame() %>%
    mutate(eta = .env$eta / 100, RMSE = sqrt(MSE), RMSE_est = sqrt(MSE_est), RMSE_sel = sqrt(MSE_sel),
           n_completed = nrow(result_tree), n_stage2 = sum(!is.na(result_tree$rho_hat_stage2)),
           n_stage3 = sum(!is.na(result_tree$rho_hat_stage3)), n_ATE = sum(!is.na(result_tree$ATE)))
  
  result_tree %>%
    count(N_end, status) %>%
    group_by(N_end) %>%
    mutate(prop_within_Nend = n / sum(n)) %>%
    ungroup()
  
  result_sense_BART[[length(result_sense_BART) + 1]] <- summary_tree_row
}

final_result_BART <- do.call(rbind, result_sense_BART) %>% mutate(Model="BART")
final_result_BART 



final_combined <- rbind(final_result_BART,final_result_mBART)
final_combined %>% filter(eta == 0.8)

########## BHM result summary
result_sense_bhm <- list()
for (eta in c(60,65,70, 75, 80, 85, 90)) {
  pattern_bhm <- sprintf("^Alt1_BHM_eta%d_eff5_train3000_test3000_s[0-9]+_e[0-9]+\\.rds$", eta)
  
  files_bhm <- list.files(pattern = pattern_bhm, full.names = TRUE)
  if (!length(files_bhm)) stop("No matching results: ", pattern_bhm)
  list_of_bhm_lists <- lapply(files_bhm, readRDS)
  merged_bhm_list <- do.call(base::c, list_of_bhm_lists)
  result_bhm <- do.call(rbind, merged_bhm_list)
  stopifnot(!anyDuplicated(na.omit(result_bhm$id)))
  
  library(dplyr)
  result_bhm  <- result_bhm  %>% 
    mutate(Balanced_Acc = (Sensitivity + Specificity) / 2,
           F1 = 2 * TP / (2 * TP + FP + FN),
           Bias_ATE_overall = ATE - ATE_true,
           Bias_ATE_est = ATE - ATE_hatS,
           Bias_ATE_sel = ATE_hatS - ATE_true,
           Coverage = (0 >= Bias_lcl) & (0 <= Bias_ucl),
           Coverage_ATE = (ATE_true >= ATE_lcl) & (ATE_true <= ATE_ucl),
           Fult = ifelse(status != "efficacy", 1,0) ,
           GP =  ifelse(power==1 & Sensitivity > GP_threshold  &Precision >  GP_threshold,  1,0) ,
           GP1 =  ifelse(power==1 & Accuracy > GP_threshold  ,  1,0) ,
           GP2 =  ifelse(power==1 & Precision >  GP_threshold, 1,0) ,
           GP3 =  ifelse(power==1 & Sensitivity >  GP_threshold, 1,0),
           GP_Acc =  ifelse(power==1 & Balanced_Acc >  Acc_threshold,  1,0) ,
           GP_F1 = ifelse(power == 1 & F1 > GP_F1_threshold, 1, 0)
    )  %>% filter(!is.na(id) ) 
  
  summary_bhm_row <- colMeans(result_bhm %>% dplyr::select(-status), na.rm = TRUE) %>%
    t() %>% as.data.frame() %>%
    mutate(eta = .env$eta / 100, RMSE = sqrt(MSE), RMSE_est = sqrt(MSE_est), RMSE_sel = sqrt(MSE_sel),
           n_completed = nrow(result_bhm), n_stage2 = sum(!is.na(result_bhm$rho_hat_stage2)),
           n_stage3 = sum(!is.na(result_bhm$rho_hat_stage3)), n_ATE = sum(!is.na(result_bhm$ATE)))
  
  result_sense_bhm[[length(result_sense_bhm) + 1]] <- summary_bhm_row
}
final_result_bhm <- do.call(rbind, result_sense_bhm) %>% mutate(Model="BHM")
final_result_bhm

col_need <- c("P_true", "Bias","ATE_true","Bias_lcl", "Bias_ucl","SD","H_accuracy","Accuracy", "Precision", "Sensitivity","Specificity", "Balanced_Acc","F1","ATE","Bias_ATE_overall",
              "Bias_ATE_est", "Bias_ATE_sel", "power", "eta","AUC","N_end","Coverage","Coverage_ATE","Fult", "GP","GP1", "GP2","GP3","GP_Acc","GP_F1", "RMSE","RMSE_est","RMSE_sel",
              "runtime_min","S1_true_prop_enrolled", "S2_true_prop_enrolled","rho_hat_eligible","rho_hat_stage2","rho_hat_stage3",
              "n_completed", "n_stage2", "n_stage3", "n_ATE", "Model")
final_combined <- rbind(final_result_BART[,col_need],
                        final_result_mBART[,col_need],
                        final_result_bhm[,col_need])

final_combined %>% filter(eta==0.8)
setwd(result_outdir)
saveRDS(final_combined , "Alt1_c5_summary.rds")
