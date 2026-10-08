library(dplyr)
# assume in SLURM use SCRATCH
outdir <- Sys.getenv("SCRATCH")

scenario_name <- "Harm"

# Construct your output directories
sub_result_outdir <- file.path(outdir, "mBART_two_stage", scenario_name, "results", "subgroup")
result_outdir     <- file.path(outdir, "mBART_two_stage", scenario_name, "results")

setwd(sub_result_outdir)

GP_threshold <- 0.7

result_sense <- list()

for (eta in c(60,65,70, 75, 80, 85, 90)) {
  pattern_mtree <- sprintf("Harm_mBART_eta%d_eff1_train4000.*\\.rds$", eta)
  
  files_mtree <- list.files(pattern = pattern_mtree, full.names = TRUE)
  list_of_mtree_lists <- lapply(files_mtree, readRDS)
  merged_mtree_list <- do.call(base::c, list_of_mtree_lists)
  result_mtree <- do.call(rbind, merged_mtree_list)
  
  result_mtree <- result_mtree %>% 
    mutate(Accuracy = ifelse(Accuracy==0, NA, Accuracy),
           Precision = ifelse(Precision==0, NA, Precision),
           Sensitivity= ifelse(Sensitivity==0, NA, Sensitivity),
           ATE= ifelse(ATE==0, NA,  ATE), ATE_lcl= ifelse(ATE_lcl==0, NA,  ATE_lcl), ATE_ucl= ifelse(ATE_ucl==0, NA,  ATE_ucl),
           Bias_ATE_overall = ifelse(ATE==0, NA,  ATE - ATE_true),
           Bias_ATE_est = ifelse(ATE==0, NA,  ATE - ATE_hatS),
           Bias_ATE_sel = ifelse(ATE==0, NA,  ATE_hatS - ATE_true),
           AUC= ifelse(AUC==0, NA,  AUC),
           Coverage = (0 >= Bias_lcl) & (0 <= Bias_ucl),
           Coverage_ATE = ifelse(ATE==0, NA,(ATE_true >= ATE_lcl) & (ATE_true <= ATE_ucl)),
           Fult = ifelse(status == "futility", 1,0) ,
           GP =  ifelse(power==1 & Sensitivity > GP_threshold  &Precision >  GP_threshold,  1,0) ,
           GP1 =  ifelse(power==1 & Accuracy > GP_threshold  ,  1,0) ,
           GP2 =  ifelse(power==1 & Precision >  GP_threshold, 1,0) ,
           GP3 =  ifelse(power==1 & Sensitivity >  GP_threshold, 1,0),
           GP_F1 =  ifelse(power==1 & 
                             (2 * Precision * Sensitivity /(Precision + Sensitivity)) >  GP_threshold, 1,0),
           RMSE = sqrt(MSE), RMSE_est = sqrt(MSE_est), RMSE_sel = sqrt(MSE_sel)
    )  %>% filter(!is.na(id)) 
  
  group_mtree <- result_mtree %>%
    count(N_end, status) %>%
    group_by(N_end) %>%
    mutate(prop_within_Nend = n / nrow( result_mtree )*100) %>%
    ungroup()
  group_mtree 
  
  summary_mtree_row <- colMeans(result_mtree%>%dplyr::select(-status)  ,na.rm = TRUE) %>% 
    as.data.frame() %>%   t() %>% as.data.frame()
  result_sense[[length(result_sense) + 1]] <- summary_mtree_row
}

final_result_mBART <- do.call(rbind, result_sense)%>% mutate(Model="mBART")
final_result_mBART




########## BART result summary
result_sense_BART <- list()
for (eta in c(60,65,70, 75, 80, 85, 90)) {
  pattern_tree <- sprintf("Harm_Tree_eta%d_eff5_train3000.*\\.rds$", eta)
  
  files_tree <- list.files(pattern = pattern_tree, full.names = TRUE)
  list_of_tree_lists <- lapply(files_tree, readRDS)
  merged_tree_list <- do.call(base::c, list_of_tree_lists)
  result_tree <- do.call(rbind, merged_tree_list)
  
  result_tree <- result_tree %>% 
    mutate(Accuracy = ifelse(Accuracy==0, NA, Accuracy),
           Precision = ifelse(Precision==0, NA, Precision),
           Sensitivity= ifelse(Sensitivity==0, NA, Sensitivity),
           ATE= ifelse(ATE==0, NA,  ATE), ATE_lcl= ifelse(ATE_lcl==0, NA,  ATE_lcl), ATE_ucl= ifelse(ATE_ucl==0, NA,  ATE_ucl),
           Bias_ATE_overall = ifelse(ATE==0, NA,  ATE - ATE_true),
           Bias_ATE_est = ifelse(ATE==0, NA,  ATE - ATE_hatS),
           Bias_ATE_sel = ifelse(ATE==0, NA,  ATE_hatS - ATE_true),
           AUC= ifelse(AUC==0, NA,  AUC),
           Coverage = (0 >= Bias_lcl) & (0 <= Bias_ucl),
           Coverage_ATE = ifelse(ATE==0, NA,(ATE_true >= ATE_lcl) & (ATE_true <= ATE_ucl)),
           Fult = ifelse(status == "futility", 1,0) ,
           GP =  ifelse(power==1 & Sensitivity > GP_threshold  &Precision >  GP_threshold,  1,0) ,
           GP1 =  ifelse(power==1 & Accuracy > GP_threshold  ,  1,0) ,
           GP2 =  ifelse(power==1 & Precision >  GP_threshold, 1,0) ,
           GP3 =  ifelse(power==1 & Sensitivity >  GP_threshold, 1,0),
           GP_F1 =  ifelse(power==1 & 
                             (2 * Precision * Sensitivity /(Precision + Sensitivity)) >  GP_threshold, 1,0),
           RMSE = sqrt(MSE), RMSE_est = sqrt(MSE_est), RMSE_sel = sqrt(MSE_sel)
    )  %>% filter(!is.na(id)) 
  
  summary_tree_row <- colMeans(result_tree%>%dplyr::select(-status)  ,na.rm = TRUE) %>% 
    as.data.frame() %>%   t() %>% as.data.frame() 
  
  group_tree <- result_tree %>%
    count(N_end, status) %>%
    group_by(N_end) %>%
    mutate(prop_within_Nend = n / nrow( result_tree )) %>%
    ungroup()
  
  group_tree 
  result_sense_BART[[length(result_sense_BART) + 1]] <- summary_tree_row
}

final_result_BART <- do.call(rbind, result_sense_BART) %>% mutate(Model="BART")
final_result_BART 



final_combined <- rbind(final_result_BART,final_result_mBART)
final_combined %>% filter(eta == 0.8)

########## BHM result summary
result_sense_bhm <- list()
for (eta in c(60,65,70, 75, 80, 85, 90)) {
  pattern_bhm <- sprintf("Harm_BHM_eta%d_eff1_train3000.*\\.rds$", eta)
  
  files_bhm <- list.files(pattern = pattern_bhm, full.names = TRUE)
  list_of_bhm_lists <- lapply(files_bhm, readRDS)
  merged_bhm_list <- do.call(base::c, list_of_bhm_lists)
  result_bhm <- do.call(rbind, merged_bhm_list)
  
  library(dplyr)
  result_bhm  <- result_bhm  %>% 
    mutate(Accuracy = ifelse(Accuracy==0, NA, Accuracy),
           Precision = ifelse(Precision==0, NA, Precision),
           Sensitivity= ifelse(Sensitivity==0, NA, Sensitivity),
           ATE= ifelse(ATE==0, NA,  ATE), ATE_lcl= ifelse(ATE_lcl==0, NA,  ATE_lcl), ATE_ucl= ifelse(ATE_ucl==0, NA,  ATE_ucl),
           Bias_ATE_overall = ifelse(ATE==0, NA,  ATE - ATE_true),
           Bias_ATE_est = ifelse(ATE==0, NA,  ATE - ATE_hatS),
           Bias_ATE_sel = ifelse(ATE==0, NA,  ATE_hatS - ATE_true),
           AUC= ifelse(AUC==0, NA,  AUC),
           Coverage = (0 >= Bias_lcl) & (0 <= Bias_ucl),
           Coverage_ATE = ifelse(ATE==0, NA,(ATE_true >= ATE_lcl) & (ATE_true <= ATE_ucl)),
           Fult = ifelse(status == "futility", 1,0) ,
           GP =  ifelse(power==1 & Sensitivity > GP_threshold  &Precision >  GP_threshold,  1,0) ,
           GP1 =  ifelse(power==1 & Accuracy > GP_threshold  ,  1,0) ,
           GP2 =  ifelse(power==1 & Precision >  GP_threshold, 1,0) ,
           GP3 =  ifelse(power==1 & Sensitivity >  GP_threshold, 1,0),
           GP_F1 =  ifelse(power==1 & 
                             (2 * Precision * Sensitivity /(Precision + Sensitivity)) >  GP_threshold, 1,0),
           RMSE = sqrt(MSE), RMSE_est = sqrt(MSE_est), RMSE_sel = sqrt(MSE_sel)
    )  %>% filter(!is.na(id)) 
  
  group_bhm <- result_bhm %>%
    count(N_end, status) %>%
    group_by(N_end) %>%
    mutate(prop_within_Nend = n / nrow( result_bhm )) %>%
    ungroup()
  
  group_bhm
  
  summary_bhm_row <- colMeans(result_bhm%>%dplyr::select(-status)  ,na.rm = TRUE) %>% 
    as.data.frame() %>%   t() %>% as.data.frame() 
  
  result_sense_bhm[[length(result_sense_bhm) + 1]] <- summary_bhm_row
}
final_result_bhm <- do.call(rbind, result_sense_bhm) %>% mutate(Model="BHM")
final_result_bhm

col_need <- c("P_true", "H_accuracy", "H_precision", "H_sensitivity","H_specificity","H_AUC", "power", "eta","N_end", "runtime_min", "Model")
final_combined <- rbind(final_result_BART[,col_need],
                        final_result_mBART[,col_need],
                        final_result_bhm[,col_need])

final_combined %>% filter(eta==0.8)
setwd(result_outdir)
saveRDS(final_combined , "Harm_c5_summary.rds")
