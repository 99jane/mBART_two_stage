library(dplyr)

outdir <- Sys.getenv("SCRATCH")
#scenarios <- c(paste0("Null", 1:3),paste0("Alt", 1:3))
scenarios <- c(paste0("Null", 1:3))
scenarios <- c(paste0("Alt", 1:3))
etas <- c(60, 65, 70, 75, 80, 85, 90)

GP_threshold <- 0.7
GP_F1_threshold <- 0.75
Acc_threshold <- 0.6
result_sense_bhm <- list()

for (scenario in scenarios) {
  sub_result_outdir <- file.path(outdir, "mBART_two_stage", scenario, "results", "subgroup")
  setwd(sub_result_outdir)
  scenario_dir <- file.path(outdir, scenario)
  for (eta in etas) {
    pattern_bhm <- sprintf(
      "%s_BHM_eta%d_eff1_train3000.*\\.rds$",
      scenario, eta
    )
    files_bhm <- list.files(
      pattern = pattern_bhm,
      full.names = TRUE
    )
    
    if (length(files_bhm) == 0L) {
      warning(sprintf("No files found: %s, eta=%d", scenario, eta))
      next
    }
    
    merged_bhm_list <- do.call(base::c, lapply(files_bhm, readRDS))
    result_bhm <- do.call(rbind, merged_bhm_list)
    
    result_bhm <- result_bhm %>%
      mutate(
        Balanced_Acc = (Sensitivity + Specificity) / 2,
        F1=  (2 * Precision * Sensitivity /(Precision + Sensitivity)),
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
        GP_Acc =  ifelse(power==1 & Balanced_Acc >  Acc_threshold,  1,0) ,
        GP_F1 =  ifelse(power==1 & 
                          (2 * Precision * Sensitivity /(Precision + Sensitivity)) >  GP_F1_threshold, 1,0)
      ) %>%
      filter(!is.na(id))
    
     
    RMSE     = sqrt(mean(result_mtree$MSE, na.rm = T))
    RMSE_est = sqrt(mean(result_mtree$MSE_est, na.rm = T))
    RMSE_sel = sqrt(mean(result_mtree$MSE_sel, na.rm = T))
    
    summary_bhm_row  <- colMeans(result_bhm%>%dplyr::select(-status)  ,na.rm = TRUE) %>%  as.data.frame() %>%  t() %>% 
      as.data.frame() %>%  
      mutate ( RMSE=RMSE, RMSE_est=RMSE_est, RMSE_sel=RMSE_sel )
    
    result_sense_bhm[[length(result_sense_bhm) + 1]] <- summary_bhm_row
  }
}

col_need <- c("P_true", "Bias","ATE_true","Bias_lcl", "Bias_ucl","SD","Accuracy", "Precision", "Sensitivity","Specificity", "Balanced_Acc","F1","ATE","Bias_ATE_overall",
              "Bias_ATE_est", "Bias_ATE_sel", "power", "eta","AUC","N_end","Coverage","Coverage_ATE","Fult", "GP","GP1", "GP2","GP3","GP_Acc","GP_F1", "RMSE","RMSE_est","RMSE_sel",
              "runtime_min","S1_true_prop_enrolled", "S2_true_prop_enrolled", "Model")


final_result_bhm <- bind_rows(result_sense_bhm)

# 每个 scenario × eta 应有一行；文件齐全时共 3 × 7 = 42 行
final_result_bhm %>% count(Scenario)
final_result_bhm %>% filter(eta == 0.80)
check <- final_result_bhm%>% filter(eta == 0.80)

saveRDS(final_result_bhm, "/scratch/jiayin99/mBART_two_stage/BHM_recal/BHM_Alt_eff1_summary.rds")
