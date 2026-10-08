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

for (c in c(1,2,3,4)) {
  pattern_mtree <- sprintf("Harm_null_mBART_eta80_eff%d_train3000.*\\.rds$", c)
  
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
           effc = c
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




result_sense <- list()

for (c in c(1,2,3,4)) {
  pattern_tree <- sprintf("Harm_Tree_eta80_eff%d_train3000.*\\.rds$", c)
  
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
           effc = c
    )  %>% filter(!is.na(id)) 
  
  group_tree <- result_tree %>%
    count(N_end, status) %>%
    group_by(N_end) %>%
    mutate(prop_within_Nend = n / nrow( result_tree )*100) %>%
    ungroup()
  group_tree 
  
  summary_tree_row <- colMeans(result_tree%>%dplyr::select(-status)  ,na.rm = TRUE) %>% 
    as.data.frame() %>%   t() %>% as.data.frame()
  result_sense[[length(result_sense) + 1]] <- summary_tree_row
}

final_result_Tree <- do.call(rbind, result_sense)%>% mutate(Model="mBART")
final_result_Tree





result_sense <- list()

for (c in c(1,2,3,4)) {
  pattern_BHM <- sprintf("Harm_null_BHM_eta80_eff%d_train3000.*\\.rds$", c)
  
  files_BHM <- list.files(pattern = pattern_BHM, full.names = TRUE)
  list_of_BHM_lists <- lapply(files_BHM, readRDS)
  merged_BHM_list <- do.call(base::c, list_of_BHM_lists)
  result_BHM <- do.call(rbind, merged_BHM_list)
  
  result_BHM <- result_BHM %>% 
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
           effc = c
    )  %>% filter(!is.na(id)) 
  
  group_BHM <- result_BHM %>%
    count(N_end, status) %>%
    group_by(N_end) %>%
    mutate(prop_within_Nend = n / nrow( result_BHM )*100) %>%
    ungroup()
  group_BHM 
  
  summary_BHM_row <- colMeans(result_BHM%>%dplyr::select(-status)  ,na.rm = TRUE) %>% 
    as.data.frame() %>%   t() %>% as.data.frame()
  result_sense[[length(result_sense) + 1]] <- summary_BHM_row
}

final_result_BHM <- do.call(rbind, result_sense)%>% mutate(Model="mBART")
final_result_BHM
