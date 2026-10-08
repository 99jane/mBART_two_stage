library(dplyr)
library(ggplot2)

result1 <- readRDS("/scratch/jiayin99/mBART_two_stage/Alt1/results/Alt1_c5_summary.rds") %>%   mutate (Scenario = "DGP1", effc = 5)

result2 <- readRDS("/scratch/jiayin99/mBART_two_stage/Alt2/results/Alt2_c5_summary.rds") %>%   mutate (Scenario = "DGP2", effc = 5)

result3 <- readRDS("/scratch/jiayin99/mBART_two_stage/Alt3/results/Alt3_c5_summary.rds") %>%   mutate (Scenario = "DGP3", effc = 5)

Null1 <- readRDS("/scratch/jiayin99/mBART_two_stage/Null1/results/Null1_c5_summary.rds") %>%   mutate (Scenario = "DGP1", effc = 5)

Null2 <- readRDS("/scratch/jiayin99/mBART_two_stage/Null2/results/Null2_c5_summary.rds") %>%   mutate (Scenario = "DGP2", effc = 5)

Null3 <- readRDS("/scratch/jiayin99/mBART_two_stage/Null3/results/Null3_c5_summary.rds") %>%   mutate (Scenario = "DGP3", effc = 5)

Null_combined <- as.data.frame(rbind(Null1, Null2,Null3))%>% rename(FWTE = power) %>% 
  select(Model, eta, effc, Scenario, FWTE)

Power_combined <- as.data.frame(bind_rows(result1, result2, result3))

result_combined <- Power_combined %>%
  full_join(Null_combined, by = c("eta", "effc","Model","Scenario")) %>% 
  relocate(Model, eta, effc, FWTE)


setwd("/scratch/jiayin99/mBART_two_stage/")
write.csv(result_combined, file = "Simulation_summary.csv")


library(dplyr)
library(tidyr)

table1_dat <- result_combined %>%
  filter(eta == 0.8, effc == 5) %>%
  
  # 控制最终 column 的顺序
  mutate(
    Scenario = factor(
      Scenario,
      levels = c("DGP1", "DGP2", "DGP3")
    ),
    Model = factor(
      Model,
      levels = c("BART", "mBART", "BHM")
    )
  ) %>%
  # 只留下 Table 2 要展示的指标
  select( Scenario, Model, Accuracy, Precision, Sensitivity,Specificity, Bias_ATE_overall, Bias_ATE_est, Bias_ATE_sel, 
          AUC, FWTE,power, GP, GP1, GP2, GP3,GP_Acc, GP_F1, N_end, RMSE, RMSE_est,   RMSE_sel, runtime_min, S2_true_prop_enrolled,
          Coverage, Coverage_ATE
  ) %>%
  
  # 把 metric 从 column 变成 row
  pivot_longer( cols = -c(Scenario, Model), names_to = "Metric",values_to = "Value") %>%
  
  # 把 Scenario × Model 重新变成 column
  tidyr::pivot_wider(
    names_from = c(Scenario, Model),
    values_from = Value,
    names_sep = "_"
  )



check <- table1_dat


# Table 1
result_combined %>% 
  filter( eta==0.80) %>% dplyr::select(eta, Model,Scenario, FWTE,power)


#Table 2
result_combined %>% filter(eta==0.80 ) %>% distinct() %>% 
  dplyr::select(Model,Scenario, Bias_ATE_overall, Bias_ATE_est, Bias_ATE_sel ,RMSE,RMSE_est,RMSE_sel) %>% t()


result_combined %>% filter(eta==0.80 ) %>% distinct() 

Harm <- readRDS("/scratch/jiayin99/mBART_two_stage/Harm/results/Harm_c5_summary.rds") %>%   mutate (Scenario = "Harm", effc = 5)










result_combined%>% 
  filter( eta==0.80) 











