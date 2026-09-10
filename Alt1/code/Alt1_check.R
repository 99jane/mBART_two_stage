tapply(
  phi_stage2,
  train_stage2$S,
  quantile,
  probs = c(0, 0.1, 0.25, 0.5, 0.75, 0.9, 1)
)

plot_df <- data.frame(
  phi = phi_stage2,
  S = factor( train_stage2$S)
)

ggplot(plot_df, aes(phi, fill = S)) +
  geom_density(alpha = 0.4) +
  geom_vline(xintercept = eta, colour = "red", linetype = 2)





tapply(
  phi_External_benefit,
  dat_external$S,
  quantile,
  probs = c(0, 0.1, 0.25, 0.5, 0.75, 0.9, 1)
)

plot_df <- data.frame(
  phi = phi_External_benefit,
  S = factor(dat_external$S)
)

ggplot(plot_df, aes(phi, fill = S)) +
  geom_density(alpha = 0.4) +
  geom_vline(xintercept = eta, colour = "red", linetype = 2)






evaluate_eta <- function(eta_value) {
  truth <- dat_external$S == 1
  
  selected <-
    phi_External_benefit >= eta_value
  
  sensitivity <- mean(selected[truth])
  specificity <- mean(!selected[!truth])
  
  precision <- if (sum(selected) == 0L) {
    NA_real_
  } else {
    mean(truth[selected])
  }
  
  c(
    eta = eta_value,
    selected_rate = mean(selected),
    sensitivity = sensitivity,
    specificity = specificity,
    precision = precision,
    accuracy = mean(selected == truth),
    balanced_accuracy = mean(c(sensitivity, specificity))
  )
}

eta_diagnostic <- t(
  sapply(
    c(0.75, 0.80, 0.85, 0.90, 0.95),
    evaluate_eta
  )
)

round(eta_diagnostic, 3)


pte_mean_external <- colMeans(PTE_External)

auc_phi <- pROC::auc(
  pROC::roc(
    dat_external$S,
    phi_External_benefit,
    direction = "<"
  )
)

auc_pte_mean <- pROC::auc(
  pROC::roc(
    dat_external$S,
    pte_mean_external,
    direction = "<"
  )
)

c(
  AUC_phi = as.numeric(auc_phi),
  AUC_mean_PTE = as.numeric(auc_pte_mean)
)


check_x4 <- data.frame(
  X4 = dat_external$X4,
  true_S = factor(dat_external$S),
  pte_mean = colMeans(PTE_External),
  phi = phi_External_benefit
)

ggplot(check_x4, aes(X4, pte_mean, colour = true_S)) +
  geom_point(alpha = 0.3) +
  geom_smooth(se = FALSE) +
  geom_vline(
    xintercept = qnorm(0.6),
    linetype = 2
  )

pte_summary <- data.frame(
  S = dat_external$S,
  pte_mean = colMeans(PTE_External),
  pte_sd = apply(PTE_External, 2, sd),
  phi = phi_External_benefit
)

pte_summary |>
  dplyr::group_by(S) |>
  dplyr::summarise(
    mean_pte = mean(pte_mean),
    median_pte = median(pte_mean),
    mean_posterior_sd = mean(pte_sd),
    mean_phi = mean(phi)
  )



#### check whther sample has good performance

train_stage2 |>
  dplyr::group_by(S) |>
  dplyr::summarise(
    n = dplyr::n(),
    n_control = sum(Trt == 0),
    n_treatment = sum(Trt == 1),
    
    observed_PTE_D =
      mean(D[Trt == 0]) -
      mean(D[Trt == 1]),
    
    observed_PTE_Y =
      mean(Y[Trt == 1]) -
      mean(Y[Trt == 0]),
    
    true_PTE = mean(ate_true)
  )
