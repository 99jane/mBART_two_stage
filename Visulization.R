library(tidyverse)
library(patchwork)

# =========================================================
# 1. Global settings: fixed order and fixed color mapping
# =========================================================

model_levels <- c("BART", "mBART", "BHM")
scenario_levels <- c("DGP1", "DGP2", "DGP3")
effc_levels <- c("effc = 5")

# Fixed colors for methods (keep consistent across all slides)
model_cols <- c(
  "BART"  = "#F8766D",
  "mBART" = "#00BA38",
  "BHM"   = "#619CFF"
)

# Fixed colors for efficacy thresholds (used only in difference plot)
effc_cols <- c(
  "effc = 5" = "#F8766D",
  "effc = 2" = "#00BA38",
  "effc = 3" = "#619CFF"
)

my_theme <- theme_bw(base_size = 13) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5),
    plot.subtitle = element_text(hjust = 0.5),
    strip.text = element_text(face = "bold"),
    legend.position = "bottom",
    legend.title = element_text(face = "bold"),
    panel.grid.minor = element_blank()
  )

my_guides <- guides(
  color = guide_legend(order = 1),
  fill = guide_legend(order = 1),
  linetype = guide_legend(order = 2),
  shape = guide_legend(order = 3)
)

my_linetype_scale <- scale_linetype_manual(
  values = c(
    "Strict"   = "dashed",
    "Flexible" = "solid"
  ),
  breaks = c("Strict", "Flexible")
)
# =========================================================
# 2. Read and clean data
# =========================================================

dat <- read.csv("/scratch/jiayin99/mBART_two_stage/Simulation_summary.csv") %>%
  dplyr::select(-matches("^Unnamed")) %>%
  mutate(
    Model = factor(trimws(Model), levels = model_levels),
    Scenario = factor(trimws(Scenario), levels = scenario_levels),
    effc = factor(effc, levels = c(5), labels = effc_levels),
    eta = as.numeric(eta)
  )


# =========================================================
# 3. Figure 1: FWTE and Power across eta
# =========================================================

fig1_dat <- dat %>%
  dplyr::select(Model, Scenario, eta, effc, FWTE, power) %>%
  pivot_longer(
    cols = c(FWTE, power),
    names_to = "Metric",
    values_to = "Value"
  ) %>%
  mutate(
    Metric = factor(Metric, levels = c("FWTE", "power"))
  )%>%
  mutate(
    Metric = recode(
      Metric,
      "power" = "Power",
      "FWTE"  = "Overall Type I error"
    ),
    
    Scenario = recode(
      Scenario,
      "DGP1" = "Data Generating Process 1",
      "DGP2" = "Data Generating Process 2",
      "DGP3" = "Data Generating Process 3"
    )
  )

fig1 <- ggplot(
  fig1_dat,
  aes(
    x = eta,
    y = Value,
    color = Model,
    group = interaction(Model, effc)
  )
) +
  geom_line(linewidth = 1.1) +
  geom_point(size = 2.4) +
  facet_grid(Metric ~ Scenario, scales = "free_y") +
  geom_hline(
    data = fig1_dat %>% filter(Metric == "Overall Type I error"),
    aes(yintercept = 0.05),
    linetype = "dashed",
    color = "black",
    linewidth = 0.7,
    inherit.aes = FALSE
  ) +
  scale_color_manual(values = model_cols, drop = FALSE) +
  scale_x_continuous(breaks = sort(unique(dat$eta))) +
  labs(
    x = expression(eta),
    y = NULL,
    color = "Model",
    linetype = "Efficacy threshold"
  ) +
  my_theme +
  my_guides + my_linetype_scale +
  theme(
    legend.position = "bottom",
    strip.text = element_text(size = 13, face = "bold"),
    axis.text = element_text(size = 11),
    axis.title = element_text(size = 12),
    legend.title = element_text(size = 11),
    legend.text = element_text(size = 10),
    legend.key.width = unit(1.5, "cm"),
    panel.spacing = unit(0.8, "lines")
  )

fig1

# =========================================================
# 5. Figure 2: Subgroup Identification Performance across eta
# =========================================================

fig2_dat <- dat %>%
  dplyr::select(Model, Scenario, eta, effc, Accuracy, Precision, Sensitivity, AUC) %>%
  pivot_longer(
    cols = c(Accuracy, Precision, Sensitivity, AUC),
    names_to = "Metric",
    values_to = "Value"
  ) %>%
  mutate(
    Metric = factor(
      Metric,
      levels = c("accuracy", "Precision", "Sensitivity", "AUC")
    )
  )%>%
  mutate(
   Scenario = recode(
      Scenario,
      "DGP1" = "Data Generating Process 1",
      "DGP2" = "Data Generating Process 2",
      "DGP3" = "Data Generating Process 3"
    )
  )

fig2 <- ggplot(
  fig2_dat,
  aes(
    x = eta,
    y = Value,
    color = Model,
    group = interaction(Model, effc)
  )
) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 2) +
  facet_grid(Metric ~ Scenario, scales = "free_y") +
  scale_color_manual(values = model_cols, drop = FALSE) +
  scale_x_continuous(breaks = sort(unique(dat$eta))) +
  labs(
    #title = "Subgroup Identification Performance Across eta",
    x = expression(eta),
    y = NULL,
    color = "Model",
    linetype = "Efficacy threshold"
  ) +
  my_theme +
  my_guides+my_linetype_scale +
  theme(
    legend.position = "bottom",
    strip.text = element_text(size = 13, face = "bold"),
    axis.text = element_text(size = 11),
    axis.title = element_text(size = 12),
    legend.title = element_text(size = 11),
    legend.text = element_text(size = 10),
    legend.key.width = unit(1.5, "cm"),
    panel.spacing = unit(0.8, "lines")
  )

fig2

# =========================================================
# 6. Figure 4: mBART - BART Differences across eta
# =========================================================

dat_diff <- dat %>%
  filter(Model %in% c("BART", "mBART")) %>%
  group_by(Scenario, effc, eta, Model) %>%
  summarise(
    power = mean(power),
    accuracy = mean(accuracy),
    Precision = mean(Precision),
    Sensitivity = mean(Sensitivity),
    AUC = mean(AUC),
    GP1 = mean(GP1),
    GP2 = mean(GP2),
    GP3 = mean(GP3),
    .groups = "drop"
  ) %>% pivot_wider(
    names_from = Model,
    values_from = c(power, accuracy, Precision, Sensitivity, AUC, GP1, GP2, GP3)
  ) %>%
  mutate(
    d_power       = power_mBART - power_BART,
    d_accuracy    = accuracy_mBART - accuracy_BART,
    d_Precision   = Precision_mBART - Precision_BART,
    d_Sensitivity = Sensitivity_mBART - Sensitivity_BART,
    d_AUC         = AUC_mBART - AUC_BART,
    d_GP1         = GP1_mBART - GP1_BART,
    d_GP2         = GP2_mBART - GP2_BART,
    d_GP3         = GP3_mBART - GP3_BART
  )

plot_dat_diff <- dat_diff %>%
  dplyr::select(
    Scenario, eta, effc,
    d_power, d_accuracy, d_Precision, d_Sensitivity, d_AUC
  ) %>%
  pivot_longer(
    cols = starts_with("d_"),
    names_to = "Metric",
    values_to = "Difference"
  ) %>%
  mutate(
    Metric = factor(
      Metric,
      levels = c("d_power", "d_accuracy", "d_Precision", "d_Sensitivity", "d_AUC"),
      labels = c("Power", "Accuracy", "Precision", "Sensitivity", "AUC")
    )
  )

fig4 <- ggplot(
  plot_dat_diff, #%>% filter(effc!="effc = 3"),
  aes(x = eta, y = Difference, color = effc, group = effc)
) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "black") +
  geom_line(linewidth = 0.9) +
  geom_point(size = 2) +
  facet_grid(Metric ~ Scenario, scales = "free_y") +
  scale_color_manual(values = effc_cols, drop = FALSE) +
  scale_x_continuous(breaks = sort(unique(dat$eta))) +
  labs(
    title = "mBART - BART Differences Across eta",
    x = expression(eta),
    y = "Difference (mBART - BART)",
    color = "Efficacy threshold"
  ) +
  my_theme +my_linetype_scale +
  guides(color = guide_legend(order = 1))+
  theme(
    legend.position = "bottom",
    strip.text = element_text(size = 13, face = "bold"),
    axis.text = element_text(size = 11),
    axis.title = element_text(size = 12),
    legend.title = element_text(size = 11),
    legend.text = element_text(size = 10),
    legend.key.width = unit(1.5, "cm"),
    panel.spacing = unit(0.8, "lines")
  )

fig4

# =========================================================
# 7. Figure 5: Generalized Power across eta
# =========================================================

fig5_dat <- dat %>%
  dplyr::select(Model, Scenario, eta, effc, GP1, GP2, GP3) %>%
  pivot_longer(
    cols = c(GP1, GP2, GP3,GP_F1),
    names_to = "Metric",
    values_to = "Value"
  ) %>%
  mutate(
    Metric = factor(Metric, levels = c("GP1", "GP2", "GP3"))
  )%>%
  mutate(
    effc = recode(
      effc,
      "effc = 1" = "Strict",
      "effc = 2" = "Flexible"   
    ),
    
    Scenario = recode(
      Scenario,
      "DGP1" = "Data Generating Process 1",
      "DGP2" = "Data Generating Process 2",
      "DGP3" = "Data Generating Process 3"
    ),
    Metric = recode(
      Metric,
      "GP1" = "GP Accuracy",
      "GP2" = "GP Precision",
      "GP3" = "GP Sensitivity"   
    ),
  )

fig5 <- ggplot(
  fig5_dat,
  aes(
    x = eta,
    y = Value,
    color = Model,
    linetype = effc,
    group = interaction(Model, effc)
  )
) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 2) +
  facet_grid(Metric ~ Scenario, scales = "free_y") +
  scale_color_manual(values = model_cols, drop = FALSE) +
  scale_x_continuous(breaks = sort(unique(dat$eta))) +
  labs(
    #title = expression("Generalized Power Performance Across " * eta),
    x = expression(eta),
    y = NULL,
    color = "Model",
    linetype = "Efficacy threshold"
  ) +
  my_theme +
  my_guides+my_linetype_scale +
  theme(
    legend.position = "bottom",
    strip.text = element_text(size = 13, face = "bold"),
    axis.text = element_text(size = 11),
    axis.title = element_text(size = 12),
    legend.title = element_text(size = 11),
    legend.text = element_text(size = 10),
    legend.key.width = unit(1.5, "cm"),
    panel.spacing = unit(0.8, "lines")
  )

fig5


library(patchwork)

combined_plot <- fig2+ fig5 +
  plot_layout(ncol = 2, guides = "collect") &
  theme(legend.position = "top")

combined_plot

