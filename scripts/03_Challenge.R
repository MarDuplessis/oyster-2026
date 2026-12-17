# ==============================================================================
# 03_disease_challenge_survival.R
# Merges resazurin + growth data with Vibrio aestuarianus challenge trial data,
# fits Kaplan-Meier curves and Cox proportional hazards models, checks PH
# assumptions, and exports survival figures and hazard-ratio tables.
# ==============================================================================

library(tidyverse)
library(survival)
library(survminer)
library(broom)
library(emmeans)

options(contrasts = c("contr.sum", "contr.poly"))

dir.create("output/tables",  recursive = TRUE, showWarnings = FALSE)
dir.create("output/figures", recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------------------------
# 1. Import & Merge Datasets
# ------------------------------------------------------------------------------
df_merged <- readRDS("output/rds/resazurin_growth_merged.rds")
challenge <- read.csv("data/Challenge_Va_2026.csv")

df_challenge <- inner_join(df_merged, challenge, by = "Tag") %>%
  mutate(status = as.numeric(status))

cat("Individuals in merged resazurin/growth data:", nrow(df_merged), "\n")
cat("Individuals in challenge data:              ", nrow(challenge), "\n")
cat("Matched individuals:                        ", nrow(df_challenge), "\n")

# ------------------------------------------------------------------------------
# 2. Kaplan-Meier Survival Curves
# ------------------------------------------------------------------------------
km_cross <- survfit(Surv(day_death, status) ~ Cross_type, data = df_challenge)

plot_km_cross <- ggsurvplot(
  km_cross,
  data       = df_challenge,
  pval       = TRUE,
  conf.int   = TRUE,
  risk.table = TRUE,
  title      = "Kaplan-Meier Survival by Cross Type",
  xlab       = "Time (Days)",
  ylab       = "Survival Probability",
  palette    = c("steelblue", "coral"),
  ggtheme    = theme_classic(base_size = 11)
)
print(plot_km_cross)

# Use tiff() device so ggsurvplot preserves the risk table
tiff("output/figures/KM_Survival_CrossType.tiff",
     width = 16, height = 14, units = "cm", res = 600, compression = "lzw")
print(plot_km_cross, newpage = FALSE)
dev.off()

km_family <- survfit(Surv(day_death, status) ~ Family, data = df_challenge)

plot_km_family <- ggsurvplot(
  km_family,
  data     = df_challenge,
  pval     = TRUE,
  conf.int = FALSE,
  title    = "Kaplan-Meier Survival by Family",
  xlab     = "Time (Days)",
  ylab     = "Survival Probability",
  legend   = "right",
  ggtheme  = theme_classic(base_size = 11)
)
print(plot_km_family)

ggsave("output/figures/KM_Survival_Family.tiff", plot_km_family$plot,
       width = 16, height = 11, units = "cm", dpi = 600, compression = "lzw")

# ------------------------------------------------------------------------------
# 3. Cox Proportional Hazards — Model A: Cross Type
# ------------------------------------------------------------------------------
clean_cross <- df_challenge %>%
  drop_na(day_death, status, log_AUC_norm, Wt_sick, ADGR, Cross_type) %>%
  mutate(ADGR_scaled = ADGR * 100) %>% # HR per 0.01 g/day increase
  droplevels() %>%
  as.data.frame()

cox_cross <- coxph(
  Surv(day_death, status) ~ log_AUC_norm + Wt_sick + ADGR_scaled + Cross_type,
  data = clean_cross
)
cat("\n=== COX MODEL: CROSS TYPE ===\n")
summary(cox_cross)

cox_cross_tidy <- tidy(cox_cross, exponentiate = TRUE, conf.int = TRUE)
write_csv(cox_cross_tidy, "output/tables/Cox_CrossType_HR.csv")

plot_cox_cross <- ggplot(cox_cross_tidy, aes(x = estimate, y = term)) +
  geom_point(size = 3, color = "steelblue") +
  geom_errorbarh(aes(xmin = conf.low, xmax = conf.high), height = 0.2) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "black") +
  labs(
    title    = "Hazard Ratios: Cross Type Model",
    subtitle = "HR > 1 indicates increased mortality risk; HR < 1 indicates protective effect",
    x        = "Hazard Ratio (95% CI)",
    y        = "Predictor"
  ) +
  theme_classic(base_size = 11)

print(plot_cox_cross)
ggsave("output/figures/Cox_Forest_CrossType.tiff", plot_cox_cross,
       width = 15, height = 10, units = "cm", dpi = 600, compression = "lzw")

# ------------------------------------------------------------------------------
# 4. Cox Proportional Hazards — Model B: Family
# ------------------------------------------------------------------------------
clean_family <- df_challenge %>%
  drop_na(day_death, status, log_AUC_norm, Wt_sick, ADGR, Family) %>%
  mutate(ADGR_scaled = ADGR * 100) %>%
  droplevels() %>%
  as.data.frame()

cox_family <- coxph(
  Surv(day_death, status) ~ log_AUC_norm + Wt_sick + ADGR_scaled + Family,
  data = clean_family
)
cat("\n=== COX MODEL: FAMILY ===\n")
summary(cox_family)
anova(cox_family)

cox_family_tidy <- tidy(cox_family, exponentiate = TRUE, conf.int = TRUE)
write_csv(cox_family_tidy, "output/tables/Cox_Family_HR.csv")

plot_cox_family <- ggplot(cox_family_tidy, aes(x = estimate, y = term)) +
  geom_point(size = 3, color = "coral") +
  geom_errorbarh(aes(xmin = conf.low, xmax = conf.high), height = 0.2) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "black") +
  labs(
    title    = "Hazard Ratios: Family Model",
    subtitle = "HR > 1 indicates increased mortality risk; HR < 1 indicates protective effect",
    x        = "Hazard Ratio (95% CI)",
    y        = "Predictor"
  ) +
  theme_classic(base_size = 11)

print(plot_cox_family)
ggsave("output/figures/Cox_Forest_Family.tiff", plot_cox_family,
       width = 15, height = 11, units = "cm", dpi = 600, compression = "lzw")

# ------------------------------------------------------------------------------
# 5. Proportional Hazards Assumption Diagnostics (Schoenfeld Residuals)
# ------------------------------------------------------------------------------
ph_test_cross <- cox.zph(cox_cross)
cat("\n=== PROPORTIONAL HAZARDS TEST (CROSS TYPE) ===\n")
print(ph_test_cross)
print(ggcoxzph(ph_test_cross))

ph_test_family <- cox.zph(cox_family)
cat("\n=== PROPORTIONAL HAZARDS TEST (FAMILY) ===\n")
print(ph_test_family)
print(ggcoxzph(ph_test_family))

# ------------------------------------------------------------------------------
# 6. Pairwise Family Comparisons & Estimated Log-Hazard Plot
# ------------------------------------------------------------------------------
emm_family <- emmeans(cox_family, ~ Family)
cat("\n=== PAIRWISE FAMILY COMPARISONS (Tukey Adjusted) ===\n")
print(pairs(emm_family, adjust = "tukey"))

plot_emm_family <- as.data.frame(emm_family) %>%
  ggplot(aes(x = reorder(Family, emmean), y = emmean)) +
  geom_point(size = 3, color = "darkred") +
  geom_errorbar(aes(ymin = asymp.LCL, ymax = asymp.UCL), width = 0.2) +
  labs(
    title    = "Estimated Mortality Risk by Family",
    subtitle = "Lower values = better survival (adjusted for weight, metabolism, and ADGR)",
    x        = "Family",
    y        = "Estimated Log Hazard"
  ) +
  theme_classic(base_size = 11)

print(plot_emm_family)
ggsave("output/figures/Cox_EMM_Risk_by_Family.tiff", plot_emm_family,
       width = 14, height = 10, units = "cm", dpi = 600, compression = "lzw")

# ------------------------------------------------------------------------------
# 7. Predicted Risk Across Weight & Genetic Line
# ------------------------------------------------------------------------------
grid_data <- expand.grid(
  Wt_sick      = seq(min(clean_family$Wt_sick), max(clean_family$Wt_sick), length.out = 100),
  Family       = unique(clean_family$Family),
  log_AUC_norm = mean(clean_family$log_AUC_norm),
  ADGR_scaled  = mean(clean_family$ADGR_scaled)
)
grid_data$Predicted_Risk <- predict(cox_family, newdata = grid_data, type = "lp")

plot_risk_weight <- ggplot(grid_data, aes(x = Wt_sick, y = Predicted_Risk, color = Family)) +
  geom_line(linewidth = 1.2) +
  labs(
    title    = "Mortality Risk by Oyster Weight and Genetic Line",
    subtitle = "Upward slope = size penalty | Vertical spacing = genetic resistance",
    x        = "Weight at Time of Infection (g)",
    y        = "Relative Risk Score (Predicted Log Hazard)",
    color    = "Family"
  ) +
  theme_classic(base_size = 11) +
  theme(
    legend.position = "right",
    plot.title      = element_text(size = 14, face = "bold"),
    axis.title      = element_text(size = 12)
  )

print(plot_risk_weight)
ggsave("output/figures/Cox_PredictedRisk_Weight_Family.tiff", plot_risk_weight,
       width = 16, height = 11, units = "cm", dpi = 600, compression = "lzw")
