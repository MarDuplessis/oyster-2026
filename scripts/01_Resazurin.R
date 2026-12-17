# ==============================================================================
# 01_resazurin_metabolism.R
# Blank-corrected trapezoid AUC, weight/time normalization, Family & Cross-type
# linear mixed models, and metabolic rate figures.
# ==============================================================================

library(tidyverse)
library(lme4)
library(lmerTest)
library(DescTools)
library(emmeans)

options(contrasts = c("contr.sum", "contr.poly"))

dir.create("output/rds",     recursive = TRUE, showWarnings = FALSE)
dir.create("output/tables",  recursive = TRUE, showWarnings = FALSE)
dir.create("output/figures", recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------------------------
# 1. Helper Function: LMM Visual Diagnostics
# ------------------------------------------------------------------------------
check_lmm_diagnostics <- function(model, label) {
  cat("\n--- Diagnostics:", label, "---\n")
  cat("Singular fit:", isSingular(model), "\n")
  par(mfrow = c(1, 2))
  qqnorm(resid(model), main = paste(label, "- Residual QQ"))
  qqline(resid(model))
  plot(fitted(model), resid(model),
       xlab = "Fitted", ylab = "Residuals", main = paste(label, "- Resid vs Fitted"))
  abline(h = 0, lty = 2, col = "grey50")
  par(mfrow = c(1, 1))
}

# ------------------------------------------------------------------------------
# 2. Import, Blank-Correct & Calculate Normalized AUC
# ------------------------------------------------------------------------------
# Family mapping: Het x Het = 1, 2, 11, 12 | Hom x Hom = 5, 6, 7, 8
# Note: Run 1 used 8 mL, all other runs used 9 mL (accounted for by 1 | Run)
df_resaz <- read.csv("data/Resazurin.csv") %>%
  mutate(
    Family = factor(Family),
    Run    = factor(Run),
    Cross_type = case_when(
      Family %in% c("1", "2", "11", "12") ~ "Ref/Alt x Ref/Alt",
      Family %in% c("5", "6", "7", "8")   ~ "Ref/Ref x Ref/Ref",
      TRUE ~ NA_character_
    ),
    Cross_type = factor(Cross_type),
    
    # Subtract the plate blank RFU from each animal's RFU at each timepoint
    # Blank is from the same plate and same timepoint
    T1_corrected = T1_rfu - t1_Blank,
    T2_corrected = T2_rfu - t2_Blank,
    T3_corrected = T3_rfu - t3_Blank,
    T4_corrected = T4_rfu - t4_Blank
  ) %>%
  rowwise() %>%
  # Using the trapezoid rule with real timepoints per individual, calculated AUC
  mutate(
    AUC = AUC(
      x      = c(t1_hrs, t2_hrs, t3_hrs, t4_hrs),
      y      = c(T1_corrected, T2_corrected, T3_corrected, T4_corrected),
      method = "trapezoid"
    )
  ) %>%
  ungroup() %>%
  mutate(
    # Normalize to RFU g^-1 h^-1 (t0 = 0, so total elapsed time = t4_hrs)
    AUC_normalized = AUC / Weight / t4_hrs,
    log_AUC_norm   = log(AUC_normalized)
  )

summary(df_resaz$AUC_normalized)
summary(df_resaz$log_AUC_norm)

# ------------------------------------------------------------------------------
# 3. Family Linear Mixed Models & Post-Hoc Comparisons
# ------------------------------------------------------------------------------
lmm_fam_raw <- lmer(AUC_normalized ~ Family + (1 | Run), data = df_resaz, REML = TRUE)
check_lmm_diagnostics(lmm_fam_raw, "Family (Raw AUC)")
anova(lmm_fam_raw)

lmm_fam_log <- lmer(log_AUC_norm ~ Family + (1 | Run), data = df_resaz, REML = TRUE)
check_lmm_diagnostics(lmm_fam_log, "Family (Log AUC)")
anova(lmm_fam_log)

emm_fam_raw <- emmeans(lmm_fam_raw, ~ Family)
emm_fam_log <- emmeans(lmm_fam_log, ~ Family)
print(pairs(emm_fam_raw, adjust = "tukey"))
print(pairs(emm_fam_log, adjust = "tukey"))

# ------------------------------------------------------------------------------
# 4. Cross-Type Linear Mixed Models (Family Nested Within Cross Type)
# ------------------------------------------------------------------------------
df_cross <- df_resaz %>% filter(!is.na(Cross_type))

cross_summary <- df_cross %>%
  group_by(Cross_type) %>%
  summarise(
    n        = n(),
    mean_AUC = mean(AUC_normalized, na.rm = TRUE),
    sd_AUC   = sd(AUC_normalized, na.rm = TRUE),
    se_AUC   = sd_AUC / sqrt(n),
    .groups  = "drop"
  )
print(cross_summary)

lmm_cross_raw <- lmer(AUC_normalized ~ Cross_type + (1 | Run) + (1 | Family),
                      data = df_cross, REML = TRUE)
check_lmm_diagnostics(lmm_cross_raw, "Cross Type (Raw AUC)")
anova(lmm_cross_raw)

lmm_cross_log <- lmer(log_AUC_norm ~ Cross_type + (1 | Run) + (1 | Family),
                      data = df_cross, REML = TRUE)
check_lmm_diagnostics(lmm_cross_log, "Cross Type (Log AUC)")
anova(lmm_cross_log)

emm_cross_raw <- emmeans(lmm_cross_raw, ~ Cross_type)
print(pairs(emm_cross_raw))
print(pairs(emmeans(lmm_cross_log, ~ Cross_type)))

# ------------------------------------------------------------------------------
# 5. Figures
# ------------------------------------------------------------------------------

# Generate Compact Letter Display (Tukey-adjusted)
cld_fam <- multcomp::cld(emm_fam_raw, Letters = letters, adjust = "tukey") %>%
  as.data.frame() %>%
  mutate(.group = str_trim(.group))

plot_fam <- ggplot() +
  # Optional: faint raw data points in the background
  geom_point(data = df_resaz,
             aes(x = Family, y = AUC_normalized),
             position = position_jitter(width = 0.15, seed = 42),
             alpha = 0.25, size = 1.5, color = "grey50") +
  # Run-adjusted EMMs + 95% CIs
  geom_errorbar(data = cld_fam,
                aes(x = Family, ymin = lower.CL, ymax = upper.CL),
                width = 0.2, linewidth = 0.7) +
  geom_point(data = cld_fam,
             aes(x = Family, y = emmean),
             size = 3) +
  # Pairwise CLD letters right above each upper CI
  geom_text(data = cld_fam,
            aes(x = Family, y = upper.CL, label = .group),
            vjust = -0.6, size = 4, fontface = "bold") +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.12))) + # Headroom for letters
  labs(
    title = "Estimated Metabolic Rate by Family",
    x     = "Family",
    y     = expression("Resazurin Reduction Rate (RFU " * g^-1 * " " * h^-1 * ")")
  ) +
  theme_classic(base_size = 11)

print(plot_fam)

plot_cross <- as.data.frame(emm_cross_raw) %>%
  ggplot(aes(x = Cross_type, y = emmean, fill = Cross_type)) +
  geom_col(width = 0.5, color = "black") +
  geom_errorbar(aes(ymin = lower.CL, ymax = upper.CL), width = 0.15) +
  scale_fill_manual(values = c("Ref/Alt x Ref/Alt" = "lightblue",
                               "Ref/Ref x Ref/Ref" = "lightcoral")) +
  labs(
    title = "Resazurin Reduction Rate by Cross Type",
    x     = "Cross Type",
    y     = expression("Resazurin Reduction Rate (RFU " * g^-1 * " " * h^-1 * ")")
  ) +
  theme_classic(base_size = 11) +
  theme(legend.position = "none")

print(plot_fam)
print(plot_cross)

ggsave("output/figures/Resazurin_by_Family.tiff", plot_fam,
       width = 14, height = 10, units = "cm", dpi = 600, compression = "lzw")
ggsave("output/figures/Resazurin_by_CrossType.tiff", plot_cross,
       width = 12, height = 10, units = "cm", dpi = 600, compression = "lzw")

# ------------------------------------------------------------------------------
# 6. Export Clean Dataset for Downstream Scripts (02 & 03)
# ------------------------------------------------------------------------------
saveRDS(df_resaz, "output/rds/resazurin_clean.rds")
write_csv(df_resaz, "output/tables/resazurin_results.csv")
