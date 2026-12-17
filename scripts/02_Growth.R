# ==============================================================================
# 02_growth_size_correlations.R
# Merges resazurin metabolic data with growth rate (ADGR), evaluates
# metabolism-growth and metabolism-size relationships, and exports merged data
# for the disease challenge survival script (03).
# ==============================================================================

library(tidyverse)
library(lme4)
library(lmerTest)

options(contrasts = c("contr.sum", "contr.poly"))

dir.create("output/rds",     recursive = TRUE, showWarnings = FALSE)
dir.create("output/figures", recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------------------------
# 1. Import & Merge Datasets
# ------------------------------------------------------------------------------
df_resaz <- readRDS("output/rds/resazurin_clean.rds")

growth <- read.csv("data/Growthrate1.csv") %>%
  rename(Tag = Code)

df_merged <- inner_join(df_resaz, growth, by = "Tag")

#How many individuals in resazurin dataset vs growth rate dataset?
cat("Individuals in resazurin data:", nrow(df_resaz), "\n")
cat("Individuals in growth data:   ", nrow(growth), "\n")
cat("Matched individuals:          ", nrow(df_merged), "\n")

# ------------------------------------------------------------------------------
# 2. Metabolic Rate vs. Average Daily Growth Rate (ADGR)
# ------------------------------------------------------------------------------
print(cor.test(df_merged$log_AUC_norm, df_merged$ADGR, method = "pearson"))
print(cor.test(df_merged$log_AUC_norm, df_merged$ADGR, method = "spearman"))

lmm_growth <- lmer(log_AUC_norm ~ ADGR + (1 | Run), data = df_merged, REML = TRUE)
summary(lmm_growth)
anova(lmm_growth)

# ------------------------------------------------------------------------------
# 3. Raw Metabolic Rate (AUC) vs. Body Weight
# ------------------------------------------------------------------------------
# Uses unnormalized AUC to avoid mathematical coupling with Weight
print(cor.test(df_merged$AUC, df_merged$Weight, method = "pearson"))
print(cor.test(df_merged$AUC, df_merged$Weight, method = "spearman"))

lmm_size_raw <- lmer(AUC ~ Weight + (1 | Run), data = df_merged, REML = TRUE)
summary(lmm_size_raw)
anova(lmm_size_raw)

lmm_size_log <- lmer(log(AUC) ~ Weight + (1 | Run), data = df_merged, REML = TRUE)
summary(lmm_size_log)
anova(lmm_size_log)

# ------------------------------------------------------------------------------
# 4. Figures
# ------------------------------------------------------------------------------
df_plot <- df_merged %>% filter(!is.na(Cross_type))

# Scatter: Metabolism vs. ADGR by Cross Type
plot_adgr_cross <- ggplot(df_plot, aes(x = ADGR, y = log_AUC_norm, color = Cross_type)) +
  geom_point(alpha = 0.6) +
  geom_smooth(method = "lm", se = TRUE) +
  scale_color_manual(values = c("Ref/Alt x Ref/Alt" = "steelblue",
                                "Ref/Ref x Ref/Ref" = "coral")) +
  labs(
    title = "Metabolic Rate vs. Growth Rate by Cross Type",
    x     = "Average Daily Growth Rate (g/day)",
    y     = expression("log(RFU " * g^-1 * " " * h^-1 * ")"),
    color = "Cross Type"
  ) +
  theme_classic(base_size = 11)

# Scatter: Metabolism vs. ADGR by Family (fixed title & legend)
plot_adgr_fam <- ggplot(df_plot, aes(x = ADGR, y = log_AUC_norm, color = Family)) +
  geom_point(alpha = 0.6) +
  geom_smooth(method = "lm", se = TRUE) +
  labs(
    title = "Metabolic Rate vs. Growth Rate by Family",
    x     = "Average Daily Growth Rate (g/day)",
    y     = expression("log(RFU " * g^-1 * " " * h^-1 * ")"),
    color = "Family"
  ) +
  theme_classic(base_size = 11)

# Untransformed scatter: Resazurin Reduction Rate vs. ADGR
plot_adgr_raw <- ggplot(df_merged, aes(x = ADGR, y = AUC_normalized)) +
  geom_point(size = 2.2, alpha = 0.85, color = "grey35") +
  labs(
    title = "Resazurin Reduction Rate vs. Avg. Daily Growth Rate",
    x     = "Average Daily Growth Rate (g/day)",
    y     = expression("Resazurin Reduction Rate (RFU " * g^-1 * " " * h^-1 * ")")
  ) +
  theme_bw(base_size = 11) +
  theme(panel.grid = element_blank())

# Boxplots: ADGR by Cross Type and by Family
plot_box_adgr_cross <- ggplot(df_plot, aes(x = Cross_type, y = ADGR, fill = Cross_type)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.8) +
  geom_point(position = position_jitter(width = 0.12, seed = 42), alpha = 0.4) +
  scale_fill_manual(values = c("Ref/Alt x Ref/Alt" = "lightblue",
                               "Ref/Ref x Ref/Ref" = "lightcoral")) +
  labs(
    title = "Average Daily Growth Rate by Cross Type",
    x     = "Cross Type",
    y     = "Average Daily Growth Rate (g/day)"
  ) +
  theme_classic(base_size = 11) +
  theme(legend.position = "none")

plot_box_adgr_fam <- ggplot(df_merged, aes(x = Family, y = ADGR)) +
  geom_boxplot(outlier.shape = NA, fill = "grey85") +
  geom_point(position = position_jitter(width = 0.12, seed = 42), alpha = 0.4) +
  labs(
    title = "Average Daily Growth Rate by Family",
    x     = "Family",
    y     = "Average Daily Growth Rate (g/day)"
  ) +
  theme_classic(base_size = 11)

print(plot_adgr_cross)
print(plot_adgr_fam)
print(plot_box_adgr_cross)
print(plot_box_adgr_fam)
print(plot_adgr_raw)

ggsave("output/figures/Metabolism_vs_ADGR_Raw.tiff", plot_adgr_raw,
       width = 14, height = 10, units = "cm", dpi = 600, compression = "lzw")
ggsave("output/figures/Metabolism_vs_ADGR_CrossType.tiff", plot_adgr_cross,
       width = 14, height = 10, units = "cm", dpi = 600, compression = "lzw")
ggsave("output/figures/Metabolism_vs_ADGR_Family.tiff", plot_adgr_fam,
       width = 14, height = 10, units = "cm", dpi = 600, compression = "lzw")
ggsave("output/figures/ADGR_by_CrossType.tiff", plot_box_adgr_cross,
       width = 12, height = 10, units = "cm", dpi = 600, compression = "lzw")
ggsave("output/figures/ADGR_by_Family.tiff", plot_box_adgr_fam,
       width = 14, height = 10, units = "cm", dpi = 600, compression = "lzw")

# ------------------------------------------------------------------------------
# 5. Export Merged Dataset for Script 03 (Disease Challenge)
# ------------------------------------------------------------------------------
saveRDS(df_merged, "output/rds/resazurin_growth_merged.rds")
