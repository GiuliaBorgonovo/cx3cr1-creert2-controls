# ============================================================
# Microglial density analysis
# Linear mixed-effects models corrected for animal identity
# and immunostaining batch
#
# Density is log10 transformed before modelling. Model estimates
# and contrasts are therefore differences of log10 values and are
# dimensionless. Convert to percentage change on the original
# scale with: (10^(-estimate) - 1) * 100
#
# Run from the repository root:  source("scripts/01_density_LMM.R")
# ============================================================

set.seed(20260101)   # DHARMa residual simulation is stochastic

# Output folder (scripts write all results here)
dir.create("results", showWarnings = FALSE)

# Uncomment to verify that the Type III ANOVA is invariant to
# contrast coding. Re-run and compare the ANOVA tables.
# options(contrasts = c("contr.sum", "contr.poly"))

# -------------------------------
# 0. Load required packages
# -------------------------------

library(readxl)
library(dplyr)
library(stringr)
library(ggplot2)
library(lme4)
library(lmerTest)
library(emmeans)
library(performance)
library(DHARMa)
library(openxlsx)
library(see)

# -------------------------------
# 1. Load dataset
# -------------------------------

file_path <- file.path("data", "Whole_dataset_density.xlsx")

df <- read_excel(file_path)

colnames(df)

# -------------------------------
# 2. Clean and standardize variables
# -------------------------------

df <- df %>%
  mutate(
    animal = factor(animal),
    immuno = factor(immuno),
    
    genotype_raw = genotype,
    genotype = str_trim(as.character(genotype)),
    genotype = case_when(
      str_to_lower(genotype) == "ff++" ~ "FF++",
      str_to_lower(genotype) == "ffe+" ~ "FFE+",
      str_to_lower(genotype) == "e+" ~ "++E+",
      str_to_lower(genotype) == "++e+" ~ "++E+",
      TRUE ~ genotype
    ),
    genotype = factor(genotype, levels = c("FF++", "FFE+", "++E+")),
    
    sex = factor(sex, levels = c("F", "M")),
    treatment = factor(treatment, levels = c("OIL", "TAM")),
    slice = factor(slice),
    region = factor(region, levels = c("ACC", "M1", "M2", "S1", "HP")),
    mean_density = as.numeric(mean_density)
  ) %>%
  filter(!is.na(mean_density))

# -------------------------------
# 3. Basic dataset checks
# -------------------------------

table(df$genotype)
table(df$treatment)
table(df$sex)
table(df$region)
table(df$immuno)

df %>%
  distinct(animal, genotype, treatment, sex, immuno) %>%
  count(genotype, treatment, sex)

df %>%
  distinct(animal, genotype, treatment, sex, immuno) %>%
  count(immuno, genotype, treatment, sex)

# -------------------------------
# 4. Average density across slices
# -------------------------------
# Each row corresponds to one animal, one region,
# and one experimental condition.

df_animal <- df %>%
  group_by(animal, genotype, treatment, sex, immuno, region) %>%
  summarise(
    mean_density = mean(mean_density, na.rm = TRUE),
    n_slices = n(),
    .groups = "drop"
  ) %>%
  mutate(
    log_mean_density = log10(mean_density)
  )

# ============================================================
# PART I — GLOBAL ANALYSIS
# Sex is not included as a fixed factor
# ============================================================

# -------------------------------
# 5. Global model without immuno
# -------------------------------

model_global_no_immuno <- lmer(
  log_mean_density ~ genotype * treatment * region +
    (1 | animal),
  data = df_animal,
  REML = FALSE
)

# -------------------------------
# 6. Global model with immuno
# -------------------------------

model_global_immuno <- lmer(
  log_mean_density ~ genotype * treatment * region +
    (1 | animal) +
    (1 | immuno),
  data = df_animal,
  REML = FALSE
)

# -------------------------------
# 7. Test whether immuno improves model fit
# -------------------------------

comparison_global_immuno <- anova(
  model_global_no_immuno,
  model_global_immuno
)

print(comparison_global_immuno)

# -------------------------------
# 8. ANOVA for global model
# -------------------------------

anova_global <- anova(model_global_immuno)
print(anova_global)

summary(model_global_immuno)

# -------------------------------
# 9. Post hoc: OIL vs TAM
# within each genotype and region
# -------------------------------

emm_global_treatment <- emmeans(
  model_global_immuno,
  ~ treatment | genotype * region
)

posthoc_global_treatment <- pairs(
  emm_global_treatment,
  adjust = "fdr"
)

print(posthoc_global_treatment)

# -------------------------------
# 10. Post hoc: genotype comparisons
# within each treatment and region
# -------------------------------

emm_global_genotype <- emmeans(
  model_global_immuno,
  ~ genotype | treatment * region
)

posthoc_global_genotype <- pairs(
  emm_global_genotype,
  adjust = "fdr"
)

print(posthoc_global_genotype)

# ============================================================
# PART II — SEX-INCLUSIVE ANALYSIS
# Sex is included as a fixed factor
# ============================================================

# -------------------------------
# 11. Sex-inclusive model without immuno
# -------------------------------

model_sex_no_immuno <- lmer(
  log_mean_density ~ genotype * treatment * sex * region +
    (1 | animal),
  data = df_animal,
  REML = FALSE
)

# -------------------------------
# 12. Sex-inclusive model with immuno
# -------------------------------

model_sex_immuno <- lmer(
  log_mean_density ~ genotype * treatment * sex * region +
    (1 | animal) +
    (1 | immuno),
  data = df_animal,
  REML = FALSE
)

# -------------------------------
# 13. Test whether immuno improves model fit
# -------------------------------

comparison_sex_immuno <- anova(
  model_sex_no_immuno,
  model_sex_immuno
)

print(comparison_sex_immuno)

# -------------------------------
# 14. ANOVA for sex-inclusive model
# -------------------------------

anova_sex <- anova(model_sex_immuno)
print(anova_sex)

summary(model_sex_immuno)

# -------------------------------
# 15. Post hoc: OIL vs TAM
# within each genotype, sex, and region
# -------------------------------
# This tests whether each genotype responds to TAM
# separately in females and males.

emm_sex_treatment <- emmeans(
  model_sex_immuno,
  ~ treatment | genotype * sex * region
)

posthoc_sex_treatment <- pairs(
  emm_sex_treatment,
  adjust = "fdr"
)

print(posthoc_sex_treatment)

# -------------------------------
# 16. Post hoc: genotype comparisons
# within each treatment, sex, and region
# -------------------------------

emm_sex_genotype <- emmeans(
  model_sex_immuno,
  ~ genotype | treatment * sex * region
)

posthoc_sex_genotype <- pairs(
  emm_sex_genotype,
  adjust = "fdr"
)

print(posthoc_sex_genotype)

# ============================================================
# PART III — DIRECT FEMALE VS MALE COMPARISONS
# ============================================================

# -------------------------------
# 17. Direct sex comparisons
# within each genotype, treatment, and region
# -------------------------------
# This explicitly tests whether females and males differ
# under the same genotype, treatment, and brain region.

emm_direct_sex <- emmeans(
  model_sex_immuno,
  ~ sex | genotype * treatment * region
)

posthoc_direct_sex <- pairs(
  emm_direct_sex,
  adjust = "fdr"
)

print(posthoc_direct_sex)

# ============================================================
# PART IV — DIAGNOSTICS
# ============================================================

# -------------------------------
# 18. Model diagnostics: global model
# -------------------------------

pdf("results/diagnostics_global_model.pdf", width = 10, height = 8)
check_model(model_global_immuno)
dev.off()

sim_global <- simulateResiduals(model_global_immuno)

pdf("results/DHARMa_global_model.pdf", width = 8, height = 8)
plot(sim_global)
dev.off()

testUniformity(sim_global)
testDispersion(sim_global)

# -------------------------------
# 19. Model diagnostics: sex-inclusive model
# -------------------------------

pdf("results/diagnostics_sex_model.pdf", width = 10, height = 8)
check_model(model_sex_immuno)
dev.off()

sim_sex <- simulateResiduals(model_sex_immuno)

pdf("results/DHARMa_sex_model.pdf", width = 8, height = 8)
plot(sim_sex)
dev.off()

testUniformity(sim_sex)
testDispersion(sim_sex)

# ============================================================
# PART V — PLOTS
# ============================================================

# -------------------------------
# 20. Global plot: sex pooled
# -------------------------------

p_global <- ggplot(df_animal, aes(x = treatment, y = mean_density, fill = treatment)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.5) +
  geom_point(
    position = position_jitter(width = 0.12),
    size = 2,
    alpha = 0.8
  ) +
  facet_grid(region ~ genotype, scales = "free_y") +
  theme_classic(base_size = 14) +
  labs(
    x = "Treatment",
    y = "Microglia density, cells/mm²",
    fill = "Treatment",
    title = "Microglial density by genotype and region"
  )

print(p_global)

ggsave("results/plot_global_sex_pooled_density.pdf", p_global, width = 14, height = 9)
ggsave("results/plot_global_sex_pooled_density.png", p_global, width = 14, height = 9, dpi = 300)

# -------------------------------
# 21. Sex-inclusive plot
# -------------------------------

p_sex <- ggplot(df_animal, aes(x = treatment, y = mean_density, fill = treatment)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.5) +
  geom_point(
    position = position_jitter(width = 0.12),
    size = 2,
    alpha = 0.8
  ) +
  facet_grid(sex + region ~ genotype, scales = "free_y") +
  theme_classic(base_size = 14) +
  labs(
    x = "Treatment",
    y = "Microglia density, cells/mm²",
    fill = "Treatment",
    title = "Microglial density by genotype, sex, and region"
  )

print(p_sex)

ggsave("results/plot_sex_inclusive_density.pdf", p_sex, width = 14, height = 12)
ggsave("results/plot_sex_inclusive_density.png", p_sex, width = 14, height = 12, dpi = 300)

# ============================================================
# PART VI — SUMMARY TABLES FOR PLOTS
# ============================================================

# -------------------------------
# 22. Summary: sex pooled
# -------------------------------

summary_global <- df_animal %>%
  group_by(genotype, treatment, region) %>%
  summarise(
    sd_density = sd(mean_density, na.rm = TRUE),
    sem_density = sd(mean_density, na.rm = TRUE) / sqrt(n()),
    n = n(),
    mean_density = mean(mean_density, na.rm = TRUE),
    .groups = "drop"
  )

# -------------------------------
# 23. Summary: separated by sex
# -------------------------------

summary_sex <- df_animal %>%
  group_by(genotype, treatment, sex, region) %>%
  summarise(
    sd_density = sd(mean_density, na.rm = TRUE),
    sem_density = sd(mean_density, na.rm = TRUE) / sqrt(n()),
    n = n(),
    mean_density = mean(mean_density, na.rm = TRUE),
    .groups = "drop"
  )

# ============================================================
# PART VII — EXPORT ALL RESULTS
# ============================================================

# -------------------------------
# 24. Prepare results for Excel export
# -------------------------------

wb <- createWorkbook()

addWorksheet(wb, "raw_data")
writeData(wb, "raw_data", df)

addWorksheet(wb, "animal_mean_data")
writeData(wb, "animal_mean_data", df_animal)

addWorksheet(wb, "sample_size_by_sex")
writeData(
  wb,
  "sample_size_by_sex",
  df_animal %>%
    distinct(animal, genotype, treatment, sex, immuno) %>%
    count(genotype, treatment, sex)
)

addWorksheet(wb, "sample_size_pooled")
writeData(
  wb,
  "sample_size_pooled",
  df_animal %>%
    distinct(animal, genotype, treatment, sex, immuno) %>%
    count(genotype, treatment)
)

addWorksheet(wb, "batch_balance")
writeData(
  wb,
  "batch_balance",
  df_animal %>%
    distinct(animal, genotype, treatment, sex, immuno) %>%
    count(immuno, genotype, treatment, sex)
)

# Global model results

addWorksheet(wb, "global_model_comparison")
writeData(
  wb,
  "global_model_comparison",
  as.data.frame(comparison_global_immuno),
  rowNames = TRUE
)

addWorksheet(wb, "global_ANOVA")
writeData(
  wb,
  "global_ANOVA",
  as.data.frame(anova_global),
  rowNames = TRUE
)

addWorksheet(wb, "global_TAM_vs_OIL")
writeData(
  wb,
  "global_TAM_vs_OIL",
  as.data.frame(posthoc_global_treatment)
)

addWorksheet(wb, "global_genotype_posthoc")
writeData(
  wb,
  "global_genotype_posthoc",
  as.data.frame(posthoc_global_genotype)
)

# Sex-inclusive model results

addWorksheet(wb, "sex_model_comparison")
writeData(
  wb,
  "sex_model_comparison",
  as.data.frame(comparison_sex_immuno),
  rowNames = TRUE
)

addWorksheet(wb, "sex_ANOVA")
writeData(
  wb,
  "sex_ANOVA",
  as.data.frame(anova_sex),
  rowNames = TRUE
)

addWorksheet(wb, "sex_TAM_vs_OIL")
writeData(
  wb,
  "sex_TAM_vs_OIL",
  as.data.frame(posthoc_sex_treatment)
)

addWorksheet(wb, "sex_genotype_posthoc")
writeData(
  wb,
  "sex_genotype_posthoc",
  as.data.frame(posthoc_sex_genotype)
)

addWorksheet(wb, "direct_F_vs_M")
writeData(
  wb,
  "direct_F_vs_M",
  as.data.frame(posthoc_direct_sex)
)

# Plot summaries

addWorksheet(wb, "summary_global")
writeData(wb, "summary_global", summary_global)

addWorksheet(wb, "summary_by_sex")
writeData(wb, "summary_by_sex", summary_sex)

# Save workbook

saveWorkbook(
  wb,
  "results/LMM_microglial_density_full_analysis_global_and_sex.xlsx",
  overwrite = TRUE
)
