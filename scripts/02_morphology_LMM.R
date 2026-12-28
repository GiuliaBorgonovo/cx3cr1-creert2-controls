# ============================================================
# Batch-corrected morphology analysis
# Area, Volume, Sphericity, Ramification Index
#
# Outcomes are log10 transformed when strictly positive.
# Models are linear mixed models with immunostaining Batch as a
# random intercept; the lm without Batch is fitted only for the
# AIC/BIC comparison and is not used for inference.
#
# Run from the repository root: source("scripts/02_morphology_LMM.R")
# ============================================================

set.seed(20260101)

# Output folder (scripts write all results here)
dir.create("results", showWarnings = FALSE)

library(readxl)
library(dplyr)
library(stringr)
library(ggplot2)
library(lme4)
library(lmerTest)
library(emmeans)
library(openxlsx)
library(DHARMa)

# -------------------------------
# 1. File paths
# -------------------------------

base_path <- file.path("data", "morphology")

file_info <- list(
  Area = list(
    file = file.path(base_path, "Area_Norm.xlsx"),
    outcome_col = "Area"
  ),
  Volume = list(
    file = file.path(base_path, "Volume_Norm.xlsx"),
    outcome_col = "Volume"
  ),
  Sphericity = list(
    file = file.path(base_path, "Sphericity.xlsx"),
    outcome_col = "Sphericity"
  ),
  Ramification_Index = list(
    file = file.path(base_path, "Ramification_Index.xlsx"),
    outcome_col = "Ramification_Index"
  )
)

# -------------------------------
# 2. Helper function
# -------------------------------

p_to_stars <- function(p) {
  case_when(
    is.na(p) ~ NA_character_,
    p < 0.0001 ~ "****",
    p < 0.001  ~ "***",
    p < 0.01   ~ "**",
    p < 0.05   ~ "*",
    TRUE       ~ "ns"
  )
}

# -------------------------------
# 3. Main analysis function
# -------------------------------

run_morphology_analysis <- function(file_path, outcome_col, outcome_label) {
  
  df <- read_excel(file_path)
  
  # Clean and standardize variables
  df <- df %>%
    mutate(
      MouseID = factor(MouseID),
      Batch = factor(str_trim(as.character(Batch))),
      
      Genotype = str_trim(as.character(Genotype)),
      Genotype = case_when(
        str_to_lower(Genotype) == "ff++" ~ "FF++",
        str_to_lower(Genotype) == "ffe+" ~ "FFE+",
        str_to_lower(Genotype) == "++e+" ~ "++E+",
        str_to_lower(Genotype) == "e+" ~ "++E+",
        TRUE ~ Genotype
      ),
      Genotype = factor(Genotype, levels = c("FF++", "FFE+", "++E+")),
      
      Sex = str_trim(as.character(Sex)),
      Sex = factor(Sex, levels = c("F", "M")),
      
      Treatment = str_trim(as.character(Treatment)),
      Treatment = case_when(
        str_to_lower(Treatment) == "oil" ~ "OIL",
        str_to_lower(Treatment) == "tam" ~ "TAM",
        TRUE ~ Treatment
      ),
      Treatment = factor(Treatment, levels = c("OIL", "TAM")),
      
      value = as.numeric(.data[[outcome_col]])
    ) %>%
    filter(
      !is.na(value),
      !is.na(Genotype),
      !is.na(Sex),
      !is.na(Treatment),
      !is.na(Batch)
    ) %>%
    droplevels()
  
  # Check levels before modeling
  cat("\n\nChecking factor levels for:", outcome_label, "\n")
  print(table(df$Genotype))
  print(table(df$Sex))
  print(table(df$Treatment))
  print(table(df$Batch))
  
  if (nlevels(df$Genotype) < 2) stop(paste(outcome_label, ": Genotype has fewer than 2 levels"))
  if (nlevels(df$Sex) < 2) stop(paste(outcome_label, ": Sex has fewer than 2 levels"))
  if (nlevels(df$Treatment) < 2) stop(paste(outcome_label, ": Treatment has fewer than 2 levels"))
  
  # Log10 transformation if all values are positive
  if (all(df$value > 0, na.rm = TRUE)) {
    df <- df %>%
      mutate(log_value = log10(value))
    outcome_for_model <- "log_value"
  } else {
    df <- df %>%
      mutate(log_value = NA_real_)
    outcome_for_model <- "value"
  }
  
  fixed_formula <- as.formula(
    paste0(outcome_for_model, " ~ Genotype * Treatment * Sex")
  )
  
  batch_formula <- as.formula(
    paste0(outcome_for_model, " ~ Genotype * Treatment * Sex + (1 | Batch)")
  )
  
  sample_size <- df %>%
    count(Genotype, Treatment, Sex)
  
  batch_balance <- df %>%
    count(Batch, Genotype, Treatment, Sex)
  
  # Model without batch
  model_no_batch <- lm(
    fixed_formula,
    data = df
  )
  
  # Model with batch as random intercept
  # If Batch has fewer than 2 levels, the model automatically falls back to lm.
  if (nlevels(df$Batch) >= 2) {
    
    model_batch <- lmer(
      batch_formula,
      data = df,
      REML = FALSE,
      control = lmerControl(
        optimizer = "bobyqa",
        check.conv.singular = "ignore"
      )
    )
    
    model_used <- model_batch
    model_type <- "lmer_with_Batch"
    
    batch_model_comparison <- data.frame(
      outcome = outcome_label,
      model = c("without_Batch_lm", "with_Batch_lmer"),
      AIC = c(AIC(model_no_batch), AIC(model_batch)),
      BIC = c(BIC(model_no_batch), BIC(model_batch)),
      logLik = c(as.numeric(logLik(model_no_batch)), as.numeric(logLik(model_batch))),
      singular_fit = c(NA, isSingular(model_batch, tol = 1e-4))
    )
    
    anova_model <- anova(
      model_batch,
      type = 3,
      ddf = "Satterthwaite"
    )
    
    model_summary <- summary(model_batch)
    coefficients <- coef(summary(model_batch))
    singular_fit <- isSingular(model_batch, tol = 1e-4)
    
    sim_res <- simulateResiduals(model_batch)
    uniformity_test <- testUniformity(sim_res)
    dispersion_test <- testDispersion(sim_res)
    
  } else {
    
    model_used <- model_no_batch
    model_type <- "lm_no_Batch_available"
    
    batch_model_comparison <- data.frame(
      outcome = outcome_label,
      model = "without_Batch_lm",
      AIC = AIC(model_no_batch),
      BIC = BIC(model_no_batch),
      logLik = as.numeric(logLik(model_no_batch)),
      singular_fit = NA
    )
    
    anova_model <- car::Anova(model_no_batch, type = 3)
    model_summary <- summary(model_no_batch)
    coefficients <- coef(summary(model_no_batch))
    singular_fit <- NA
    uniformity_test <- NA
    dispersion_test <- NA
  }
  
  # Post hoc 1: OIL vs TAM within genotype and sex
  emm_treatment <- emmeans(
    model_used,
    ~ Treatment | Genotype * Sex
  )
  
  posthoc_treatment_df <- as.data.frame(
    pairs(emm_treatment, adjust = "fdr")
  ) %>%
    mutate(
      significance = p_to_stars(p.value),
      analysis = "Treatment comparison: OIL vs TAM",
      outcome = outcome_label
    )
  
  # Post hoc 2: genotype comparisons within treatment and sex
  emm_genotype <- emmeans(
    model_used,
    ~ Genotype | Treatment * Sex
  )
  
  posthoc_genotype_df <- as.data.frame(
    pairs(emm_genotype, adjust = "fdr")
  ) %>%
    mutate(
      significance = p_to_stars(p.value),
      analysis = "Genotype comparison",
      outcome = outcome_label
    )
  
  # Post hoc 3: sex comparisons within genotype and treatment
  emm_sex <- emmeans(
    model_used,
    ~ Sex | Genotype * Treatment
  )
  
  posthoc_sex_df <- as.data.frame(
    pairs(emm_sex, adjust = "fdr")
  ) %>%
    mutate(
      significance = p_to_stars(p.value),
      analysis = "Sex comparison: F vs M",
      outcome = outcome_label
    )
  
  summary_table <- df %>%
    group_by(Genotype, Treatment, Sex) %>%
    summarise(
      mean_value = mean(value, na.rm = TRUE),
      sd_value = sd(value, na.rm = TRUE),
      sem_value = sd(value, na.rm = TRUE) / sqrt(n()),
      n = n(),
      .groups = "drop"
    ) %>%
    mutate(outcome = outcome_label)
  
  # Plot raw values
  p <- ggplot(df, aes(x = Treatment, y = value, fill = Treatment)) +
    geom_boxplot(outlier.shape = NA, alpha = 0.5) +
    geom_point(
      position = position_jitter(width = 0.12),
      size = 2,
      alpha = 0.8
    ) +
    facet_grid(Sex ~ Genotype, scales = "free_y") +
    theme_classic(base_size = 14) +
    labs(
      x = "Treatment",
      y = outcome_label,
      fill = "Treatment",
      title = paste(outcome_label, "by genotype, treatment, and sex")
    )
  
  print(p)
  
  ggsave(
    paste0("results/", outcome_label, "_plot_batch_corrected.pdf"),
    p,
    width = 10,
    height = 6
  )
  
  ggsave(
    paste0("results/", outcome_label, "_plot_batch_corrected.png"),
    p,
    width = 10,
    height = 6,
    dpi = 300
  )
  
  list(
    data = df,
    model_type = model_type,
    model_no_batch = model_no_batch,
    model_used = model_used,
    batch_model_comparison = batch_model_comparison,
    anova = anova_model,
    model_summary = model_summary,
    coefficients = coefficients,
    singular_fit = singular_fit,
    sample_size = sample_size,
    batch_balance = batch_balance,
    summary = summary_table,
    posthoc_treatment = posthoc_treatment_df,
    posthoc_genotype = posthoc_genotype_df,
    posthoc_sex = posthoc_sex_df,
    uniformity_test = uniformity_test,
    dispersion_test = dispersion_test
  )
}

# ============================================================
# 4. Run analyses for all outcomes
# ============================================================

results <- list()

for (outcome_name in names(file_info)) {
  
  message("Running batch-corrected analysis for: ", outcome_name)
  
  results[[outcome_name]] <- run_morphology_analysis(
    file_path = file_info[[outcome_name]]$file,
    outcome_col = file_info[[outcome_name]]$outcome_col,
    outcome_label = outcome_name
  )
}

# ============================================================
# 5. Display results
# ============================================================

for (outcome_name in names(results)) {
  
  cat("\n\n============================================================\n")
  cat("RESULTS FOR:", outcome_name, "\n")
  cat("============================================================\n")
  
  cat("\n--- Model type ---\n")
  print(results[[outcome_name]]$model_type)
  
  cat("\n--- Model comparison: without Batch vs with Batch ---\n")
  print(results[[outcome_name]]$batch_model_comparison)
  
  cat("\n--- ANOVA ---\n")
  print(results[[outcome_name]]$anova)
  
  cat("\n--- Singular fit check ---\n")
  print(results[[outcome_name]]$singular_fit)
  
  cat("\n--- Post hoc: Treatment comparison, OIL vs TAM ---\n")
  print(results[[outcome_name]]$posthoc_treatment)
  
  cat("\n--- Post hoc: Genotype comparisons ---\n")
  print(results[[outcome_name]]$posthoc_genotype)
  
  cat("\n--- Post hoc: Sex comparisons, F vs M ---\n")
  print(results[[outcome_name]]$posthoc_sex)
}

# ============================================================
# 6. Display only significant post hoc results
# ============================================================

for (outcome_name in names(results)) {
  
  cat("\n\n============================================================\n")
  cat("SIGNIFICANT POST HOC RESULTS FOR:", outcome_name, "\n")
  cat("============================================================\n")
  
  cat("\n--- Significant Treatment effects ---\n")
  print(
    results[[outcome_name]]$posthoc_treatment %>%
      filter(p.value < 0.05)
  )
  
  cat("\n--- Significant Genotype comparisons ---\n")
  print(
    results[[outcome_name]]$posthoc_genotype %>%
      filter(p.value < 0.05)
  )
  
  cat("\n--- Significant Sex comparisons ---\n")
  print(
    results[[outcome_name]]$posthoc_sex %>%
      filter(p.value < 0.05)
  )
}

# ============================================================
# 7. Combine and export results
# ============================================================

all_sample_sizes <- bind_rows(
  lapply(names(results), function(x) {
    results[[x]]$sample_size %>%
      mutate(outcome = x)
  })
)

all_batch_balance <- bind_rows(
  lapply(names(results), function(x) {
    results[[x]]$batch_balance %>%
      mutate(outcome = x)
  })
)

all_model_comparisons <- bind_rows(
  lapply(results, function(x) x$batch_model_comparison)
)

all_summaries <- bind_rows(
  lapply(results, function(x) x$summary)
)

all_posthoc_treatment <- bind_rows(
  lapply(results, function(x) x$posthoc_treatment)
)

all_posthoc_genotype <- bind_rows(
  lapply(results, function(x) x$posthoc_genotype)
)

all_posthoc_sex <- bind_rows(
  lapply(results, function(x) x$posthoc_sex)
)

all_significant_posthoc <- bind_rows(
  all_posthoc_treatment,
  all_posthoc_genotype,
  all_posthoc_sex
) %>%
  filter(p.value < 0.05)

wb <- createWorkbook()

addWorksheet(wb, "sample_size")
writeData(wb, "sample_size", all_sample_sizes)

addWorksheet(wb, "batch_balance")
writeData(wb, "batch_balance", all_batch_balance)

addWorksheet(wb, "model_comparison")
writeData(wb, "model_comparison", all_model_comparisons)

addWorksheet(wb, "summary_raw_values")
writeData(wb, "summary_raw_values", all_summaries)

addWorksheet(wb, "posthoc_TAM_vs_OIL")
writeData(wb, "posthoc_TAM_vs_OIL", all_posthoc_treatment)

addWorksheet(wb, "posthoc_genotype")
writeData(wb, "posthoc_genotype", all_posthoc_genotype)

addWorksheet(wb, "posthoc_sex")
writeData(wb, "posthoc_sex", all_posthoc_sex)

addWorksheet(wb, "significant_posthoc")
writeData(wb, "significant_posthoc", all_significant_posthoc)

for (outcome_name in names(results)) {
  
  addWorksheet(wb, paste0(outcome_name, "_ANOVA"))
  writeData(
    wb,
    paste0(outcome_name, "_ANOVA"),
    as.data.frame(results[[outcome_name]]$anova),
    rowNames = TRUE
  )
  
  addWorksheet(wb, paste0(outcome_name, "_coeff"))
  writeData(
    wb,
    paste0(outcome_name, "_coeff"),
    as.data.frame(results[[outcome_name]]$coefficients),
    rowNames = TRUE
  )
  
  addWorksheet(wb, paste0(outcome_name, "_data"))
  writeData(
    wb,
    paste0(outcome_name, "_data"),
    results[[outcome_name]]$data
  )
}

saveWorkbook(
  wb,
  "Morphology_parameters_batch_corrected_statistical_analysis.xlsx",
  overwrite = TRUE
)

saveRDS(
  results,
  "Morphology_parameters_batch_corrected_results.rds"
)

