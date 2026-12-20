# ============================================================
# S_03 Confirmatory Factor Analysis — polished & visualized
# ============================================================
cat("\014")
while (dev.cur() > 1) dev.off()
rm(list = ls())
gc()

library(lavaan)
library(readxl)
library(dplyr)
library(tidyr)
library(semPlot)
library(ggplot2)
library(reshape2)

# --- Output directory (as requested) ----------------------------------------
result_dir <- path.expand(
  "/home/meqdad/Dropbox/Code packages/Research result-Sreejt-Meqdad/Analysis/analysis with sreajeth/SecondDataSet/result"
)
if (!dir.exists(result_dir)) dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)
if (!dir.exists(result_dir)) stop("Could not create output directory: ", result_dir)

plot_dir <- file.path(result_dir, "plots_cfa")
if (!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

txt_file <- file.path(result_dir, "S_03_CFA_summary.txt")
sink(txt_file, split = TRUE)
on.exit(while (sink.number() > 0) sink(), add = TRUE)

cat("=== S_03 Confirmatory Factor Analysis ===\n")
cat("Run timestamp:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
cat("Output directory:", result_dir, "\n")
cat("Plots directory :", plot_dir, "\n\n")

# --- Helper: safe ggplot save ------------------------------------------------
save_plot <- function(p, filename, width = 10, height = 8) {
  if (is.null(p)) return(invisible(NULL))
  tryCatch(
    ggsave(file.path(plot_dir, filename), plot = p,
           width = width, height = height, dpi = 150),
    error = function(e) cat("ggsave failed for", filename, ":", conditionMessage(e), "\n")
  )
  invisible(p)
}

# ============================================================
# 1. Load data
# ============================================================
survey_data <- read_excel("SecondDataSet/SecondDataSet-Cleaned-Final-Analyzed.xlsx")
cat("Raw data:", nrow(survey_data), "rows x", ncol(survey_data), "cols\n\n")

# Items referenced by the CFA model — resolve them by NAME, not by index
model_items <- c(
  "Do_air_quality_changes_directly_impact_productivity",
  "Do_thermal_changes_directly_impact_productivity",
  "Do_noise_changes_directly_impact_productivity",
  "Do_lighting_changes_directly_impact_productivity",
  "Work_effectively_if_only_air_quality_is_not_optimal",
  "Work_effectively_if_only_thermal_comfort_is_not_optimal",
  "Work_Effictive_if_high_low_lighting_levels_not_optimal_despite_other_differences",
  "Work_Effective_even_if_noise_sound_isnt_ideal",
  "Performance_decrease_if_thermal_conditions_not_in_comfort_range",
  "Performance_decrease_if_air_quality_is_poor",
  "Informed_about_IEQ_parameters",
  "IEQ_improvement_boosts_performance",
  "Sensitive_to_air_quality_changes",
  "Sensitive_to_thermal_condition_changes",
  "Sensitive_to_noise_sound_changes",
  "Sensitive_to_light_level_changes",
  "Performance_decrease_if_lighting_not_in_comfort_range",
  "Performance_decrease_if_excessive_noise_or_complete_silence",
  "How_does_poor_air_quality_noise_impact_work_compared_to_a_single_factor",
  "When_thermal_lighting_discomfort_combined_how_does_this_impact_work"
)

# Sanity: which model items are missing from the data?
missing_items <- setdiff(model_items, colnames(survey_data))
if (length(missing_items) > 0) {
  cat("WARNING: these model items are NOT in the data:\n")
  print(missing_items)
  cat("\nAvailable columns:\n"); print(colnames(survey_data)); cat("\n")
  stop("Cannot fit CFA — model references items that do not exist in the data.")
}
cat("All", length(model_items), "model items found in the data.\n\n")

# --- Safe coercion: numeric first, then Likert-text mapping ----------------
likert_map <- c(
  "strongly disagree" = 1, "disagree" = 2, "neutral" = 3,
  "agree" = 4, "strongly agree" = 5,
  "very dissatisfied" = 1, "dissatisfied" = 2,
  "satisfied" = 4, "very satisfied" = 5,
  "never" = 1, "rarely" = 2, "sometimes" = 3,
  "often" = 4, "always" = 5,
  "no" = 0, "yes" = 1
)
coerce_numeric <- function(x) {
  num <- suppressWarnings(as.numeric(as.character(x)))
  if (all(is.na(num))) {
    keys <- tolower(trimws(as.character(x)))
    num  <- unname(likert_map[keys])
  }
  num
}

# Build the CFA frame from model items only
survey_data_1 <- as.data.frame(lapply(
  survey_data[, model_items, drop = FALSE],
  coerce_numeric
))

# Diagnostics BEFORE dropping rows
na_counts <- colSums(is.na(survey_data_1))
cat("NA counts per item:\n"); print(na_counts); cat("\n")
all_na <- names(survey_data_1)[na_counts == nrow(survey_data_1)]
if (length(all_na) > 0) {
  cat("WARNING: all-NA items (would force 0 rows):\n"); print(all_na)
  cat("Likely cause: these columns hold text that couldn't be coerced.\n")
  cat("Sample raw values:\n")
  for (cn in all_na) print(head(unique(survey_data[[cn]]), 10))
  stop("Coercion produced all-NA columns — check the raw values above.")
}

# Also drop zero-variance items (CFA cannot estimate them)
sd_items <- sapply(survey_data_1, function(v) sd(v, na.rm = TRUE))
zv <- names(sd_items)[is.na(sd_items) | sd_items == 0]
if (length(zv) > 0) {
  cat("WARNING: zero-variance items dropped:", paste(zv, collapse = ", "), "\n\n")
  survey_data_1 <- survey_data_1[, !(names(survey_data_1) %in% zv), drop = FALSE]
}

# Now drop incomplete rows
survey_data_1 <- na.omit(survey_data_1)

cat("CFA complete cases:", nrow(survey_data_1),
    "| Variables:", ncol(survey_data_1), "\n")
cat("Items retained:\n"); print(colnames(survey_data_1)); cat("\n")

if (nrow(survey_data_1) == 0) {
  stop("0 complete cases after coercion. See NA counts above — ",
       "the items are not numeric and the Likert map didn't cover them.")
}
if (ncol(survey_data_1) < 2) {
  stop("Fewer than 2 items retained after coercion; CFA cannot proceed.")
}

# ============================================================
# 2. CFA model (unchanged)
# ============================================================
cfa_model <- '
  MR4 =~ Do_air_quality_changes_directly_impact_productivity + Do_thermal_changes_directly_impact_productivity + Do_noise_changes_directly_impact_productivity + Do_lighting_changes_directly_impact_productivity
  MR2 =~ Work_effectively_if_only_air_quality_is_not_optimal + Work_effectively_if_only_thermal_comfort_is_not_optimal + Work_Effictive_if_high_low_lighting_levels_not_optimal_despite_other_differences + Work_Effective_even_if_noise_sound_isnt_ideal
  MR1 =~ Performance_decrease_if_thermal_conditions_not_in_comfort_range + Performance_decrease_if_air_quality_is_poor + Informed_about_IEQ_parameters + IEQ_improvement_boosts_performance
  MR3 =~ Sensitive_to_air_quality_changes + Sensitive_to_thermal_condition_changes + Sensitive_to_noise_sound_changes + Sensitive_to_light_level_changes
  MR5 =~ Performance_decrease_if_lighting_not_in_comfort_range + Performance_decrease_if_excessive_noise_or_complete_silence + Do_noise_changes_directly_impact_productivity + Do_lighting_changes_directly_impact_productivity
  MR6 =~ How_does_poor_air_quality_noise_impact_work_compared_to_a_single_factor + When_thermal_lighting_discomfort_combined_how_does_this_impact_work + IEQ_improvement_boosts_performance

  MR4 ~~ MR3
  MR4 ~~ MR6
  MR4 ~~ MR1
  MR3 ~~ MR6
  MR6 ~~ MR1
'

# ============================================================
# 3. Fit the CFA model
# ============================================================
cfa_fit <- cfa(cfa_model, data = survey_data_1)

# ============================================================
# 4. Fit measures & parameter estimates
# ============================================================
cat("--- Model Fit & Summary ---\n")
print(summary(cfa_fit, fit.measures = TRUE, standardized = TRUE))

fit_vals <- fitMeasures(cfa_fit)
fit_df <- data.frame(
  measure = names(fit_vals),
  value   = as.numeric(fit_vals),
  stringsAsFactors = FALSE
)
write.csv(fit_df, file.path(result_dir, "S_03_cfa_fit_measures.csv"), row.names = FALSE)

params_df <- parameterEstimates(cfa_fit, standardized = TRUE)
cat("\n--- Parameter Estimates ---\n")
print(params_df)
write.csv(params_df, file.path(result_dir, "S_03_cfa_parameter_estimates.csv"), row.names = FALSE)

# ============================================================
# 5. VISUALIZATION — model diagrams (PDF + PNG)
# ============================================================
pdf_file <- file.path(result_dir, "S_03_cfa_model_diagram.pdf")

# Helper to save a semPaths diagram to both PDF and PNG
render_sem <- function(what, main_title, png_name) {
  # PNG
  png(file.path(plot_dir, png_name), width = 1600, height = 1200, res = 150)
  ok <- tryCatch({
    semPaths(cfa_fit, whatLabels = what, layout = "tree", curvePivot = TRUE,
             exoCov = TRUE, esize = 0.5, edge.label.cex = 0.8,
             fade = FALSE, intercepts = FALSE, residuals = FALSE,
             main = main_title)
    TRUE
  }, error = function(e) { cat("semPaths failed:", conditionMessage(e), "\n"); FALSE })
  dev.off()

  # PDF page
  if (ok) {
    semPaths(cfa_fit, whatLabels = what, layout = "tree", curvePivot = TRUE,
             exoCov = TRUE, esize = 0.5, edge.label.cex = 0.8,
             fade = FALSE, intercepts = FALSE, residuals = FALSE,
             main = main_title)
  }
}

pdf(pdf_file, width = 11, height = 8.5)
render_sem("est", "CFA Model (Unstandardized Estimates)", "cfa_diagram_unstandardized.png")
render_sem("std", "CFA Model (Standardized Estimates)",   "cfa_diagram_standardized.png")

# ============================================================
# 6. VISUALIZATION — fit indices
# ============================================================
key_fit <- c("chisq", "df", "pvalue", "cfi", "tli", "nnfi",
             "rmsea", "rmsea.ci.lower", "rmsea.ci.upper",
             "srmr", "gfi", "agfi", "mfi", "aic", "bic")
key_fit_df <- fit_df[fit_df$measure %in% key_fit, , drop = FALSE]

# Normalized-index bar (0-1 bounded indices only)
bounded <- c("cfi", "tli", "nnfi", "rmsea", "srmr", "gfi", "agfi", "mfi")
bounded_df <- fit_df[fit_df$measure %in% bounded, , drop = FALSE]
if (nrow(bounded_df) > 0) {
  p_fit <- ggplot(bounded_df, aes(x = reorder(measure, value), y = value)) +
    geom_col(fill = "steelblue") +
    geom_text(aes(label = round(value, 3)), hjust = -0.15, size = 3.3) +
    coord_flip() +
    ylim(0, 1.1) +
    labs(title = "CFA Model Fit Indices (bounded 0\u20131)",
         x = NULL, y = "Value") +
    theme_minimal()
  save_plot(p_fit, "cfa_fit_indices.png", width = 9, height = 6)
  print(p_fit)
}

# Chi-square + df + AIC/BIC panels (free scale)
unbounded <- c("chisq", "df", "aic", "bic")
unb_df <- fit_df[fit_df$measure %in% unbounded, , drop = FALSE]
if (nrow(unb_df) > 0) {
  p_unb <- ggplot(unb_df, aes(x = measure, y = value)) +
    geom_col(fill = "darkorange") +
    geom_text(aes(label = round(value, 2)), vjust = -0.4, size = 3.3) +
    facet_wrap(~ measure, scales = "free", ncol = 2) +
    labs(title = "CFA Model Fit (unbounded indices)",
         x = NULL, y = "Value") +
    theme_minimal() +
    theme(axis.text.x = element_blank())
  save_plot(p_unb, "cfa_fit_indices_unbounded.png", width = 9, height = 6)
  print(p_unb)
}

# ============================================================
# 7. VISUALIZATION — standardized loadings bar
# ============================================================
load_df <- params_df[params_df$op == "=~" & params_df$std.all != "", , drop = FALSE]
if (nrow(load_df) > 0) {
  load_df$lhs <- factor(load_df$lhs,
                        levels = unique(load_df$lhs[order(-abs(load_df$std.all))]))

  p_load <- ggplot(load_df, aes(x = reorder(rhs, std.all), y = std.all, fill = lhs)) +
    geom_col(show.legend = TRUE) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "gray40") +
    geom_hline(yintercept = 0.5, linetype = "dotted", color = "red") +
    geom_text(aes(label = round(std.all, 2)), hjust = -0.15, size = 2.6) +
    coord_flip() +
    labs(title = "CFA Standardized Factor Loadings",
         x = "Item", y = "Standardized Loading", fill = "Factor") +
    theme_minimal() +
    theme(axis.text.y = element_text(size = 6))
  save_plot(p_load, "cfa_standardized_loadings.png", width = 11, height = 10)
  print(p_load)
}

# ============================================================
# 8. VISUALIZATION — latent factor correlations
# ============================================================
lat_cor <- params_df[params_df$op == "~~" &
                     params_df$lhs %in% c("MR1","MR2","MR3","MR4","MR5","MR6") &
                     params_df$rhs %in% c("MR1","MR2","MR3","MR4","MR5","MR6") &
                     params_df$lhs != params_df$rhs, , drop = FALSE]

if (nrow(lat_cor) > 0) {
  p_latcor <- ggplot(lat_cor, aes(x = lhs, y = rhs, fill = std.all)) +
    geom_tile() +
    geom_text(aes(label = round(std.all, 2)), size = 4) +
    scale_fill_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0) +
    labs(title = "Latent Factor Correlations (standardized)",
         x = NULL, y = NULL, fill = "Correlation") +
    theme_minimal()
  save_plot(p_latcor, "cfa_latent_correlations.png", width = 8, height = 6)
  print(p_latcor)
}

# ============================================================
# 9. VISUALIZATION — residual correlations heatmap (diagnostic)
# ============================================================
res_cor <- lavResiduals(cfa_fit)
if (!is.null(res_cor$cov)) {
  rc <- as.matrix(res_cor$cov)
  rc_long <- melt(rc, varnames = c("Item1","Item2"), value.name = "Residual")
  colnames(rc_long) <- c("Item1","Item2","Residual")
  p_res <- ggplot(rc_long, aes(x = Item1, y = Item2, fill = Residual)) +
    geom_tile() +
    scale_fill_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0) +
    labs(title = "Residual Correlations (standardized)",
         x = NULL, y = NULL) +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 6),
          axis.text.y = element_text(size = 6))
  save_plot(p_res, "cfa_residual_correlations.png", width = 12, height = 10)
  print(p_res)
}

dev.off()

# ============================================================
# 10. Factor scores + distribution plots
# ============================================================
factor.weight <- as.data.frame(lavPredict(cfa_fit))
csv_factors <- file.path(result_dir, "S_03_cfa_factors_output_data.csv")
write.csv(factor.weight, file = csv_factors, row.names = FALSE)

cat("\nFactor score summary:\n"); print(summary(factor.weight))

fw_long <- melt(as.data.frame(factor.weight), variable.name = "factor", value.name = "score")
p_fscore <- ggplot(fw_long, aes(x = score, fill = factor)) +
  geom_density(alpha = 0.5) +
  facet_wrap(~ factor, scales = "free") +
  labs(title = "Distribution of Predicted Factor Scores",
       x = "Factor Score", y = "Density") +
  theme_minimal() +
  theme(legend.position = "none")
save_plot(p_fscore, "cfa_factor_score_distributions.png", width = 12, height = 8)

# Boxplot of factor scores
p_fbox <- ggplot(fw_long, aes(x = factor, y = score, fill = factor)) +
  geom_boxplot(alpha = 0.8) +
  labs(title = "Factor Score Distributions (boxplot)",
       x = "Factor", y = "Score") +
  theme_minimal() +
  theme(legend.position = "none")
save_plot(p_fbox, "cfa_factor_score_boxplot.png", width = 10, height = 6)

# ============================================================
# 11. Finish
# ============================================================
cat("\nSaved PDF :", pdf_file, "\n")
cat("Saved PNGs in:", plot_dir, "\n")
cat("Saved TXT :", txt_file, "\n")
cat("Saved CSV :", csv_factors, "(and fit/parameter CSVs in result/)\n")
cat("Files written (S_03 + plots):\n")
print(list.files(result_dir, pattern = "^S_03", full.names = FALSE))

while (sink.number() > 0) sink()