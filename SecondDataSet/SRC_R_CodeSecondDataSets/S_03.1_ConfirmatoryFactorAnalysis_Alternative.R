# ============================================================
# S_03.1 Confirmatory Factor Analysis (Alternative Model)
# ============================================================
cat("\014")
while (dev.cur() > 1) dev.off()
rm(list = ls())
gc()

library(lavaan)
library(readxl)
library(semPlot)
library(ggplot2)
library(reshape2)

# --- Output directory (as requested) ----------------------------------------
result_dir <- path.expand(
  "/home/meqdad/Dropbox/Code packages/Research result-Sreejt-Meqdad/Analysis/analysis with sreajeth/SecondDataSet/result"
)
if (!dir.exists(result_dir)) dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)
if (!dir.exists(result_dir)) stop("Could not create output directory: ", result_dir)

plot_dir <- file.path(result_dir, "plots_cfa_alternative")
if (!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

txt_file <- file.path(result_dir, "S_03.1_CFA_Alternative_summary.txt")
sink(txt_file, split = TRUE)
on.exit(while (sink.number() > 0) sink(), add = TRUE)

cat("=== S_03.1 Confirmatory Factor Analysis (Alternative Model) ===\n")
cat("Run timestamp:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
cat("Output directory:", result_dir, "\n")
cat("Plots directory :", plot_dir, "\n\n")

# --- Safe ggplot save helper -------------------------------------------------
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
survey_data <- read_excel("SecondDataSet/Source_DataSets_/SecondDataSet-Cleaned-Final-Analyzed.xlsx")
Names <- colnames(survey_data)
numaric_col <- c(10, 11, 12, 13, 14, 18, 19, 20, 21, 24, 25, 26,
                 27, 28, 29, 30, 31, 32, 33, 35, 36, 38)
numaric_col <- numaric_col[numaric_col <= ncol(survey_data)]

# ============================================================
# 2. Specify the alternative CFA model (unchanged from original)
# ============================================================
# NOTE: MR5 has a single indicator. Residual variance is fixed to 0 so the
# latent factor is identified (effectively treating MR5 as the observed indicator).
cfa_model <- '
  MR4 =~ Do_air_quality_changes_directly_impact_productivity + Do_thermal_changes_directly_impact_productivity + Do_noise_changes_directly_impact_productivity + Do_lighting_changes_directly_impact_productivity
  MR2 =~ Work_effectively_if_only_air_quality_is_not_optimal + Work_Effictive_if_high_low_lighting_levels_not_optimal_despite_other_differences + Work_effectively_if_only_thermal_comfort_is_not_optimal + Work_Effective_even_if_noise_sound_isnt_ideal
  MR1 =~ Performance_decrease_if_excessive_noise_or_complete_silence + Do_noise_changes_directly_impact_productivity + Do_lighting_changes_directly_impact_productivity + How_does_poor_air_quality_noise_impact_work_compared_to_a_single_factor + IEQ_improvement_boosts_performance
  MR3 =~ Sensitive_to_air_quality_changes + Sensitive_to_thermal_condition_changes + Sensitive_to_noise_sound_changes + Sensitive_to_light_level_changes + Performance_decrease_if_lighting_not_in_comfort_range
  MR5 =~ When_thermal_lighting_discomfort_combined_how_does_this_impact_work
  When_thermal_lighting_discomfort_combined_how_does_this_impact_work ~~ 0 * When_thermal_lighting_discomfort_combined_how_does_this_impact_work
  MR6 =~ Informed_about_IEQ_parameters + Performance_decrease_if_air_quality_is_poor + Performance_decrease_if_thermal_conditions_not_in_comfort_range

  # Allow latent factors to correlate
  MR4 ~~ MR3
  MR4 ~~ MR6
  MR4 ~~ MR1
  MR3 ~~ MR6
  MR6 ~~ MR1
'

survey_data_1 <- as.data.frame(lapply(survey_data[, numaric_col, drop = FALSE], function(x) {
  suppressWarnings(as.numeric(as.character(x)))
}))
survey_data_1 <- na.omit(survey_data_1)

cat("CFA complete cases:", nrow(survey_data_1), "| Variables:", ncol(survey_data_1), "\n\n")
if (nrow(survey_data_1) < 2 || ncol(survey_data_1) < 2) {
  stop("Not enough complete cases/variables to fit CFA.")
}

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
write.csv(fit_df, file.path(result_dir, "S_03.1_cfa_fit_measures.csv"), row.names = FALSE)

params_df <- parameterEstimates(cfa_fit, standardized = TRUE)
cat("\n--- Parameter Estimates ---\n")
print(params_df)
write.csv(params_df, file.path(result_dir, "S_03.1_cfa_parameter_estimates.csv"), row.names = FALSE)

# ============================================================
# 5. VISUALIZATION — model diagrams (PDF + PNG)
# ============================================================
pdf_file <- file.path(result_dir, "S_03.1_cfa_model_diagram_alternative.pdf")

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
  
  if (ok) {
    semPaths(cfa_fit, whatLabels = what, layout = "tree", curvePivot = TRUE,
             exoCov = TRUE, esize = 0.5, edge.label.cex = 0.8,
             fade = FALSE, intercepts = FALSE, residuals = FALSE,
             main = main_title)
  }
}

pdf(pdf_file, width = 11, height = 8.5)
render_sem("est", "CFA Alternative Model (Unstandardized Estimates)", "cfa_alt_diagram_unstandardized.png")
render_sem("std", "CFA Alternative Model (Standardized Estimates)",   "cfa_alt_diagram_standardized.png")

# ============================================================
# 6. VISUALIZATION — fit indices
# ============================================================
bounded <- c("cfi", "tli", "nnfi", "rmsea", "srmr", "gfi", "agfi", "mfi")
bounded_df <- fit_df[fit_df$measure %in% bounded, , drop = FALSE]
if (nrow(bounded_df) > 0) {
  p_fit <- ggplot(bounded_df, aes(x = reorder(measure, value), y = value)) +
    geom_col(fill = "steelblue") +
    geom_text(aes(label = round(value, 3)), hjust = -0.15, size = 3.3) +
    coord_flip() +
    ylim(0, 1.1) +
    labs(title = "CFA Alternative — Fit Indices (bounded 0\u20131)",
         x = NULL, y = "Value") +
    theme_minimal()
  save_plot(p_fit, "cfa_alt_fit_indices.png", width = 9, height = 6)
  print(p_fit)
}

unbounded <- c("chisq", "df", "aic", "bic")
unb_df <- fit_df[fit_df$measure %in% unbounded, , drop = FALSE]
if (nrow(unb_df) > 0) {
  p_unb <- ggplot(unb_df, aes(x = measure, y = value)) +
    geom_col(fill = "darkorange") +
    geom_text(aes(label = round(value, 2)), vjust = -0.4, size = 3.3) +
    facet_wrap(~ measure, scales = "free", ncol = 2) +
    labs(title = "CFA Alternative — Fit Indices (unbounded)",
         x = NULL, y = "Value") +
    theme_minimal() +
    theme(axis.text.x = element_blank())
  save_plot(p_unb, "cfa_alt_fit_indices_unbounded.png", width = 9, height = 6)
  print(p_unb)
}

# ============================================================
# 7. VISUALIZATION — standardized loadings bar
# ============================================================
load_df <- params_df[params_df$op == "=~" & params_df$std.all != "", , drop = FALSE]
if (nrow(load_df) > 0) {
  p_load <- ggplot(load_df, aes(x = reorder(rhs, std.all), y = std.all, fill = lhs)) +
    geom_col(show.legend = TRUE) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "gray40") +
    geom_hline(yintercept = 0.5, linetype = "dotted", color = "red") +
    geom_text(aes(label = round(std.all, 2)), hjust = -0.15, size = 2.6) +
    coord_flip() +
    labs(title = "CFA Alternative — Standardized Factor Loadings",
         x = "Item", y = "Standardized Loading", fill = "Factor") +
    theme_minimal() +
    theme(axis.text.y = element_text(size = 6))
  save_plot(p_load, "cfa_alt_standardized_loadings.png", width = 11, height = 10)
  print(p_load)
}

# ============================================================
# 8. VISUALIZATION — latent factor correlations
# ============================================================
latents <- c("MR1","MR2","MR3","MR4","MR5","MR6")
lat_cor <- params_df[params_df$op == "~~" &
                       params_df$lhs %in% latents &
                       params_df$rhs %in% latents &
                       params_df$lhs != params_df$rhs, , drop = FALSE]

if (nrow(lat_cor) > 0) {
  p_latcor <- ggplot(lat_cor, aes(x = lhs, y = rhs, fill = std.all)) +
    geom_tile() +
    geom_text(aes(label = round(std.all, 2)), size = 4) +
    scale_fill_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0) +
    labs(title = "CFA Alternative — Latent Factor Correlations (standardized)",
         x = NULL, y = NULL, fill = "Correlation") +
    theme_minimal()
  save_plot(p_latcor, "cfa_alt_latent_correlations.png", width = 8, height = 6)
  print(p_latcor)
}

# ============================================================
# 9. VISUALIZATION — residual correlations heatmap
# ============================================================
res_cor <- tryCatch(lavResiduals(cfa_fit), error = function(e) NULL)
if (!is.null(res_cor) && !is.null(res_cor$cov)) {
  rc <- as.matrix(res_cor$cov)
  rc_long <- melt(rc, varnames = c("Item1","Item2"), value.name = "Residual")
  colnames(rc_long) <- c("Item1","Item2","Residual")
  p_res <- ggplot(rc_long, aes(x = Item1, y = Item2, fill = Residual)) +
    geom_tile() +
    scale_fill_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0) +
    labs(title = "CFA Alternative — Residual Correlations",
         x = NULL, y = NULL) +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 6),
          axis.text.y = element_text(size = 6))
  save_plot(p_res, "cfa_alt_residual_correlations.png", width = 12, height = 10)
  print(p_res)
}

dev.off()

# ============================================================
# 10. Factor scores + distribution plots
# ============================================================
factor.weight <- as.data.frame(lavPredict(cfa_fit))
csv_factors <- file.path(result_dir, "S_03.1_cfa_factors_output_ALTERNATIVE.csv")
write.csv(factor.weight, file = csv_factors, row.names = FALSE)

cat("\nFactor score summary:\n"); print(summary(factor.weight))

fw_long <- melt(as.data.frame(factor.weight), variable.name = "factor", value.name = "score")

p_fscore <- ggplot(fw_long, aes(x = score, fill = factor)) +
  geom_density(alpha = 0.5) +
  facet_wrap(~ factor, scales = "free") +
  labs(title = "CFA Alternative — Distribution of Predicted Factor Scores",
       x = "Factor Score", y = "Density") +
  theme_minimal() +
  theme(legend.position = "none")
save_plot(p_fscore, "cfa_alt_factor_score_distributions.png", width = 12, height = 8)

p_fbox <- ggplot(fw_long, aes(x = factor, y = score, fill = factor)) +
  geom_boxplot(alpha = 0.8) +
  labs(title = "CFA Alternative — Factor Score Boxplots",
       x = "Factor", y = "Score") +
  theme_minimal() +
  theme(legend.position = "none")
save_plot(p_fbox, "cfa_alt_factor_score_boxplot.png", width = 10, height = 6)

# ============================================================
# 11. Finish
# ============================================================
cat("\nSaved PDF :", pdf_file, "\n")
cat("Saved PNGs in:", plot_dir, "\n")
cat("Saved TXT :", txt_file, "\n")
cat("Saved CSV :", csv_factors, "(and fit/parameter CSVs in result/)\n")
cat("Files written (S_03.1 + plots):\n")
print(list.files(result_dir, pattern = "^S_03\\.1", full.names = FALSE))

while (sink.number() > 0) sink()