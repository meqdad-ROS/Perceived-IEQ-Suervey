# ============================================================
# S_07 Correlation & Regression Analysis — polished & visualized
# ============================================================
cat("\014")
while (dev.cur() > 1) dev.off()
rm(list = ls())
gc()

library(ggplot2)
library(reshape2)
library(dplyr)
library(corrplot)
library(patchwork)

# --- Output directory (as requested) ----------------------------------------
result_dir <- path.expand(
  "/home/meqdad/Dropbox/Code packages/Research result-Sreejt-Meqdad/Analysis/analysis with sreajeth/SecondDataSet/result"
)
if (!dir.exists(result_dir)) dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)
if (!dir.exists(result_dir)) stop("Could not create output directory: ", result_dir)

plot_dir <- file.path(result_dir, "plots_S07")
if (!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

txt_file <- file.path(result_dir, "S_07_regression_summary.txt")
sink(txt_file, split = TRUE)
on.exit(while (sink.number() > 0) sink(), add = TRUE)

cat("=== S_07 Correlation & Regression Analysis ===\n")
cat("Run timestamp:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
cat("Output directory:", result_dir, "\n")
cat("Plots directory :", plot_dir, "\n\n")

# --- Safe ggplot save --------------------------------------------------------
save_plot <- function(p, filename, width = 9, height = 7) {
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
Data <- read.csv("SecondDataSet/Result of analysis/Grouped_cfa_SECOND_factors_outout_data.csv",
                 header = TRUE)
Names <- colnames(Data)

factor_cols <- c(
  "productivity",
  "Work_effectively",
  "performance_decrease_under_thermal_and_Air",
  "Sensitivity",
  "performance_decrease_under_noise_and_light",
  "Combined_Effect_of_Air_thermal_noise_light"
)
factor_cols <- factor_cols[factor_cols %in% Names]

for (fc in factor_cols) {
  Data[[fc]] <- suppressWarnings(as.numeric(as.character(Data[[fc]])))
}

noNAData <- Data[stats::complete.cases(Data[, factor_cols, drop = FALSE]), , drop = FALSE]
cat("Total rows:", nrow(Data), "| Complete cases for factors:", nrow(noNAData), "\n")
if (nrow(noNAData) < 2) stop("Not enough complete cases to run S_07.")
cat("Factor columns:", paste(factor_cols, collapse = ", "), "\n\n")

# ============================================================
# 2. Sorted scatter + line plots relative to productivity
# ============================================================
sorted_prod <- dplyr::arrange(noNAData, productivity)
y_targets <- setdiff(factor_cols, "productivity")

for (yt in y_targets) {
  if (!yt %in% names(sorted_prod)) next
  p <- tryCatch(
    ggplot(sorted_prod, aes(x = productivity, y = .data[[yt]])) +
      geom_point(color = "red", alpha = 0.7) +
      geom_line(color = "blue", linewidth = 0.6) +
      labs(title = paste("productivity vs", yt),
           x = "productivity", y = yt) +
      theme_minimal(),
    error = function(e) { cat("scatter failed for", yt, ":", conditionMessage(e), "\n"); NULL }
  )
  save_plot(p, sprintf("S07_scatter_%s.png", gsub("[^A-Za-z0-9]", "_", yt)))
}

# ============================================================
# 3. Correlation (productivity vs Sensitivity) + correlation matrix
# ============================================================
correlation <- cor(noNAData$productivity, noNAData$Sensitivity,
                   use = "complete.obs", method = "pearson")
cat("Pearson Correlation (productivity vs Sensitivity):", correlation, "\n\n")

correlation_matrix <- cor(noNAData[, factor_cols, drop = FALSE],
                          use = "complete.obs", method = "pearson")
cat("--- Correlation Matrix (All Complete Cases) ---\n")
print(round(correlation_matrix, 4))
write.csv(correlation_matrix,
          file.path(result_dir, "S_07_correlation_matrix_raw.csv"), row.names = TRUE)

# ggplot correlation heatmap (raw)
cor_long <- melt(correlation_matrix, varnames = c("Var1","Var2"), value.name = "Correlation")
p_cor_raw <- ggplot(cor_long, aes(x = Var1, y = Var2, fill = Correlation)) +
  geom_tile() +
  geom_text(aes(label = round(Correlation, 2)), size = 3) +
  scale_fill_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0) +
  labs(title = "Correlation Matrix (Raw Complete Data)", x = NULL, y = NULL) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
save_plot(p_cor_raw, "S07_correlation_heatmap_raw.png", width = 9, height = 7)

# ============================================================
# 4. Linear regression (raw)
# ============================================================
model <- lm(performance_decrease_under_thermal_and_Air ~
              Combined_Effect_of_Air_thermal_noise_light, data = noNAData)
cat("--- Linear Model (All Complete Cases) ---\n")
print(summary(model))

# Prediction grid
x_min <- min(noNAData$Combined_Effect_of_Air_thermal_noise_light, na.rm = TRUE)
x_max <- max(noNAData$Combined_Effect_of_Air_thermal_noise_light, na.rm = TRUE)
newdata_grid <- data.frame(
  Combined_Effect_of_Air_thermal_noise_light =
    seq(from = x_min, to = x_max, length.out = 50)
)
grid_preds <- predict(model, newdata = newdata_grid, interval = "confidence")
pred_df <- cbind(newdata_grid, as.data.frame(grid_preds))
write.csv(pred_df,
          file.path(result_dir, "S_07_regression_predictions_grid.csv"), row.names = FALSE)

coefficients_raw <- coef(model)
b <- coefficients_raw[1]; a <- coefficients_raw[2]
cat("Slope (a):", a, "\nIntercept (b):", b, "\n")

# ggplot: raw regression with fit line + CI
p_reg_raw <- ggplot(noNAData,
                    aes(x = Combined_Effect_of_Air_thermal_noise_light,
                        y = performance_decrease_under_thermal_and_Air)) +
  geom_point(color = "steelblue", alpha = 0.8) +
  geom_smooth(method = "lm", se = TRUE, color = "red") +
  labs(title = "Linear Regression (All Complete Cases)",
       x = "Combined_Effect_of_Air_thermal_noise_light",
       y = "performance_decrease_under_thermal_and_Air") +
  theme_minimal()
save_plot(p_reg_raw, "S07_regression_raw.png")

# ============================================================
# 5. Residuals & IQR-based outlier detection
# ============================================================
predictions <- predict(model)
residuals_raw <- noNAData$performance_decrease_under_thermal_and_Air - predictions

error_range <- range(residuals_raw)
IQR_value <- IQR(residuals_raw)
outlier_threshold <- 1.5 * IQR_value
outlier_mask <- abs(residuals_raw) > outlier_threshold

outliers <- noNAData[outlier_mask, , drop = FALSE]
outliers$residual <- residuals_raw[outlier_mask]

cat("\n--- Outlier Detection (1.5 * IQR of residuals) ---\n")
cat("Error range:", error_range[1], "to", error_range[2], "\n")
cat("IQR:", IQR_value, "| Threshold:", outlier_threshold, "\n")
cat("Number of outliers:", nrow(outliers), "\n")
cat("Maximum absolute residual:", max(abs(residuals_raw)), "\n")
cat("Variance of residuals:", var(residuals_raw), "\n")
cat("SD of residuals:", sd(residuals_raw), "\n")

write.csv(outliers, file.path(result_dir, "S_07_outliers.csv"), row.names = FALSE)

# Residual diagnostic: fitted vs residual (ggplot)
diag_df <- data.frame(fitted = predictions, residual = residuals_raw,
                      outlier = outlier_mask)
p_diag <- ggplot(diag_df, aes(x = fitted, y = residual)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray40") +
  geom_hline(yintercept = c(outlier_threshold, -outlier_threshold),
             linetype = "dotted", color = "red") +
  geom_point(aes(color = outlier), size = 2) +
  scale_color_manual(values = c("FALSE" = "steelblue", "TRUE" = "red"),
                     name = "Outlier") +
  labs(title = "Residuals vs Fitted (raw model)",
       x = "Fitted", y = "Residual") +
  theme_minimal()
save_plot(p_diag, "S07_residuals_vs_fitted.png", width = 9, height = 6)

# ggplot: raw regression with outliers highlighted
reg_out_df <- noNAData
reg_out_df$outlier <- outlier_mask
p_reg_out <- ggplot(reg_out_df,
                    aes(x = Combined_Effect_of_Air_thermal_noise_light,
                        y = performance_decrease_under_thermal_and_Air)) +
  geom_point(aes(color = outlier), size = 2) +
  geom_smooth(method = "lm", se = TRUE, color = "black") +
  scale_color_manual(values = c("FALSE" = "steelblue", "TRUE" = "red"),
                     name = "Outlier") +
  labs(title = "Regression with Outliers Highlighted (raw model)",
       x = "Combined_Effect_of_Air_thermal_noise_light",
       y = "performance_decrease_under_thermal_and_Air") +
  theme_minimal()
save_plot(p_reg_out, "S07_regression_outliers_highlighted.png")

# ============================================================
# 6. Clean model (outliers removed)
# ============================================================
clean_data <- noNAData[!outlier_mask, , drop = FALSE]
clean_model <- lm(performance_decrease_under_thermal_and_Air ~
                    Combined_Effect_of_Air_thermal_noise_light, data = clean_data)
cat("\n--- Linear Model (Outliers Removed) ---\n")
print(summary(clean_model))

coefficients_clean <- coef(clean_model)
b_clean <- coefficients_clean[1]; a_clean <- coefficients_clean[2]
predictions_clean <- predict(clean_model)
residuals_clean <- clean_data$performance_decrease_under_thermal_and_Air - predictions_clean
error_range_clean <- range(residuals_clean)
SSE_clean <- sum(residuals_clean^2)

cat("Clean Slope (a):", a_clean, "\n")
cat("Clean Intercept (b):", b_clean, "\n")
cat("Clean Error range:", error_range_clean[1], "to", error_range_clean[2], "\n")
cat("Clean Max abs residual:", max(abs(residuals_clean)), "\n")
cat("Clean Variance of residuals:", var(residuals_clean), "\n")
cat("Clean SD of residuals:", sd(residuals_clean), "\n")
cat("Clean SSE:", SSE_clean, "\n")

# ggplot: clean regression
p_reg_clean <- ggplot(clean_data,
                      aes(x = Combined_Effect_of_Air_thermal_noise_light,
                          y = performance_decrease_under_thermal_and_Air)) +
  geom_point(color = "darkgreen", alpha = 0.8) +
  geom_smooth(method = "lm", se = TRUE, color = "red") +
  labs(title = "Linear Regression (Outliers Removed)",
       x = "Combined_Effect_of_Air_thermal_noise_light",
       y = "performance_decrease_under_thermal_and_Air") +
  theme_minimal()
save_plot(p_reg_clean, "S07_regression_clean.png")

# Clean residual diagnostic
clean_diag_df <- data.frame(fitted = predictions_clean, residual = residuals_clean)
p_diag_clean <- ggplot(clean_diag_df, aes(x = fitted, y = residual)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray40") +
  geom_point(color = "darkgreen", size = 2) +
  labs(title = "Residuals vs Fitted (clean model)",
       x = "Fitted", y = "Residual") +
  theme_minimal()
save_plot(p_diag_clean, "S07_residuals_vs_fitted_clean.png", width = 9, height = 6)

# ============================================================
# 7. Model comparison & clean correlation matrix
# ============================================================
model_comparison <- data.frame(
  model = c("Raw_Complete_Cases", "Outliers_Removed"),
  n = c(nrow(noNAData), nrow(clean_data)),
  intercept = c(b, b_clean),
  slope = c(a, a_clean),
  r_squared = c(summary(model)$r.squared, summary(clean_model)$r.squared),
  adj_r_squared = c(summary(model)$adj.r.squared, summary(clean_model)$adj.r.squared),
  resid_sd = c(sd(residuals_raw), sd(residuals_clean)),
  SSE = c(sum(residuals_raw^2), SSE_clean),
  stringsAsFactors = FALSE
)
write.csv(model_comparison,
          file.path(result_dir, "S_07_model_comparison.csv"), row.names = FALSE)

# Model comparison bars
mc_long <- melt(model_comparison,
                id.vars = "model",
                measure.vars = c("r_squared", "adj_r_squared", "resid_sd"),
                variable.name = "metric", value.name = "value")
p_mc <- ggplot(mc_long, aes(x = model, y = value, fill = model)) +
  geom_col() +
  geom_text(aes(label = round(value, 3)), vjust = -0.3, size = 3) +
  facet_wrap(~ metric, scales = "free_y") +
  labs(title = "Model Comparison: Raw vs Outliers Removed",
       x = NULL, y = "Value") +
  theme_minimal() +
  theme(legend.position = "none")
save_plot(p_mc, "S07_model_comparison.png", width = 10, height = 6)

# Clean correlation matrix
correlation_matrix_clean <- cor(clean_data[, factor_cols, drop = FALSE],
                                use = "complete.obs", method = "pearson")
cat("\n--- Correlation Matrix (Outliers Removed) ---\n")
print(round(correlation_matrix_clean, 4))
write.csv(correlation_matrix_clean,
          file.path(result_dir, "S_07_correlation_matrix_clean.csv"), row.names = TRUE)

cor_long_clean <- melt(correlation_matrix_clean,
                       varnames = c("Var1","Var2"), value.name = "Correlation")
p_cor_clean <- ggplot(cor_long_clean,
                      aes(x = Var1, y = Var2, fill = Correlation)) +
  geom_tile() +
  geom_text(aes(label = round(Correlation, 2)), size = 3) +
  scale_fill_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0) +
  labs(title = "Correlation Matrix (Outliers Removed)", x = NULL, y = NULL) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
save_plot(p_cor_clean, "S07_correlation_heatmap_clean.png", width = 9, height = 7)

# ============================================================
# 8. Combined PDF (corrplot + diagnostics + base R versions)
# ============================================================
pdf_file <- file.path(result_dir, "S_07_regression_plots.pdf")
pdf(pdf_file, width = 9, height = 7)

tryCatch(corrplot(correlation_matrix, method = "circle",
                  title = "Correlation Matrix (Raw Complete Data)",
                  mar = c(0, 0, 2, 0)),
         error = function(e) cat("corrplot raw failed:", conditionMessage(e), "\n"))

print(p_reg_raw); print(p_diag); print(p_reg_out)
print(p_reg_clean); print(p_diag_clean)
print(p_mc)

tryCatch(corrplot(correlation_matrix_clean, method = "circle",
                  title = "Correlation Matrix (Outliers Removed)",
                  mar = c(0, 0, 2, 0)),
         error = function(e) cat("corrplot clean failed:", conditionMessage(e), "\n"))

par(mfrow = c(2, 2))
tryCatch(plot(model), error = function(e) cat("plot(model) failed:", conditionMessage(e), "\n"))
par(mfrow = c(1, 1))

dev.off()

# ============================================================
# 9. Finish
# ============================================================
cat("\nSaved PDF :", pdf_file, "\n")
cat("Saved PNGs in:", plot_dir, "\n")
cat("Saved TXT :", txt_file, "\n")
cat("Saved CSVs in:", result_dir, "\n")
cat("Files written (S_07 + plots):\n")
print(list.files(result_dir, pattern = "^S_07", full.names = FALSE))

while (sink.number() > 0) sink()