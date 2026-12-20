# ============================================================
# S_01 Descriptive Analysis — polished, fully visualized
# ============================================================
cat("\014")
while (dev.cur() > 1) dev.off()
rm(list = ls())
gc()

library(ggplot2)
library(psych)
library(dplyr)
library(reshape2)
library(gridExtra)

# --- Output directory (as requested) ----------------------------------------
result_dir <- path.expand(
  "/home/meqdad/Dropbox/Code packages/Research result-Sreejt-Meqdad/Analysis/analysis with sreajeth/SecondDataSet/result"
)
if (!dir.exists(result_dir)) dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)
if (!dir.exists(result_dir)) stop("Could not create output directory: ", result_dir)

plot_dir <- file.path(result_dir, "plots_descriptive")
if (!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

txt_file <- file.path(result_dir, "S_01_descriptive_summary.txt")
sink(txt_file, split = TRUE)
on.exit(while (sink.number() > 0) sink(), add = TRUE)

cat("=== S_01 Descriptive Analysis ===\n")
cat("Run timestamp:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
cat("Output directory:", result_dir, "\n")
cat("Plots directory :", plot_dir, "\n\n")

# --- Read data --------------------------------------------------------------
data <- read.csv("SecondDataSet/Source_DataSets_/SecondDataSetFull.csv",
                 header = TRUE, check.names = FALSE)

cat("Total rows:", nrow(data), "| Columns:", ncol(data), "\n")

# Missingness summary (useful diagnostic before na.omit)
missing_df <- data.frame(
  variable   = names(data),
  n_missing  = sapply(data, function(x) sum(is.na(x))),
  pct_missing = round(100 * sapply(data, function(x) mean(is.na(x))), 2),
  stringsAsFactors = FALSE
)
write.csv(missing_df, file.path(result_dir, "S_01_missingness.csv"), row.names = FALSE)

clean_data <- na.omit(data)
no_entry <- ncol(clean_data)
cat("Complete rows:", nrow(clean_data), "| Columns:", no_entry, "\n\n")

numaric_col <- c(10, 11, 12, 13, 14, 18, 19, 20, 21, 24, 25, 26,
                 27, 28, 29, 30, 31, 32, 33, 35, 36, 38)
qual_col    <- c(2, 3, 4, 5, 6, 7, 8, 9, 15, 16, 17, 22, 23, 34, 37, 40, 41)

numaric_col <- numaric_col[numaric_col <= ncol(data)]
qual_col    <- qual_col[qual_col <= ncol(data)]

numaric_data <- as.data.frame(lapply(data[, numaric_col, drop = FALSE], function(x) {
  suppressWarnings(as.numeric(as.character(x)))
}))
numaric_data <- na.omit(numaric_data)

qualit_data <- na.omit(data[, qual_col, drop = FALSE])
cat("Numeric complete cases:", nrow(numaric_data), "x", ncol(numaric_data), "\n")
cat("Categorical complete cases:", nrow(qualit_data), "x", ncol(qualit_data), "\n\n")

# --- Helper: safe plot save -------------------------------------------------
save_plot <- function(p, filename, width = 9, height = 7) {
  if (!is.null(p)) {
    tryCatch(
      ggsave(file.path(plot_dir, filename), plot = p,
             width = width, height = height, dpi = 150),
      error = function(e) cat("ggsave failed for", filename, ":", conditionMessage(e), "\n")
    )
  }
  invisible(p)
}

# ============================================================
# 1. Numeric descriptive statistics
# ============================================================
mean_value     <- colMeans(numaric_data, na.rm = TRUE)
median_value   <- apply(numaric_data, 2, median, na.rm = TRUE)
variance_value <- apply(numaric_data, 2, var, na.rm = TRUE)
std_dev        <- apply(numaric_data, 2, sd, na.rm = TRUE)
min_value      <- apply(numaric_data, 2, min, na.rm = TRUE)
max_value      <- apply(numaric_data, 2, max, na.rm = TRUE)
q1_value       <- apply(numaric_data, 2, quantile, probs = 0.25, na.rm = TRUE)
q3_value       <- apply(numaric_data, 2, quantile, probs = 0.75, na.rm = TRUE)

cat("--- summary(numaric_data) ---\n"); print(summary(numaric_data))
cat("\n--- psych::describe(numaric_data) ---\n")
psych_desc <- as.data.frame(psych::describe(numaric_data)); print(psych_desc)

numeric_summary_df <- data.frame(
  variable = colnames(numaric_data),
  n        = nrow(numaric_data),
  mean     = as.numeric(mean_value),
  sd       = as.numeric(std_dev),
  variance = as.numeric(variance_value),
  min      = as.numeric(min_value),
  q1       = as.numeric(q1_value),
  median   = as.numeric(median_value),
  q3       = as.numeric(q3_value),
  max      = as.numeric(max_value),
  stringsAsFactors = FALSE
)

cat("\nMean value of all numeric data:\n");     print(mean_value)
cat("\nStandard Deviation of all numeric data:\n"); print(std_dev)
cat("\nVariance of all numeric data:\n");       print(variance_value)

write.csv(numeric_summary_df, file.path(result_dir, "S_01_numeric_summary.csv"), row.names = FALSE)
write.csv(cbind(variable = rownames(psych_desc), psych_desc),
          file.path(result_dir, "S_01_psych_describe.csv"), row.names = FALSE)

# ============================================================
# 2. Qualitative frequency tables
# ============================================================
qual_rows <- list()
cat("\n--- Qualitative Frequency & Proportion Tables ---\n")
for (i in seq_len(ncol(qualit_data))) {
  col_name <- names(qualit_data)[i]
  freq_table <- table(qualit_data[[i]])
  prob_table <- prop.table(freq_table)
  
  cat(sprintf("\n[%d] %s\n", i, col_name))
  print(freq_table)
  print(round(prob_table, 4))
  
  qual_rows[[i]] <- data.frame(
    variable   = col_name,
    category   = names(freq_table),
    count      = as.integer(freq_table),
    proportion = as.numeric(prob_table),
    percentage = round(as.numeric(prob_table) * 100, 2),
    stringsAsFactors = FALSE
  )
}
qual_freq_df <- do.call(rbind, qual_rows)
write.csv(qual_freq_df, file.path(result_dir, "S_01_qualitative_frequencies.csv"), row.names = FALSE)

# ============================================================
# 3. VISUALIZATION — numeric
# ============================================================
pdf_file <- file.path(result_dir, "S_01_descriptive_plots.pdf")
pdf(pdf_file, width = 10, height = 8)

numeric_plot_list <- list()

for (i in seq_len(ncol(numaric_data))) {
  col_name <- names(numaric_data)[i]
  vec <- numaric_data[[i]]
  vec <- vec[is.finite(vec)]
  if (length(vec) < 2) next
  
  df_one <- data.frame(value = vec)
  
  # Combined histogram + density (ggplot)
  p_hist <- ggplot(df_one, aes(x = value)) +
    geom_histogram(aes(y = after_stat(density)), bins = 30,
                   fill = "lightblue", color = "white") +
    geom_density(color = "blue", linewidth = 1) +
    labs(title = paste("Distribution of", col_name),
         x = col_name, y = "Density") +
    theme_minimal()
  
  # Boxplot with jittered points
  p_box <- ggplot(df_one, aes(x = "", y = value)) +
    geom_boxplot(fill = "lightgreen", outlier.color = "red") +
    geom_jitter(width = 0.1, alpha = 0.3, size = 1) +
    labs(title = paste("Boxplot of", col_name),
         x = NULL, y = col_name) +
    theme_minimal()
  
  save_plot(p_hist, sprintf("num_%02d_%s_hist.png", i, gsub("[^A-Za-z0-9]", "_", col_name)))
  save_plot(p_box,  sprintf("num_%02d_%s_box.png",  i, gsub("[^A-Za-z0-9]", "_", col_name)))
  
  print(p_hist); print(p_box)          # into combined PDF
  numeric_plot_list[[col_name]] <- list(hist = p_hist, box = p_box)
}

# Summary plot: mean ± SD of all numeric variables
mean_sd_df <- data.frame(
  variable = colnames(numaric_data),
  mean     = as.numeric(mean_value),
  sd       = as.numeric(std_dev)
)
p_mean <- ggplot(mean_sd_df, aes(x = reorder(variable, mean), y = mean)) +
  geom_col(fill = "steelblue") +
  geom_errorbar(aes(ymin = mean - sd, ymax = mean + sd),
                width = 0.2, color = "black") +
  coord_flip() +
  labs(title = "Mean \u00b1 SD per Numeric Variable",
       x = "Variable", y = "Mean \u00b1 SD") +
  theme_minimal()
save_plot(p_mean, "summary_mean_sd.png", width = 10, height = 10)
print(p_mean)

# Heatmap of numeric summary values
summary_long <- reshape2::melt(
  numeric_summary_df[, c("variable", "mean", "sd", "min", "q1", "median", "q3", "max")],
  id.vars = "variable"
)
p_summary_heat <- ggplot(summary_long, aes(x = variable, y = variable, fill = value)) +
  geom_tile() +
  facet_wrap(~ interaction(variable), scales = "free") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1))
# (a proper heatmap needs same y across panels; use a cleaner version below)
p_summary_heat <- ggplot(summary_long, aes(x = variable, y = variable, fill = value)) +
  geom_tile() + theme_minimal()
# Min / Median / Max per numeric variable — one small panel per variable
mm_df <- reshape2::melt(
  numeric_summary_df[, c("variable", "min", "median", "max")],
  id.vars       = "variable",
  variable.name = "statistic",
  value.name    = "value"
)
# mm_df has unique column names: variable, statistic, value

p_minmedmax <- ggplot(mm_df,
                      aes(x = statistic, y = value, fill = statistic)) +
  geom_col(width = 0.7) +
  geom_text(aes(label = round(value, 2)), vjust = -0.3, size = 3) +
  facet_wrap(~ variable, scales = "free_y") +
  labs(title = "Min / Median / Max per Numeric Variable",
       x = NULL, y = "Value") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "none")

save_plot(p_minmedmax, "summary_min_median_max.png", width = 12, height = 10)
print(p_minmedmax)

# ============================================================
# 4. VISUALIZATION — categorical
# ============================================================
for (i in seq_len(ncol(qualit_data))) {
  col_name <- names(qualit_data)[i]
  freq_table <- table(qualit_data[[i]])
  if (length(freq_table) == 0) next
  
  fdf <- data.frame(category = names(freq_table),
                    count    = as.integer(freq_table))
  fdf$category <- factor(fdf$category, levels = fdf$category)
  
  p_bar <- ggplot(fdf, aes(x = category, y = count, fill = category)) +
    geom_col(show.legend = FALSE) +
    geom_text(aes(label = count), vjust = -0.4) +
    labs(title = paste("Bar Chart of", col_name),
         x = col_name, y = "Count") +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  
  # Pie chart with counts
  fdf$label <- paste0(fdf$category, " (n=", fdf$count, ")")
  p_pie <- ggplot(fdf, aes(x = "", y = count, fill = category)) +
    geom_col(width = 1) +
    coord_polar("y") +
    labs(title = paste("Pie Chart of", col_name), fill = col_name) +
    theme_void() +
    theme(plot.title = element_text(hjust = 0.5))
  
  save_plot(p_bar, sprintf("cat_%02d_%s_bar.png", i, gsub("[^A-Za-z0-9]", "_", col_name)))
  save_plot(p_pie, sprintf("cat_%02d_%s_pie.png", i, gsub("[^A-Za-z0-9]", "_", col_name)))
  
  print(p_bar); print(p_pie)
}

# ============================================================
# 5. VISUALIZATION — missingness overview
# ============================================================
miss_long <- data.frame(
  variable   = missing_df$variable,
  pct_missing = missing_df$pct_missing
)
p_miss <- ggplot(miss_long, aes(x = reorder(variable, pct_missing),
                                y = pct_missing)) +
  geom_col(fill = "tomato") +
  coord_flip() +
  labs(title = "Missing Data (%) per Variable",
       x = "Variable", y = "% Missing") +
  theme_minimal() +
  theme(axis.text.y = element_text(size = 6))
save_plot(p_miss, "summary_missingness.png", width = 10, height = 12)
print(p_miss)

# ============================================================
# 6. Finish
# ============================================================
dev.off()

cat("\nSaved PDF :", pdf_file, "\n")
cat("Saved PNGs in:", plot_dir, "\n")
cat("Saved TXT :", txt_file, "\n")
cat("Saved CSVs in:", result_dir, "\n")
cat("Files written (S_01 + plots):\n")
print(list.files(result_dir, pattern = "^S_01", full.names = FALSE))

while (sink.number() > 0) sink()