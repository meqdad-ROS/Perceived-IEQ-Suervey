cat("\014")  # clear console
while (dev.cur() > 1) dev.off()  # clear all plot devices
rm(list = ls())  # clear all environment variables

# Descriptive analysis using R
# Explores median, mean, standard deviation, variance, quartiles, histograms
# and plots the qualitative data.

# ==============================================================================
# OUTPUT SETUP: all printed text, plots and tables are saved to ./result/
# ==============================================================================
result_dir <- file.path(getwd(), "result", "discrivptiveAnalysis")
dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)
log_con <- file(file.path(result_dir, "console_log.txt"), open = "wt")
sink(log_con, type = "output", split = TRUE)
pdf(file.path(result_dir, "plots.pdf"), width = 11, height = 8.5)

save_csv <- function(x, name) {
  df <- tryCatch(as.data.frame(x), error = function(e) NULL)
  if (!is.null(df)) {
    utils::write.csv(df, file.path(result_dir, paste0(name, ".csv")),
                     row.names = FALSE)
  }
}

tryCatch({

library(readxl)  # Load excel library
library(psych)
# source("plottingFunctions.R")  # kept as it is (not needed here)

# ---- Read the data (original path first, then known copies) ----
find_file <- function(paths) {
  for (p in paths) if (file.exists(p)) return(p)
  NULL
}
data_path <- find_file(c(
  "BothDataSets0.csv",
  "../SecondDataSet/Source_DataSets_/BothDataSets0.csv",
  "../BothdataSets/Source_DataSets_/BothDataSets0.csv",
  "First Data Set.xlsx"
))
if (is.null(data_path)) {
  stop("No data file found. Expected BothDataSets0.csv or a local xlsx file.")
}
cat("Data file:", data_path, "\n")
if (grepl("\\.xlsx?$", data_path)) {
  data <- as.data.frame(readxl::read_excel(data_path, sheet = "Real question"))
} else {
  data <- read.csv(data_path, header = TRUE, stringsAsFactors = FALSE)
}
cat("Rows:", nrow(data), " Columns:", ncol(data), "\n\n")

clean_data <- na.omit(data)
no_entry <- ncol(clean_data)
a <- c(9:21)
b <- c(2:8)
a <- a[a <= ncol(clean_data)]
b <- b[b <= ncol(clean_data)]
numeric_data <- as.data.frame(lapply(clean_data[, a, drop = FALSE], as.numeric))
qualit_data <- clean_data[, b, drop = FALSE]
numeric_data <- na.omit(numeric_data)

cat("Sample used after removing rows with missing values:", nrow(clean_data), "\n\n")

## Mean, median, variance, SD and quartiles of the numeric items
mean_value <- colMeans(numeric_data, na.rm = TRUE)
median_value <- apply(numeric_data, 2, median, na.rm = TRUE)
variance_value <- apply(numeric_data, 2, var, na.rm = TRUE)
std_dev <- apply(numeric_data, 2, sd, na.rm = TRUE)
quartiles <- t(apply(numeric_data, 2, quantile, na.rm = TRUE))

# Export the numeric statistics to CSV
save_csv(data.frame(variable = names(mean_value),
                    mean = as.numeric(mean_value),
                    median = as.numeric(median_value),
                    variance = as.numeric(variance_value),
                    sd = as.numeric(std_dev)),
         "numeric_mean_median_sd_variance")
save_csv(data.frame(variable = rownames(quartiles), quartiles),
         "numeric_quartiles")
save_csv(as.data.frame(summary(numeric_data)), "numeric_summary")

print(summary(clean_data))

print("Mean value of all numeric data ============================")
print(mean_value)
print("Median value of all numeric data ============================")
print(median_value)
print("Variance value of all numeric data ============================")
print(variance_value)
print("Standard deviation value of all numeric data ============================")
print(std_dev)
print("The quartiles of all numeric data ============================")
print(quartiles)

# ---- Density and histogram plots for each numeric variable ----
for (i in seq_len(ncol(numeric_data))) {
  v <- numeric_data[, i]
  col_i <- colnames(numeric_data)[i]
  density_estimate <- density(v, na.rm = TRUE)
  plot(density_estimate,
       main = paste("Density Plot of", col_i),
       xlab = col_i,
       ylab = "Density",
       col = "blue",
       lwd = 2)
  hist(v, main = paste("Histogram of", col_i), xlab = col_i,
       col = "lightblue", border = "white")
}

# ---- Frequency tables and pie charts for each qualitative variable ----
for (i in seq_len(ncol(qualit_data))) {
  col_i <- colnames(qualit_data)[i]
  freq_table <- table(qualit_data[, i], useNA = "ifany")
  prob_table <- prop.table(freq_table)
  cat("\nQualitative variable:", col_i, "\n")
  print(freq_table)
  print(prob_table)
  save_csv(data.frame(category = names(freq_table),
                      count = as.numeric(freq_table),
                      proportion = as.numeric(prob_table)),
           paste0("frequency_", make.names(col_i)))
  labels_with_counts <- paste0(names(freq_table), " (n=", freq_table, ")")
  pie(freq_table, labels = labels_with_counts,
      main = paste("Distribution of", col_i, "(count)"))
}

cat("\nAnalysis completed. Results saved to:", result_dir, "\n")
"completed"

}, error = function(e) {
  cat("\n*** SCRIPT STOPPED WITH AN ERROR:", conditionMessage(e), "***\n")
  paste("failed -", conditionMessage(e))
}, finally = {
  while (dev.cur() > 1) dev.off()
  while (sink.number() > 0) sink()
  if (isOpen(log_con)) close(log_con)
})
