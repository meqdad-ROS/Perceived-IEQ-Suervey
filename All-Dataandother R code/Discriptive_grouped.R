cat("\014")  # clear console
while (dev.cur() > 1) dev.off()  # clear all plot devices
rm(list = ls())  # clear all environment variables

# Descriptive analysis using R
# Explores median, mean, standard deviation and plots densities of numeric
# variables grouped by qualitative variables.

# ==============================================================================
# OUTPUT SETUP: all printed text, plots and tables are saved to ./result/
# ==============================================================================
result_dir <- file.path(getwd(), "result", "Discriptive_grouped")
dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)
log_con <- file(file.path(result_dir, "console_log.txt"), open = "wt")
sink(log_con, type = "output", split = TRUE)
pdf(file.path(result_dir, "plots.pdf"), width = 11, height = 8.5)

tryCatch({

library(readxl)  # Load excel library
library(ggplot2) # Load ggplot2 package for plotting
library(ggtext)  # Load ggtext package
library(psych)
library(patchwork)
library(dplyr)

# NOTE: source file is not in this folder. Keep the original line; if that path
# does not exist, fall back to the copy inside the FirstDataSet folder.
if (file.exists("SecondDataSet/plotpdf.R")) {
  source("SecondDataSet/plotpdf.R")
} else {
  source("../FirstDataSet/plotpdf.R")
}

# ---- Read the data (try the original path first, then other known copies) ----
find_file <- function(paths) {
  for (p in paths) if (file.exists(p)) return(p)
  NULL
}
data_path <- find_file(c(
  "SecondDataSet/SecondDataSetFull.csv",
  "../SecondDataSet/Source_DataSets_/SecondDataSetFull.csv",
  "Second Data Set.xlsx",
  "Second Data Set 001.xlsx",
  "First Data Set.xlsx"
))
if (is.null(data_path)) {
  stop("No data file found. Expected SecondDataSet/SecondDataSetFull.csv or a local xlsx file.")
}
cat("Data file:", data_path, "\n")
if (grepl("\\.xlsx?$", data_path)) {
  data <- readxl::read_excel(data_path, sheet = 1)
} else {
  data <- read.csv(data_path, header = TRUE, stringsAsFactors = FALSE)
}
data <- as.data.frame(data)
cat("Rows:", nrow(data), " Columns:", ncol(data), "\n\n")

# ---- Choose qualitative grouping columns and numeric variables ----
# Original qualitative block = columns 2..8 (first data set shape) or 3..9
# (second data set shape). Select the one that fits the loaded data.
if ("AQ sensitivity" %in% names(data)) {
  qual_col <- c(2:8)
} else {
  qual_col <- c(3:9)
}
qual_col <- qual_col[qual_col <= ncol(data)]

# Numeric Likert-like columns: mostly numeric, between 2 and 7 distinct values
other_cols <- setdiff(seq_len(ncol(data)), qual_col)
is_likert <- vapply(other_cols, function(i) {
  v <- suppressWarnings(as.numeric(data[[i]]))
  mean(is.na(v)) < 0.2 && length(unique(na.omit(v))) >= 2 &&
    length(unique(na.omit(v))) <= 7
}, logical(1))
numeric_cols <- other_cols[is_likert]
cat("Qualitative columns used:", length(qual_col), "\n")
cat("Numeric columns used :", length(numeric_cols), "\n")
cat("  ", paste(colnames(data)[numeric_cols], collapse = ", "), "\n\n")

# ---- Export descriptive statistics and frequency tables to CSV ----
num_summary <- do.call(rbind, lapply(numeric_cols, function(i) {
  v <- suppressWarnings(as.numeric(data[[i]]))
  data.frame(variable = colnames(data)[i],
             n = sum(!is.na(v)),
             mean = mean(v, na.rm = TRUE),
             sd = sd(v, na.rm = TRUE),
             median = median(v, na.rm = TRUE),
             q1 = unname(quantile(v, 0.25, na.rm = TRUE)),
             q3 = unname(quantile(v, 0.75, na.rm = TRUE)),
             min = min(v, na.rm = TRUE),
             max = max(v, na.rm = TRUE))
}))
print(num_summary, row.names = FALSE, digits = 3)
utils::write.csv(num_summary, file.path(result_dir, "numeric_summary.csv"),
                 row.names = FALSE)

for (j in qual_col) {
  freq <- table(data[[j]], useNA = "ifany")
  utils::write.csv(data.frame(category = names(freq),
                              count = as.numeric(freq),
                              proportion = as.numeric(prop.table(freq))),
                   file.path(result_dir,
                             paste0("frequency_", make.names(colnames(data)[j]), ".csv")),
                   row.names = FALSE)
  cat("\nFrequency table:", colnames(data)[j], "\n")
  print(freq)
}

# ---- Density plots grouped by each qualitative variable (4 per page) ----
for (j in qual_col) {
  grp_name <- colnames(data)[j]
  grp <- data[[j]]
  if (length(unique(na.omit(grp))) < 2) {
    cat("\nSkipping group variable (fewer than 2 groups):", grp_name, "\n")
    next
  }
  chunks <- split(numeric_cols, ceiling(seq_along(numeric_cols) / 4))
  for (ch in chunks) {
    plot_list <- lapply(ch, function(i) {
      col_i <- colnames(data)[i]
      tmp <- data
      tmp[[col_i]] <- suppressWarnings(as.numeric(tmp[[col_i]]))
      plot_density_by_group(tmp,
                            numeric_var = col_i,
                            group_var = grp_name,
                            caption_text = paste("Density plot of", col_i),
                            plot_title = paste("Density by different", grp_name),
                            custom_colors = NULL)
    })
    grid_plot <- patchwork::wrap_plots(plot_list, ncol = 2)
    print(grid_plot)
  }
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
