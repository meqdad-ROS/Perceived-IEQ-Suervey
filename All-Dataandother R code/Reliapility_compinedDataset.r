# Split half analysis
# Cronbach Alpha analysis
# Factor analysis

cat("\014")  # clear console
while (dev.cur() > 1) dev.off()  # clear all plot devices
rm(list = ls())  # clear all environment variables

# ==============================================================================
# OUTPUT SETUP: all printed text, plots and tables are saved to ./result/
# ==============================================================================
result_dir <- file.path(getwd(), "result", "Reliapility_compinedDataset")
dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)
log_con <- file(file.path(result_dir, "console_log.txt"), open = "wt")
sink(log_con, type = "output", split = TRUE)
pdf(file.path(result_dir, "plots.pdf"), width = 11, height = 8.5)

save_csv <- function(x, name) {
  df <- tryCatch(as.data.frame(x), error = function(e) NULL)
  if (!is.null(df)) {
    utils::write.csv(df, file.path(result_dir, paste0(name, ".csv")),
                     row.names = TRUE)
  }
}

tryCatch({

# setwd("/path/to/your/directory")
library(readxl)  # Load excel library
library(ggplot2) # Load ggplot2 package for plotting
library(ltm)
library(psych)
library(splithalf)
# NOTE: kept as it is (source file is in this folder and is used as is)
source("plottingFunctions.R")

# ---- Read the data (original path first, then known copies) ----
find_file <- function(paths) {
  for (p in paths) if (file.exists(p)) return(p)
  NULL
}
data_path <- find_file(c(
  "BothDataSets.csv",
  "../BothdataSets/Source_DataSets_/BothDataSets.csv",
  "../SecondDataSet/Source_DataSets_/BothDataSets.csv"
))
if (is.null(data_path)) {
  stop("No BothDataSets.csv file found.")
}
cat("Data file:", data_path, "\n")
data <- read.csv(data_path, header = TRUE)
cat("Rows:", nrow(data), " Columns:", ncol(data), "\n\n")

clean_data <- na.omit(data)
no_entry <- ncol(clean_data)
totla_col <- no_entry - 8

# performing split half test step by step on all the data (numarical data)
# grouped by odd and even entries
odd_cols <- seq(from = 9, to = no_entry - 1, by = 2)
even_cols <- seq(from = 10, to = no_entry, by = 2)

first_half <- sapply(clean_data[, odd_cols], as.numeric)
second_half <- sapply(clean_data[, even_cols], as.numeric)

# calculate correlation
split_cor <- diag(cor(first_half, second_half, use = "complete.obs",
                      method = "pearson"))
print("correlation of the two halves"); print(split_cor)
# Spearman-Brown adjustment
split_cor_adj <- ((2 * split_cor) / (1 + split_cor))
print("adjustment correlation"); print(split_cor_adj)
save_csv(data.frame(pair = seq_along(split_cor), split_half_cor = split_cor,
                    spearman_brown_adj = split_cor_adj),
         "split_half_correlation")

# Using the splitHalf function from psych package
numeric_data <- as.data.frame(sapply(clean_data[, 9:21], as.numeric))
numeric_data <- na.omit(numeric_data)
split_results <- splitHalf(numeric_data, raw = FALSE, brute = FALSE,
                           n.sample = 15000, covar = FALSE, check.keys = TRUE,
                           key = NULL, ci = .05, use = "pairwise")
print(guttman(numeric_data, key = NULL))
print(tenberge(numeric_data))
print(glb.fa(numeric_data, key = NULL))
# View results
print(split_results)
save_csv(data.frame(statistic = names(unlist(split_results)),
                    value = as.numeric(unlist(split_results))),
         "split_half_psych")

##/////////////////////////////////////////////////////////////////////////////
## ......................... Cronbach alpha-test
cronbach_alpha <- alpha(numeric_data, check.keys = TRUE)
print(cronbach_alpha)
save_csv(cronbach_alpha$total, "cronbach_alpha_total")
if (!is.null(cronbach_alpha$alpha.drop)) save_csv(cronbach_alpha$alpha.drop, "cronbach_alpha_drop")
if (!is.null(cronbach_alpha$item.stats)) save_csv(cronbach_alpha$item.stats, "cronbach_alpha_item_stats")

##/////////////////////////////////////////////////////////////////////////////
## ......................... Factor Analysis
# KMO Test
kmo_result <- KMO(numeric_data)
print(kmo_result)
save_csv(data.frame(statistic = names(unlist(kmo_result)),
                    value = as.numeric(unlist(kmo_result))),
         "kmo_result")

# Bartlett's Test
cor_matrix <- cor(numeric_data, use = "pairwise.complete.obs")
print(cor_matrix)
save_csv(cor_matrix, "correlation_matrix")

bartlett_result <- cortest.bartlett(cor_matrix, n = nrow(numeric_data), diag = TRUE)
print(bartlett_result)
save_csv(data.frame(statistic = names(unlist(bartlett_result)),
                    value = as.numeric(unlist(bartlett_result))),
         "bartlett_test")

# Factor Analysis (three theory-driven factors: Sensitivity, Performance, Effect)
fa_result <- fa(numeric_data, nfactors = 3, rotate = "varimax",
                use = "pairwise", cor = "cor")
print(fa_result)
L <- unclass(fa_result$loadings)
Lmat <- as.matrix(L)
save_csv(as.data.frame(round(Lmat, 3)), "factor_analysis_loadings")
save_csv(as.data.frame.matrix(fa_result$Vaccounted), "factor_analysis_variance")

# plots: factor diagram, scree plot and loading bar plot
fa.diagram(fa_result)
scree(numeric_data, factors = FALSE, main = "Scree plot of the 13 items")
bp_cols <- grDevices::hcl.colors(ncol(Lmat), "Dark 3")
barplot(t(abs(Lmat)), beside = FALSE, col = bp_cols,
        main = "Factor loadings (absolute values)", ylab = "Loading")
legend("topright", legend = colnames(Lmat), fill = bp_cols, bty = "n", cex = 0.8)

summ_txt <- c(
  "RELIABILITY AND FACTOR ANALYSIS - SUMMARY",
  paste("Generated:", format(Sys.time())),
  paste("Data file:", normalizePath(data_path)),
  paste("Rows used:", nrow(clean_data), "| Items:", ncol(numeric_data)),
  "",
  "Split-half correlation:",
  capture.output(print(split_cor)),
  "",
  "Cronbach alpha:",
  capture.output(print(cronbach_alpha$total)),
  "",
  "KMO:",
  capture.output(print(kmo_result)),
  "",
  "Bartlett test:",
  capture.output(print(bartlett_result)),
  "",
  "Factor analysis variance accounted:",
  capture.output(print(fa_result$Vaccounted))
)
writeLines(summ_txt, file.path(result_dir, "summary_results.txt"))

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
