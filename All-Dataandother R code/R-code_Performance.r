# Performance under adverse Indoor Environmental quality
# Builds a rescaled factor score for the four performance items.
# Run from this folder: Rscript "R-code_Performance.r"

while (dev.cur() > 1) dev.off()
rm(list = ls())

# ==============================================================================
# OUTPUT SETUP: all printed text, plots and tables are saved to ./result/
# ==============================================================================
result_dir <- file.path(getwd(), "result", "R-code_Performance")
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

library(plyr)
library(readxl)

cat("Run started:", format(Sys.time()), "\n")

# ---- Read the data (original absolute path first, then local copies) ----
find_file <- function(paths) {
  for (p in paths) if (file.exists(p)) return(p)
  NULL
}
csv_path <- find_file(c(
  "/home/meqdad/Dropbox/Code packages/Research result-Sreejt-Meqdad/Analysis/Meqdad_Analysis_Phase_1_V1/Performance.csv",
  "Performance.csv",
  "../Meqdad_Analysis_Phase_1_V1/Performance.csv"
))
if (!is.null(csv_path)) {
  cat("Data file:", csv_path, "\n")
  data.df1 <- read.csv(csv_path, ",", header = TRUE)
  subset.2 <- data.df1[, 1:4]
  names(subset.2) <- paste0("Performance_", LETTERS[1:4])
} else {
  xlsx_path <- find_file(c("First Data Set.xlsx",
                           "../FirstDataSet/First Data Set.xlsx"))
  if (is.null(xlsx_path)) {
    stop("Performance.csv is not found and no local First Data Set.xlsx is available.")
  }
  cat("Performance.csv not found. Using performance items from:", xlsx_path, "\n")
  raw <- as.data.frame(readxl::read_excel(xlsx_path, sheet = "Real question"))
  perf_cols <- c(13, 14, 15, 16)
  subset.2 <- as.data.frame(lapply(raw[, perf_cols, drop = FALSE], as.numeric))
  names(subset.2) <- c("Performance_under_AQ", "Performance_under_TC",
                       "Performance_under_LQ", "Performance_under_SQ")
}
subset.2 <- na.omit(subset.2)
cat("Rows used:", nrow(subset.2), "\n\n")

print(summary(subset.2))
save_csv(data.frame(variable = names(subset.2),
                    t(as.data.frame(lapply(subset.2, summary)))),
         "performance_item_summary")

# "weighted.sd" takes the vector of values (x) and the weights (w), which are
# the loadings here, and returns the weighted standard deviation of x.
weighted.sd <- function(x, w) {
  sum.w <- sum(w)
  sum.w2 <- sum(w^2)
  mean.w <- sum(x * w) / sum(w)
  x.sd.w <- sqrt((sum.w / (sum.w^2 - sum.w2)) * sum(w * (x - mean.w)^2))
  return(x.sd.w)
}
# "re.scale" puts the scores back into the metric of the original questions.
re.scale <- function(f.scores, raw.data, loadings) {
  fz.scores <- (f.scores - mean(f.scores)) / sd(f.scores)
  means <- apply(raw.data, 1, weighted.mean, w = loadings)
  sds <- apply(raw.data, 1, weighted.sd, w = loadings)
  grand.mean <- mean(means)
  grand.sd <- mean(sds)
  final.scores <- ((fz.scores * grand.sd) + grand.mean)
  return(final.scores)
}
get.scores.fun <- function(data) {
  fact <- factanal(data, factors = 1, scores = "regression")
  f.scores <- fact$scores[, 1]
  f.loads <- abs(fact$loadings[, 1])
  rescaled.scores <- re.scale(f.scores, data, f.loads)
  output.list <- list(rescaled.scores, f.loads)
  names(output.list) <- c("rescaled.scores", "factor.loadings")
  return(output.list)
}

score_result <- get.scores.fun(subset.2)
performance <- score_result$rescaled.scores
loadings <- score_result$factor.loadings

cat("\nPerformance factor score summary:\n")
print(summary(performance))
cat("\nFactor loadings:\n")
print(round(loadings, 3))

save_csv(data.frame(item = names(loadings), loading = as.numeric(loadings)),
         "factor_loadings")
save_csv(data.frame(id = seq_along(performance),
                    factor_score = as.numeric(fact_scores <- {
                      fact <- factanal(subset.2, factors = 1, scores = "regression")
                      fact$scores[, 1]
                    }),
                    rescaled_performance = as.numeric(performance)),
         "rescaled_performance_scores")

# ---- Plots ----
# Boxplot of the four performance items
boxplot(subset.2, las = 2, col = "lightblue",
        main = "Distribution of the four performance items",
        ylab = "Response (1-5)")

# Histogram + density of the rescaled performance score
hist(performance, breaks = 15, col = "lightblue", border = "white",
     main = "Rescaled performance score", xlab = "Rescaled performance")
lines(density(performance), col = "blue", lwd = 2)

# Bar plot of factor loadings
bp <- barplot(loadings, names.arg = names(loadings), las = 2,
              col = "#4DA6FF", ylim = c(0, 1),
              main = "Factor loadings (one-factor model)",
              ylab = "Loading")
text(bp, loadings, labels = round(loadings, 2), pos = 3)

# Normal Q-Q plot of the rescaled score
qqnorm(performance, main = "Normal Q-Q plot: rescaled performance",
       pch = 19, col = "#8073AC")
qqline(performance, col = "red", lwd = 2)

summ_txt <- c(
  "PERFORMANCE FACTOR SCORE - SUMMARY",
  paste("Generated:", format(Sys.time())),
  paste("Rows used:", nrow(subset.2)),
  "",
  "Item summary:",
  capture.output(print(summary(subset.2))),
  "",
  "Performance score summary:",
  capture.output(print(summary(performance))),
  "",
  "Factor loadings:",
  capture.output(print(round(loadings, 3)))
)
writeLines(summ_txt, file.path(result_dir, "summary_results.txt"))

cat("\nAnalysis completed. Results saved to:", result_dir, "\n")

}, error = function(e) {
  cat("\n*** SCRIPT STOPPED WITH AN ERROR:", conditionMessage(e), "***\n")
}, finally = {
  while (dev.cur() > 1) dev.off()
  while (sink.number() > 0) sink()
  if (isOpen(log_con)) close(log_con)
})
