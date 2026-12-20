# Density plots of the numeric survey items by a grouping variable.
# This file was empty. It now reads the local First Data Set.xlsx file and
# writes plots (PDF), tables (CSV) and a text log to result/R-code_DensityPlot.

while (dev.cur() > 1) dev.off()
rm(list = ls())

# ==============================================================================
# OUTPUT SETUP: all printed text, plots and tables are saved to ./result/
# ==============================================================================
result_dir <- file.path(getwd(), "result", "R-code_DensityPlot")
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

suppressPackageStartupMessages({
  library(readxl)
  library(ggplot2)
})

cat("Run started:", format(Sys.time()), "\n")

# ---- Read the data ----
find_file <- function(paths) {
  for (p in paths) if (file.exists(p)) return(p)
  NULL
}
data_path <- find_file(c("First Data Set.xlsx",
                         "../FirstDataSet/First Data Set.xlsx",
                         "Second Data Set.xlsx"))
if (is.null(data_path)) {
  stop("No data file found in this folder.")
}
cat("Data file:", data_path, "\n")
sheets <- readxl::excel_sheets(data_path)
sheet_use <- if ("Real question" %in% sheets) "Real question" else sheets[1]
cat("Sheet:", sheet_use, "\n")
data <- as.data.frame(readxl::read_excel(data_path, sheet = sheet_use))
cat("Rows:", nrow(data), " Columns:", ncol(data), "\n\n")

# ---- Choose numeric Likert columns and the grouping variable ----
num_cols <- names(data)[vapply(data, function(x) {
  v <- suppressWarnings(as.numeric(x))
  mean(is.na(v)) < 0.2 && length(unique(na.omit(v))) >= 2 &&
    length(unique(na.omit(v))) <= 7
}, logical(1))]
if (length(num_cols) == 0) stop("No numeric Likert columns were found.")
group_var <- if ("Gender" %in% names(data)) "Gender" else {
  chr <- names(data)[vapply(data, function(x) is.character(x) || is.factor(x),
                            logical(1))]
  chr <- chr[vapply(chr, function(nm) {
    k <- length(unique(na.omit(data[[nm]])))
    k >= 2 && k <= 8
  }, logical(1))]
  if (length(chr) == 0) stop("No grouping variable was found.")
  chr[1]
}
cat("Grouping variable:", group_var, "\n")
cat("Numeric variables :", length(num_cols), "\n")
cat("  ", paste(num_cols, collapse = ", "), "\n\n")

# ---- Descriptive statistics (overall and per group) ----
desc <- do.call(rbind, lapply(num_cols, function(nm) {
  v <- suppressWarnings(as.numeric(data[[nm]]))
  data.frame(variable = nm, n = sum(!is.na(v)),
             mean = mean(v, na.rm = TRUE), sd = sd(v, na.rm = TRUE),
             median = median(v, na.rm = TRUE),
             q1 = unname(quantile(v, 0.25, na.rm = TRUE)),
             q3 = unname(quantile(v, 0.75, na.rm = TRUE)))
}))
print(desc, row.names = FALSE, digits = 3)
save_csv(desc, "numeric_descriptives")

grp <- factor(data[[group_var]])
grp_summary <- do.call(rbind, lapply(num_cols, function(nm) {
  v <- suppressWarnings(as.numeric(data[[nm]]))
  do.call(rbind, lapply(levels(grp), function(g) {
    vg <- v[grp == g]
    data.frame(variable = nm, group = g, n = sum(!is.na(vg)),
               mean = mean(vg, na.rm = TRUE), sd = sd(vg, na.rm = TRUE))
  }))
}))
print(grp_summary, row.names = FALSE, digits = 3)
save_csv(grp_summary, "group_means")

freq <- table(data[[group_var]], useNA = "ifany")
print(freq)
save_csv(data.frame(category = names(freq), count = as.numeric(freq),
                    proportion = as.numeric(prop.table(freq))),
         "group_frequencies")

# ---- Density plots: each numeric item by the grouping variable ----
for (nm in num_cols) {
  tmp <- data.frame(x = suppressWarnings(as.numeric(data[[nm]])),
                    group = factor(data[[group_var]]))
  tmp <- tmp[!is.na(tmp$x) & !is.na(tmp$group), , drop = FALSE]
  p <- ggplot(tmp, aes(x = x, fill = group)) +
    geom_density(alpha = 0.5) +
    theme_minimal(base_size = 13) +
    labs(x = nm, y = "Density",
         title = paste("Density of", nm, "by", group_var),
         fill = group_var)
  print(p)

  # Boxplot by group for the same item
  p2 <- ggplot(tmp, aes(x = group, y = x, fill = group)) +
    geom_boxplot(alpha = 0.7, outlier.size = 1) +
    theme_minimal(base_size = 13) +
    labs(x = group_var, y = nm,
         title = paste(nm, "by", group_var)) +
    theme(axis.text.x = element_text(angle = 30, hjust = 1))
  print(p2)
}

summ_txt <- c(
  "DENSITY PLOT ANALYSIS - SUMMARY",
  paste("Generated:", format(Sys.time())),
  paste("Data file:", normalizePath(data_path)),
  paste("Rows:", nrow(data), "| Grouping variable:", group_var),
  "",
  "Numeric variable descriptives:",
  capture.output(print(desc, row.names = FALSE, digits = 3)),
  "",
  "Group information:",
  capture.output(print(freq)),
  "",
  "Group means:",
  capture.output(print(grp_summary, row.names = FALSE, digits = 3))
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
