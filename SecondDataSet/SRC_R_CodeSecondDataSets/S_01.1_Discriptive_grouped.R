# ============================================================
# S_01.1 Grouped Descriptive Analysis — polished & visualized
# ============================================================
cat("\014")
while (dev.cur() > 1) dev.off()
rm(list = ls())
gc()

library(readxl)
library(ggplot2)
library(ggtext)
library(psych)
library(patchwork)
library(dplyr)
library(reshape2)

# --- Source helper plotting script ------------------------------------------
helper_candidates <- c(
  "plotpdf.R",
  "SecondDataSet/SRC_R_CodeSecondDataSets/plotpdf.R",
  file.path(path.expand(
    "/home/meqdad/Dropbox/Code packages/Research result-Sreejt-Meqdad/Analysis/analysis with sreajeth/SecondDataSet/result"
  ), "plotpdf.R")
)
helper_found <- helper_candidates[file.exists(helper_candidates)][1]
if (!is.na(helper_found)) {
  source(helper_found)
  cat("Sourced plotting helper:", helper_found, "\n")
} else {
  stop("plotpdf.R not found; cannot load plot_density_by_group().")
}

# --- Output directory (as requested) ----------------------------------------
result_dir <- path.expand(
  "/home/meqdad/Dropbox/Code packages/Research result-Sreejt-Meqdad/Analysis/analysis with sreajeth/SecondDataSet/result"
)
if (!dir.exists(result_dir)) dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)
if (!dir.exists(result_dir)) stop("Could not create output directory: ", result_dir)

plot_dir <- file.path(result_dir, "plots_grouped")
if (!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

txt_file <- file.path(result_dir, "S_01.1_descriptive_grouped_summary.txt")
sink(txt_file, split = TRUE)
on.exit(while (sink.number() > 0) sink(), add = TRUE)

cat("=== S_01.1 Grouped Descriptive Analysis ===\n")
cat("Run timestamp:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
cat("Output directory:", result_dir, "\n")
cat("Plots directory :", plot_dir, "\n\n")

# --- Load data --------------------------------------------------------------
data <- as.data.frame(read_excel("SecondDataSet/Source_DataSets_/SecondDataSet-Cleaned-Final-Analyzed.xlsx"))

numaric_col <- c(10, 11, 12, 13, 14, 18, 19, 20, 21, 24, 25, 26,
                 27, 28, 29, 30, 31, 32, 33, 35, 36, 38)
qual_col    <- c(3, 4, 5, 6, 7, 8, 9, 15, 16, 17, 22, 23, 34, 37, 40, 41)

numaric_col <- numaric_col[numaric_col <= ncol(data)]
qual_col    <- qual_col[qual_col <= ncol(data)]

for (idx in numaric_col) {
  data[[idx]] <- suppressWarnings(as.numeric(as.character(data[[idx]])))
}

# --- Helper: safe plot save (PNG) -------------------------------------------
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
# 1. Grouped summary statistics
# ============================================================
summary_rows <- list()
for (j in qual_col) {
  g_name <- colnames(data)[j]
  g_vec  <- as.factor(data[[j]])
  for (i in numaric_col) {
    v_name <- colnames(data)[i]
    v_vec  <- data[[i]]
    valid  <- !is.na(v_vec) & !is.na(g_vec)
    if (any(valid)) {
      spl <- split(v_vec[valid], droplevels(g_vec[valid]))
      for (lvl in names(spl)) {
        vals <- spl[[lvl]]
        summary_rows[[length(summary_rows) + 1]] <- data.frame(
          group_var   = g_name,
          group_level = lvl,
          numeric_var = v_name,
          n           = length(vals),
          mean        = mean(vals, na.rm = TRUE),
          sd          = if (length(vals) > 1) stats::sd(vals, na.rm = TRUE) else NA_real_,
          median      = stats::median(vals, na.rm = TRUE),
          min         = min(vals, na.rm = TRUE),
          max         = max(vals, na.rm = TRUE),
          stringsAsFactors = FALSE
        )
      }
    }
  }
}

grouped_summary_df <- if (length(summary_rows) > 0) do.call(rbind, summary_rows) else data.frame()
csv_file <- file.path(result_dir, "S_01.1_grouped_summary_stats.csv")
write.csv(grouped_summary_df, file = csv_file, row.names = FALSE)
cat("Grouped summary rows exported:", nrow(grouped_summary_df), "\n")
if (nrow(grouped_summary_df) > 0) print(head(grouped_summary_df, 20))

# ============================================================
# 2. Visual summary — group-level means (ggplot)
# ============================================================
if (nrow(grouped_summary_df) > 0) {
  # Mean by group for each numeric variable, faceted by numeric_var
  p_group_means <- ggplot(grouped_summary_df,
                          aes(x = group_level, y = mean, fill = group_level)) +
    geom_col(width = 0.7) +
    geom_errorbar(aes(ymin = mean - sd, ymax = mean + sd),
                  width = 0.2, na.rm = TRUE) +
    facet_grid(numeric_var ~ group_var, scales = "free", space = "free") +
    labs(title = "Grouped Means \u00b1 SD (numeric vars by categorical groups)",
         x = NULL, y = "Mean \u00b1 SD") +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 60, hjust = 1, size = 7),
          axis.text.y = element_text(size = 7),
          strip.text = element_text(size = 7),
          legend.position = "none")
  save_plot(p_group_means, "summary_grouped_means.png", width = 18, height = 22)
  
  # Heatmap of means: numeric_var x (group_var + level)
  grouped_summary_df$group_level <- factor(grouped_summary_df$group_level)
  p_heat <- ggplot(grouped_summary_df,
                   aes(x = group_level, y = numeric_var, fill = mean)) +
    geom_tile() +
    facet_grid(. ~ group_var, scales = "free_x", space = "free_x") +
    scale_fill_gradient2(low = "blue", mid = "white", high = "red",
                         midpoint = mean(grouped_summary_df$mean, na.rm = TRUE)) +
    labs(title = "Mean Heatmap: Numeric Variables x Group Levels",
         x = NULL, y = "Numeric Variable", fill = "Mean") +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 60, hjust = 1, size = 7),
          axis.text.y = element_text(size = 8),
          strip.text = element_text(size = 8))
  save_plot(p_heat, "summary_grouped_means_heatmap.png", width = 18, height = 20)
}

# ============================================================
# 3. Grouped density plots (original logic, kept)
# ============================================================
pdf_file <- file.path(result_dir, "S_01.1_descriptive_grouped_plots.pdf")
pdf(pdf_file, width = 12, height = 9)

# 3a. Named variable blocks
var_blocks <- list(
  sens   = if (ncol(data) >= 14) colnames(data)[11:14] else character(0),
  effect = if (ncol(data) >= 21) colnames(data)[18:21] else character(0),
  perf   = if (ncol(data) >= 29) colnames(data)[26:29] else character(0),
  impact = if (ncol(data) >= 33) colnames(data)[30:33] else character(0)
)

for (j in qual_col) {
  group_name <- colnames(data)[j]
  
  for (blk_name in names(var_blocks)) {
    vars <- var_blocks[[blk_name]]
    if (length(vars) == 0) next
    
    plot_list <- list()
    for (v in vars) {
      p <- tryCatch(
        plot_density_by_group(
          data, numeric_var = v, group_var = group_name,
          caption_text = paste("Density plot of", v),
          plot_title   = paste("Density by", group_name),
          custom_colors = NULL
        ),
        error = function(e) { cat("plot_density_by_group failed for", v,
                                  "/", group_name, ":", conditionMessage(e), "\n"); NULL }
      )
      if (!is.null(p)) {
        plot_list[[length(plot_list) + 1]] <- p
        save_plot(p, sprintf("density_%s_%s_%s.png",
                             blk_name,
                             gsub("[^A-Za-z0-9]", "_", group_name),
                             gsub("[^A-Za-z0-9]", "_", v)),
                  width = 9, height = 7)
      }
    }
    
    if (length(plot_list) > 0) {
      print(wrap_plots(plot_list, ncol = 2))
    }
  }
}

# 3b. Other-variable block (original logic, kept)
otherVar <- c(10, 24, 25, 35, 36, 38)
otherVar <- otherVar[otherVar <= ncol(data)]

for (j in qual_col) {
  group_name <- colnames(data)[j]
  plot_list_others <- list()
  for (i in otherVar) {
    v <- colnames(data)[i]
    p <- tryCatch(
      plot_density_by_group(
        data, numeric_var = v, group_var = group_name,
        caption_text = paste("Density plot of", v),
        plot_title   = paste("Density by", group_name),
        custom_colors = NULL
      ),
      error = function(e) { cat("plot_density_by_group failed for", v,
                                "/", group_name, ":", conditionMessage(e), "\n"); NULL }
    )
    if (!is.null(p)) {
      plot_list_others[[length(plot_list_others) + 1]] <- p
      save_plot(p, sprintf("density_others_%s_%s.png",
                           gsub("[^A-Za-z0-9]", "_", group_name),
                           gsub("[^A-Za-z0-9]", "_", v)),
                width = 9, height = 7)
    }
  }
  if (length(plot_list_others) > 0) {
    print(wrap_plots(plot_list_others, ncol = 2))
  }
}

# ============================================================
# 4. Categorical distribution overview (new)
# ============================================================
qual_long <- list()
for (j in qual_col) {
  col_name <- colnames(data)[j]
  vec <- as.character(data[[j]])
  freq <- table(vec, useNA = "ifany")
  if (length(freq) == 0) next
  qual_long[[col_name]] <- data.frame(
    variable = col_name,
    category = names(freq),
    count    = as.integer(freq),
    stringsAsFactors = FALSE
  )
}
if (length(qual_long) > 0) {
  qual_df <- do.call(rbind, qual_long)
  qual_df$category <- factor(qual_df$category, levels = unique(qual_df$category))
  
  p_qual <- ggplot(qual_df, aes(x = category, y = count, fill = category)) +
    geom_col(show.legend = FALSE) +
    geom_text(aes(label = count), vjust = -0.4, size = 2.8) +
    facet_wrap(~ variable, scales = "free_x", ncol = 3) +
    labs(title = "Categorical Distributions per Grouping Variable",
         x = NULL, y = "Count") +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 60, hjust = 1, size = 7),
          strip.text = element_text(size = 8))
  save_plot(p_qual, "summary_categorical_distributions.png", width = 16, height = 12)
  print(p_qual)
}

# ============================================================
# 5. Missingness per column (new, quick diagnostic)
# ============================================================
miss_df <- data.frame(
  variable    = names(data),
  pct_missing = round(100 * sapply(data, function(x) mean(is.na(x))), 2),
  stringsAsFactors = FALSE
)
write.csv(miss_df, file.path(result_dir, "S_01.1_missingness.csv"), row.names = FALSE)

p_miss <- ggplot(miss_df, aes(x = reorder(variable, pct_missing), y = pct_missing)) +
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
cat("Saved CSV :", csv_file, "\n")
cat("Saved missingness CSV:", file.path(result_dir, "S_01.1_missingness.csv"), "\n")
cat("Files written (S_01.1 + plots):\n")
print(list.files(result_dir, pattern = "^S_01\\.1", full.names = FALSE))

while (sink.number() > 0) sink()
