# ============================================================
# S_04 Performance Factor Analysis — polished & visualized
# ============================================================
cat("\014")
while (dev.cur() > 1) dev.off()
rm(list = ls())
gc()

library(ggplot2)
library(patchwork)
library(reshape2)

# --- Source helper plotting script (flexible location) ----------------------
helper_candidates <- c(
  "SecondDataSet/SRC_R_CodeSecondDataSets/plotpdf.R",
  "plotpdf.R",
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

plot_dir <- file.path(result_dir, "plots_S04")
if (!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

txt_file <- file.path(result_dir, "S_04_Performance_factor_summary.txt")
sink(txt_file, split = TRUE)
on.exit(while (sink.number() > 0) sink(), add = TRUE)

cat("=== S_04 Performance Factor Analysis ===\n")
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
# 1. Read data
# ============================================================
data.df1 <- read.csv("SecondDataSet/Source_DataSets_/SecondDataSetFull.csv",
                     header = TRUE, check.names = FALSE)
cat("Raw data:", nrow(data.df1), "rows x", ncol(data.df1), "cols\n")

data.df1 <- na.omit(data.df1)
cat("Complete rows:", nrow(data.df1), "\n\n")
if (nrow(data.df1) < 2) stop("Not enough complete rows to run S_04.")

to_num_df <- function(df) {
  as.data.frame(lapply(df, function(x) suppressWarnings(as.numeric(as.character(x)))))
}

# ============================================================
# 2. Factor subsets (same indices as original)
# ============================================================
subset.MR1 <- to_num_df(data.df1[, c(29, 26, 25, 38, 35), drop = FALSE])
subset.MR2 <- to_num_df(data.df1[, c(19, 18, 20, 21), drop = FALSE])
subset.MR3 <- to_num_df(data.df1[, c(10, 11, 12, 13, 14), drop = FALSE])
subset.MR4 <- to_num_df(data.df1[, c(30, 31, 32, 33), drop = FALSE])
subset.MR5 <- suppressWarnings(as.numeric(as.character(data.df1[, 24])))
subset.MR6 <- to_num_df(data.df1[, c(36, 28, 27), drop = FALSE])

cat("Subset summaries:\n")
print(summary(subset.MR1)); print(summary(subset.MR2)); print(summary(subset.MR3))
print(summary(subset.MR4)); print(summary(subset.MR5)); print(summary(subset.MR6))
cat("\n")

qual_col <- c(3, 4, 5, 6, 7, 8, 9, 15, 16, 17, 22, 23, 34, 37, 40, 41)
qual_col <- qual_col[qual_col <= ncol(data.df1)]

# ============================================================
# 3. Weighted SD + factor score functions (unchanged logic)
# ============================================================
weighted.sd <- function(x, w) {
  valid <- !is.na(x) & !is.na(w)
  x <- x[valid]; w <- w[valid]
  sum.w  <- sum(w)
  sum.w2 <- sum(w^2)
  denom  <- sum.w^2 - sum.w2
  if (length(x) < 2 || denom <= 0 || sum.w == 0) return(NA_real_)
  mean.w <- sum(x * w) / sum.w
  sqrt((sum.w / denom) * sum(w * (x - mean.w)^2))
}

re.scale <- function(f.scores, raw.data, loadings) {
  f_sd <- stats::sd(f.scores, na.rm = TRUE)
  if (is.na(f_sd) || f_sd == 0) stop("Factor scores have zero or NA standard deviation.")
  fz.scores <- (f.scores - mean(f.scores, na.rm = TRUE)) / f_sd
  means <- apply(raw.data, 1, stats::weighted.mean, w = loadings, na.rm = TRUE)
  sds   <- apply(raw.data, 1, weighted.sd, w = loadings)
  grand.mean <- mean(means, na.rm = TRUE)
  grand.sd   <- mean(sds, na.rm = TRUE)
  (fz.scores * grand.sd) + grand.mean
}

get.scores.fun <- function(data) {
  fact <- factanal(data, factors = 1, scores = "regression")
  f.scores <- fact$scores[, 1]
  f.loads  <- abs(fact$loadings[, 1])
  rescaled.scores <- re.scale(f.scores, data, f.loads)
  list(rescaled.scores = rescaled.scores, factor.loadings = f.loads)
}

# ============================================================
# 4. Compute rescaled factor scores
# ============================================================
res_MR3 <- get.scores.fun(subset.MR3)
sensitivity.IEQ.change <- res_MR3$rescaled.scores
cat("\nsensitivity.IEQ.change:\n"); print(summary(sensitivity.IEQ.change))

res_MR2 <- get.scores.fun(subset.MR2)
high.performance <- res_MR2$rescaled.scores
cat("\nhigh.performance:\n"); print(summary(high.performance))

res_MR4 <- get.scores.fun(subset.MR4)
belief.about.IEQ <- res_MR4$rescaled.scores
cat("\nbelief.about.IEQ:\n"); print(summary(belief.about.IEQ))

res_MR1 <- get.scores.fun(subset.MR1)
effect.on.performancedue.light.noise <- res_MR1$rescaled.scores
cat("\neffect.on.performancedue.light.noise:\n"); print(summary(effect.on.performancedue.light.noise))

res_MR6 <- get.scores.fun(subset.MR6)
decreas.Perf.due.air.therm <- res_MR6$rescaled.scores
cat("\ndecreas.Perf.due.air.therm:\n"); print(summary(decreas.Perf.due.air.therm))

# ============================================================
# 5. Loadings export
# ============================================================
loadings_list <- list(
  MR1 = res_MR1$factor.loadings,
  MR2 = res_MR2$factor.loadings,
  MR3 = res_MR3$factor.loadings,
  MR4 = res_MR4$factor.loadings,
  MR6 = res_MR6$factor.loadings
)
loadings_df <- do.call(rbind, lapply(names(loadings_list), function(nm) {
  data.frame(
    factor = nm,
    item = names(loadings_list[[nm]]),
    loading = as.numeric(loadings_list[[nm]]),
    stringsAsFactors = FALSE
  )
}))
write.csv(loadings_df, file.path(result_dir, "S_04_factor_loadings.csv"), row.names = FALSE)

# ============================================================
# 6. Combined factor score frame + summary
# ============================================================
nuemaric.data <- data.frame(
  effect.on.performancedue.light.noise = effect.on.performancedue.light.noise,
  high.performance = high.performance,
  sensitivity.IEQ.change = sensitivity.IEQ.change,
  belief.about.IEQ = belief.about.IEQ,
  subset.MR5 = subset.MR5,
  decreas.Perf.due.air.therm = decreas.Perf.due.air.therm
)

factor_summary_df <- data.frame(
  factor = colnames(nuemaric.data),
  n      = sapply(nuemaric.data, function(x) sum(!is.na(x))),
  mean   = sapply(nuemaric.data, mean, na.rm = TRUE),
  sd     = sapply(nuemaric.data, stats::sd, na.rm = TRUE),
  median = sapply(nuemaric.data, stats::median, na.rm = TRUE),
  min    = sapply(nuemaric.data, min, na.rm = TRUE),
  max    = sapply(nuemaric.data, max, na.rm = TRUE),
  stringsAsFactors = FALSE
)
write.csv(factor_summary_df, file.path(result_dir, "S_04_factor_summary.csv"), row.names = FALSE)

new.Factored.Data <- cbind(data.df1[, qual_col, drop = FALSE], nuemaric.data)
write.csv(new.Factored.Data, file.path(result_dir, "S_04_factored_data.csv"), row.names = FALSE)

# ============================================================
# 7. VISUALIZATION — factor-level overview
# ============================================================
# 7a. Density of each factor score
nf_long <- melt(nuemaric.data, variable.name = "factor", value.name = "score")

p_factor_density <- ggplot(nf_long, aes(x = score, fill = factor)) +
  geom_density(alpha = 0.5) +
  facet_wrap(~ factor, scales = "free") +
  labs(title = "Distribution of Rescaled Factor Scores",
       x = "Factor Score", y = "Density") +
  theme_minimal() +
  theme(legend.position = "none")
save_plot(p_factor_density, "S04_factor_density.png", width = 12, height = 8)
print(p_factor_density)

# 7b. Boxplot of factor scores
p_factor_box <- ggplot(nf_long, aes(x = factor, y = score, fill = factor)) +
  geom_boxplot(alpha = 0.8) +
  labs(title = "Boxplots of Rescaled Factor Scores",
       x = "Factor", y = "Score") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "none")
save_plot(p_factor_box, "S04_factor_boxplot.png", width = 12, height = 6)
print(p_factor_box)

# 7c. Mean ± SD bar
p_factor_mean <- ggplot(factor_summary_df,
                        aes(x = reorder(factor, mean), y = mean)) +
  geom_col(fill = "steelblue") +
  geom_errorbar(aes(ymin = mean - sd, ymax = mean + sd), width = 0.2) +
  geom_text(aes(label = round(mean, 2)), hjust = -0.2, size = 3.3) +
  coord_flip() +
  labs(title = "Factor Mean \u00b1 SD", x = NULL, y = "Mean \u00b1 SD") +
  theme_minimal()
save_plot(p_factor_mean, "S04_factor_mean_sd.png", width = 10, height = 6)
print(p_factor_mean)

# 7d. Factor correlation heatmap
fac_cor <- cor(nuemaric.data, use = "pairwise.complete.obs")
fac_cor_long <- melt(fac_cor, varnames = c("Factor1","Factor2"), value.name = "Correlation")
p_fac_cor <- ggplot(fac_cor_long, aes(x = Factor1, y = Factor2, fill = Correlation)) +
  geom_tile() +
  geom_text(aes(label = round(Correlation, 2)), size = 3.3) +
  scale_fill_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0) +
  labs(title = "Factor Score Correlation Heatmap",
       x = NULL, y = NULL) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
save_plot(p_fac_cor, "S04_factor_correlation_heatmap.png", width = 9, height = 7)
print(p_fac_cor)

# 7e. Loadings bar
p_loadings <- ggplot(loadings_df,
                     aes(x = reorder(item, loading), y = loading, fill = factor)) +
  geom_col(show.legend = TRUE) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray40") +
  geom_text(aes(label = round(loading, 2)), hjust = -0.15, size = 2.6) +
  coord_flip() +
  labs(title = "Absolute Factor Loadings per Item",
       x = "Item", y = "|Loading|", fill = "Factor") +
  theme_minimal() +
  theme(axis.text.y = element_text(size = 6))
save_plot(p_loadings, "S04_factor_loadings.png", width = 11, height = 10)
print(p_loadings)

# 7f. Correlation heatmap of all factor scores and qualitative variables
num_idx <- (n_qual_placeholder <- length(qual_col) + 1):ncol(new.Factored.Data)
qual_long <- list()
for (j in seq_along(qual_col)) {
  cn <- colnames(new.Factored.Data)[j]
  freq <- table(new.Factored.Data[[cn]], useNA = "ifany")
  if (length(freq) == 0) next
  qual_long[[cn]] <- data.frame(
    variable = cn,
    category = names(freq),
    count    = as.integer(freq),
    stringsAsFactors = FALSE
  )
}
if (length(qual_long) > 0) {
  qual_df <- do.call(rbind, qual_long)
  p_qual <- ggplot(qual_df, aes(x = category, y = count, fill = category)) +
    geom_col(show.legend = FALSE) +
    geom_text(aes(label = count), vjust = -0.4, size = 2.8) +
    facet_wrap(~ variable, scales = "free_x", ncol = 3) +
    labs(title = "Categorical Distributions (grouping variables)",
         x = NULL, y = "Count") +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 60, hjust = 1, size = 7))
  save_plot(p_qual, "S04_categorical_distributions.png", width = 16, height = 12)
  print(p_qual)
}

# ============================================================
# 8. Grouped density plots (original logic, kept) + PNGs
# ============================================================
pdf_file <- file.path(result_dir, "S_04_Performance_factor_plots.pdf")
pdf(pdf_file, width = 12, height = 9)

for (j in seq_len(length(qual_col))) {
  plot_list <- list()
  group_name <- colnames(new.Factored.Data)[j]
  
  for (i in num_idx) {
    num_name <- colnames(new.Factored.Data)[i]
    
    p <- tryCatch(
      plot_density_by_group(
        new.Factored.Data,
        numeric_var = num_name,
        group_var   = group_name,
        caption_text = paste("Density plot of", num_name),
        plot_title   = paste("Density by", group_name),
        custom_colors = NULL
      ),
      error = function(e) { cat("plot_density_by_group failed for", num_name,
                                "/", group_name, ":", conditionMessage(e), "\n"); NULL }
    )
    
    if (!is.null(p)) {
      plot_list[[length(plot_list) + 1]] <- p
      save_plot(p, sprintf("density_%s_%s.png",
                           gsub("[^A-Za-z0-9]", "_", group_name),
                           gsub("[^A-Za-z0-9]", "_", num_name)),
                width = 10, height = 8)
    }
  }
  
  if (length(plot_list) > 0) {
    grid_plots <- wrap_plots(plot_list, ncol = 2)
    print(grid_plots)
  }
}

dev.off()

# ============================================================
# 9. Missingness diagnostic
# ============================================================
miss_df <- data.frame(
  variable = names(new.Factored.Data),
  pct_missing = round(100 * sapply(new.Factored.Data, function(x) mean(is.na(x))), 2),
  stringsAsFactors = FALSE
)
write.csv(miss_df, file.path(result_dir, "S_04_missingness.csv"), row.names = FALSE)

p_miss <- ggplot(miss_df, aes(x = reorder(variable, pct_missing), y = pct_missing)) +
  geom_col(fill = "tomato") +
  coord_flip() +
  labs(title = "Missing Data (%) per Variable",
       x = "Variable", y = "% Missing") +
  theme_minimal() +
  theme(axis.text.y = element_text(size = 6))
save_plot(p_miss, "S04_missingness.png", width = 10, height = 12)
print(p_miss)

# ============================================================
# 10. Finish
# ============================================================
cat("\nSaved PDF :", pdf_file, "\n")
cat("Saved PNGs in:", plot_dir, "\n")
cat("Saved TXT :", txt_file, "\n")
cat("Saved CSVs in:", result_dir, "\n")
cat("Files written (S_04 + plots):\n")
print(list.files(result_dir, pattern = "^S_04", full.names = FALSE))

while (sink.number() > 0) sink()