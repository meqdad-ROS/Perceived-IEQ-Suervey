# ============================================================
# S_00 Reliability & Factor Analysis — with full visualization
# ============================================================

# --- Packages ---------------------------------------------------------------
library(readxl)
library(ggplot2)
library(ltm)
library(psych)
library(splithalf)
library(reshape2)
library(gridExtra)

# --- Output directory -------------------------------------------------------
result_dir <- path.expand(
  "/home/meqdad/Dropbox/Code packages/Research result-Sreejt-Meqdad/Analysis/analysis with sreajeth/SecondDataSet/result"
)
if (!dir.exists(result_dir)) dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)
if (!dir.exists(result_dir)) stop("Could not create output directory: ", result_dir)

plot_dir <- file.path(result_dir, "plots")
if (!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

# Source plotting helpers if present
plotting_helper <- file.path(result_dir, "plottingFunctions.R")
if (!file.exists(plotting_helper)) plotting_helper <- "plottingFunctions.R"
if (file.exists(plotting_helper)) {
  source(plotting_helper)
} else {
  warning("plottingFunctions.R not found; continuing without it.")
}

# --- Console capture --------------------------------------------------------
txt_file <- file.path(result_dir, "S_00_Reliability_summary.txt")
sink(txt_file, split = TRUE)
on.exit(while (sink.number() > 0) sink(), add = TRUE)

cat("=== S_00 Reliability & Combined Dataset Analysis ===\n")
cat("Run timestamp:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
cat("Output directory:", result_dir, "\n")
cat("Plots directory :", plot_dir, "\n\n")

# --- Load data --------------------------------------------------------------
data <- read_excel("SecondDataSet/Source_DataSets_/SecondDataSet-Cleaned-Final-Analyzed.xlsx",
                   sheet = "Form Responses 1")
if (interactive()) View(data)

clean_data <- na.omit(data)
numaric_col <- c(10, 11, 12, 13, 14, 18, 19, 20, 21, 24, 25, 26,
                 27, 28, 29, 30, 31, 32, 33, 35, 36, 38)
numaric_col <- numaric_col[numaric_col <= ncol(clean_data)]

numeric_df <- as.data.frame(lapply(clean_data[, numaric_col, drop = FALSE], function(x) {
  suppressWarnings(as.numeric(as.character(x)))
}))
numeric_df <- na.omit(numeric_df)
numeric_data <- as.matrix(numeric_df)
no_entry <- ncol(numeric_data)

cat("Rows after na.omit:", nrow(numeric_data), "| Numeric columns:", no_entry, "\n\n")
if (nrow(numeric_data) < 2 || no_entry < 2) {
  stop("Not enough data/items after coercion to run reliability analysis.")
}

# ============================================================
# 1. Split-half (odd vs even)
# ============================================================
pair_end  <- if (no_entry %% 2 == 0) no_entry else no_entry - 1
odd_cols  <- seq(from = 1, to = pair_end - 1, by = 2)
even_cols <- seq(from = 2, to = pair_end, by = 2)

first_half  <- numeric_data[, odd_cols,  drop = FALSE]
second_half <- numeric_data[, even_cols, drop = FALSE]

split_cor     <- diag(cor(first_half, second_half,
                          use = "pairwise.complete.obs", method = "pearson"))
split_cor_adj <- ifelse((1 + split_cor) != 0, (2 * split_cor) / (1 + split_cor), NA_real_)

split_df <- data.frame(
  odd_item  = colnames(first_half),
  even_item = colnames(second_half),
  pearson_r = as.numeric(split_cor),
  spearman_brown_adj = as.numeric(split_cor_adj),
  stringsAsFactors = FALSE
)

cat("--- Split-Half Correlations (Odd vs Even) ---\n")
print(split_df)
write.csv(split_df, file.path(result_dir, "S_00_split_half_correlations.csv"), row.names = FALSE)

# ============================================================
# 2. psych reliability family
# ============================================================
split_results <- psych::splitHalf(numeric_data, raw = FALSE, brute = FALSE,
                                  n.sample = 250, covar = FALSE,
                                  check.keys = TRUE, key = NULL,
                                  ci = 0.05, use = "pairwise")

guttman_res <- tryCatch(suppressWarnings(psych::guttman(numeric_data, key = NULL)),
                        error = function(e) { cat("guttman() failed:", conditionMessage(e), "\n"); NULL })
tenberge_res <- tryCatch(suppressWarnings(psych::tenberge(numeric_data)),
                         error = function(e) { cat("tenberge() failed:", conditionMessage(e), "\n"); NULL })
glb_res <- tryCatch(suppressWarnings(psych::glb(numeric_data, key = NULL)),
                    error = function(e) { cat("glb() failed:", conditionMessage(e), "\n"); NULL })

# Positive-definite correlation matrix for glb.fa
cor_for_glb <- tryCatch(cor(numeric_data, use = "pairwise.complete.obs"), error = function(e) NULL)
if (!is.null(cor_for_glb)) {
  ev <- tryCatch(eigen(cor_for_glb, symmetric = TRUE, only.values = TRUE)$values,
                 error = function(e) NULL)
  if (!is.null(ev) && any(ev <= 0)) {
    cat("NOTE: correlation matrix not positive-definite; smoothing for glb.fa.\n")
    cor_for_glb <- tryCatch(psych::cor.smooth(cor_for_glb), error = function(e) cor_for_glb)
  }
}
glb_fa_res <- tryCatch(suppressWarnings(psych::glb.fa(r = cor_for_glb, key = NULL)),
                       error = function(e) { cat("glb.fa() failed:", conditionMessage(e), "\n"); NULL })

cat("\n--- psych::splitHalf ---\n"); print(split_results)
cat("\n--- Guttman ---\n");        print(guttman_res)
cat("\n--- Ten Berge ---\n");      print(tenberge_res)
cat("\n--- GLB ---\n");            print(glb_res)
cat("\n--- GLB.FA ---\n");         print(glb_fa_res)

# ============================================================
# 3. Cronbach's alpha
# ============================================================
cronbach_alpha <- psych::alpha(numeric_data, keys = NULL, use = "pairwise")
cat("\n--- Cronbach's Alpha ---\n")
print(cronbach_alpha)

if (!is.null(cronbach_alpha$alpha.drop)) {
  alpha_drop_df <- cbind(item = rownames(cronbach_alpha$alpha.drop),
                         as.data.frame(cronbach_alpha$alpha.drop))
  write.csv(alpha_drop_df, file.path(result_dir, "S_00_cronbach_alpha_drop.csv"), row.names = FALSE)
}
if (!is.null(cronbach_alpha$total)) {
  write.csv(as.data.frame(cronbach_alpha$total),
            file.path(result_dir, "S_00_cronbach_alpha_total.csv"), row.names = FALSE)
}

# ============================================================
# 4. KMO, correlation matrix, Bartlett
# ============================================================
kmo_result <- psych::KMO(numeric_data)
cat("\n--- KMO Test ---\n"); print(kmo_result)
kmo_df <- data.frame(
  item = c("Overall_MSA", names(kmo_result$MSAi)),
  MSA  = c(unname(kmo_result$MSA), unname(kmo_result$MSAi)),
  stringsAsFactors = FALSE
)
write.csv(kmo_df, file.path(result_dir, "S_00_kmo_results.csv"), row.names = FALSE)

cor_matrix <- cor(numeric_data, use = "pairwise.complete.obs")
cat("\n--- Correlation Matrix ---\n"); print(round(cor_matrix, 3))
write.csv(cor_matrix, file.path(result_dir, "S_00_correlation_matrix.csv"), row.names = TRUE)

bartlett_result <- psych::cortest.bartlett(cor_matrix, n = nrow(numeric_data), diag = TRUE)
cat("\n--- Bartlett's Test of Sphericity ---\n"); print(bartlett_result)
bartlett_df <- data.frame(
  chisq   = bartlett_result$chisq,
  p_value = bartlett_result$p.value,
  df      = bartlett_result$df,
  n       = nrow(numeric_data)
)
write.csv(bartlett_df, file.path(result_dir, "S_00_bartlett_test.csv"), row.names = FALSE)

# ============================================================
# 5. Factor Analysis
# ============================================================
fa_result <- psych::fa(numeric_data, nfactors = 6, rotate = "varimax",
                       use = "pairwise", cor = "cor")
cat("\n--- Factor Analysis (6 factors, varimax) ---\n"); print(fa_result)

loadings_mat <- unclass(fa_result$loadings)
loadings_df <- cbind(
  item = rownames(loadings_mat),
  as.data.frame(loadings_mat),
  h2 = fa_result$communality,
  u2 = fa_result$uniquenesses,
  com = fa_result$complexity
)
write.csv(loadings_df, file.path(result_dir, "S_00_fa_loadings.csv"), row.names = FALSE)

# ============================================================
# 6. VISUALIZATION — every required result
# ============================================================
cat("\n=== Generating visualizations ===\n")

# Helper to save both PDF-page and PNG
save_plot <- function(expr, png_name, width = 10, height = 8) {
  p <- tryCatch(expr, error = function(e) { cat("plot failed:", conditionMessage(e), "\n"); NULL })
  if (!is.null(p)) {
    ggsave(file.path(plot_dir, png_name), plot = p, width = width, height = height, dpi = 150)
  }
  invisible(p)
}

# --- 6.1 Split-half Spearman-Brown bar chart -------------------------------
p1 <- ggplot(split_df, aes(x = seq_len(nrow(split_df)), y = spearman_brown_adj)) +
  geom_col(fill = "steelblue") +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray40") +
  geom_hline(yintercept = 0.7, linetype = "dotted", color = "red") +
  labs(title = "Split-Half Spearman-Brown Adjusted Correlations",
       x = "Odd-Even Pair Index", y = "Adjusted Correlation") +
  theme_minimal()
save_plot(p1, "S_00_plot_split_half.png")

# --- 6.2 Cronbach's alpha (raw + std) + alpha-if-dropped --------------------
alpha_total_df <- data.frame(
  type  = c("Raw alpha", "Standardized alpha"),
  value = c(cronbach_alpha$total$raw_alpha, cronbach_alpha$total$std.alpha)
)
p2 <- ggplot(alpha_total_df, aes(x = type, y = value)) +
  geom_col(fill = "darkgreen", width = 0.6) +
  geom_text(aes(label = round(value, 3)), vjust = -0.4) +
  ylim(0, 1) +
  labs(title = "Cronbach's Alpha (Overall)", x = NULL, y = "Alpha") +
  theme_minimal()
save_plot(p2, "S_00_plot_cronbach_alpha.png", width = 8, height = 6)

if (!is.null(cronbach_alpha$alpha.drop)) {
  drop_df <- data.frame(
    item  = rownames(cronbach_alpha$alpha.drop),
    alpha = cronbach_alpha$alpha.drop[, "raw_alpha"]
  )
  p2b <- ggplot(drop_df, aes(x = reorder(item, alpha), y = alpha)) +
    geom_col(fill = "tomato") +
    geom_hline(yintercept = cronbach_alpha$total$raw_alpha,
               linetype = "dashed", color = "black") +
    coord_flip() +
    labs(title = "Alpha if Item Dropped (dashed = overall alpha)",
         x = "Item", y = "Alpha") +
    theme_minimal()
  save_plot(p2b, "S_00_plot_alpha_if_dropped.png", width = 10, height = 8)
}

# --- 6.3 Correlation matrix heatmap ----------------------------------------
cor_long <- reshape2::melt(cor_matrix)
colnames(cor_long) <- c("Item1", "Item2", "Correlation")
p3 <- ggplot(cor_long, aes(x = Item1, y = Item2, fill = Correlation)) +
  geom_tile() +
  scale_fill_gradient2(low = "blue", mid = "white", high = "red",
                       midpoint = 0, limits = c(-1, 1)) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1)) +
  labs(title = "Correlation Matrix Heatmap", x = NULL, y = NULL)
save_plot(p3, "S_00_plot_correlation_heatmap.png", width = 12, height = 10)

# --- 6.4 KMO MSA per item ---------------------------------------------------
msa_df <- data.frame(
  item = names(kmo_result$MSAi),
  MSA  = as.numeric(kmo_result$MSAi)
)
p4 <- ggplot(msa_df, aes(x = reorder(item, MSA), y = MSA)) +
  geom_col(fill = "purple") +
  geom_hline(yintercept = 0.5, linetype = "dashed", color = "red") +
  coord_flip() +
  ylim(0, 1) +
  labs(title = paste0("KMO per-item MSA (Overall = ",
                      round(kmo_result$MSA, 3), ")"),
       x = "Item", y = "MSA") +
  theme_minimal()
save_plot(p4, "S_00_plot_kmo_msa.png", width = 10, height = 8)

# --- 6.5 Bartlett summary bar ----------------------------------------------
bart_df <- data.frame(
  metric = c("Chi-square", "df"),
  value  = c(bartlett_result$chisq, bartlett_result$df)
)
p5 <- ggplot(bart_df, aes(x = metric, y = value)) +
  geom_col(fill = "orange") +
  geom_text(aes(label = round(value, 2)), vjust = -0.4) +
  labs(title = paste0("Bartlett's Test (p = ",
                      format.pval(bartlett_result$p.value, digits = 3), ")"),
       x = NULL, y = "Value") +
  theme_minimal()
save_plot(p5, "S_00_plot_bartlett.png", width = 8, height = 6)

# --- 6.6 Factor loadings heatmap -------------------------------------------
loadings_only <- as.data.frame(unclass(fa_result$loadings))
loadings_only$item <- rownames(loadings_only)
load_long <- reshape2::melt(loadings_only, id.vars = "item")
colnames(load_long) <- c("item", "factor", "loading")
p6 <- ggplot(load_long, aes(x = factor, y = reorder(item, loading), fill = loading)) +
  geom_tile() +
  scale_fill_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0) +
  geom_text(aes(label = ifelse(abs(loading) >= 0.3, round(loading, 2), "")),
            size = 3) +
  labs(title = "Factor Loadings (Varimax, 6 factors)",
       x = "Factor", y = "Item") +
  theme_minimal()
save_plot(p6, "S_00_plot_fa_loadings_heatmap.png", width = 10, height = 12)

# --- 6.7 Communalities & uniquenesses --------------------------------------
comm_df <- data.frame(
  item = rownames(loadings_mat),
  h2   = as.numeric(fa_result$communality),
  u2   = as.numeric(fa_result$uniquenesses)
)
comm_long <- reshape2::melt(comm_df, id.vars = "item")
p7 <- ggplot(comm_long, aes(x = reorder(item, value), y = value, fill = variable)) +
  geom_col(position = "dodge") +
  coord_flip() +
  labs(title = "Communalities (h2) and Uniquenesses (u2)",
       x = "Item", y = "Value", fill = NULL) +
  theme_minimal()
save_plot(p7, "S_00_plot_communalities.png", width = 10, height = 10)

# --- 6.8 Scree plot (eigenvalues) ------------------------------------------
ev_df <- data.frame(
  factor = seq_along(fa_result$values),
  eigenvalue = fa_result$values
)
p8 <- ggplot(ev_df, aes(x = factor, y = eigenvalue)) +
  geom_line(color = "blue") +
  geom_point(size = 3, color = "blue") +
  geom_hline(yintercept = 1, linetype = "dashed", color = "red") +
  labs(title = "Scree Plot (Eigenvalues)",
       x = "Factor Number", y = "Eigenvalue") +
  theme_minimal()
save_plot(p8, "S_00_plot_scree.png", width = 8, height = 6)

# --- 6.9 Reliability summary bar (split-half, alpha, GLB, etc.) ------------
rel_summary <- data.frame(
  metric = c("Split-half (SB)", "Cronbach raw", "Cronbach std",
             "GLB", "GLB.FA"),
  value  = c(
    mean(split_df$spearman_brown_adj, na.rm = TRUE),
    cronbach_alpha$total$raw_alpha,
    cronbach_alpha$total$std.alpha,
    if (!is.null(glb_res)) as.numeric(glb_res$glb) else NA,
    if (!is.null(glb_fa_res)) as.numeric(glb_fa_res$glb) else NA
  )
)
rel_summary <- rel_summary[!is.na(rel_summary$value), ]
p9 <- ggplot(rel_summary, aes(x = reorder(metric, value), y = value)) +
  geom_col(fill = "darkcyan") +
  geom_text(aes(label = round(value, 3)), hjust = -0.1) +
  coord_flip() +
  ylim(0, 1.1) +
  labs(title = "Reliability Summary", x = NULL, y = "Coefficient") +
  theme_minimal()
save_plot(p9, "S_00_plot_reliability_summary.png", width = 8, height = 6)

# --- 6.10 psych fa.diagram & cor.plot into combined PDF --------------------
pdf_file <- file.path(result_dir, "S_00_Reliability_plots.pdf")
pdf(pdf_file, width = 12, height = 10)

print(p1);  print(p2);  print(p3);  print(p4);  print(p5)
print(p6);  print(p7);  print(p8);  print(p9)

fa.diagram(fa_result, main = "Factor Analysis Diagram (6 Factors, Varimax)")
cor.plot(cor_matrix, numbers = TRUE, main = "Correlation Matrix Heatmap", cex = 0.5)

dev.off()

# Interactive display of key plots
if (interactive()) {
  print(p1); print(p2); print(p6); print(p8); print(p9)
  fa.diagram(fa_result, main = "Factor Analysis Diagram (6 Factors, Varimax)")
}

cat("\nSaved PDF :", pdf_file, "\n")
cat("Saved PNGs in:", plot_dir, "\n")
cat("Saved TXT :", txt_file, "\n")
cat("Saved CSVs in:", result_dir, "\n")
while (sink.number() > 0) sink()
