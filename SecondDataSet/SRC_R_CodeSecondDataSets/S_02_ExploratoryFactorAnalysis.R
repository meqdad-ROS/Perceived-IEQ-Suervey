# ============================================================
# S_02 Exploratory Factor Analysis (robust, extended rewrite)
# ============================================================

# --- Clean session ----------------------------------------------------------
cat("\014")
while (dev.cur() > 1) dev.off()
rm(list = ls())
gc()

# --- Packages ---------------------------------------------------------------
suppressPackageStartupMessages({
  library(psych)
  library(GPArotation)
  library(readxl)
})

# --- Output directory (as requested) ----------------------------------------
result_dir <- path.expand(
  "/home/meqdad/Dropbox/Code packages/Research result-Sreejt-Meqdad/Analysis/analysis with sreajeth/SecondDataSet/result"
)
if (!dir.exists(result_dir)) dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)
if (!dir.exists(result_dir)) stop("Could not create output directory: ", result_dir)

txt_file <- file.path(result_dir, "S_02_EFA_summary.txt")
sink(txt_file, split = TRUE)
on.exit(while (sink.number() > 0) sink(), add = TRUE)

cat("=== S_02 Exploratory Factor Analysis ===\n")
cat("Run timestamp:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
cat("Output directory:", result_dir, "\n\n")

# ============================================================
# 1. Load data
# ============================================================
data_path <- "SecondDataSet/SecondDataSet-Cleaned-Final-Analyzed.xlsx"
if (!file.exists(data_path)) stop("Data file not found: ", data_path)

survey_data <- read_excel(data_path)
cat("Raw data loaded:", nrow(survey_data), "rows x", ncol(survey_data), "cols\n")
cat("Column names:\n"); print(names(survey_data)); cat("\n")

numaric_col <- c(10, 11, 12, 13, 14, 18, 19, 20, 21, 24, 25, 26,
                 27, 28, 29, 30, 31, 32, 33, 35, 36, 38)
qual_col    <- c(2, 3, 4, 5, 6, 7, 8, 9, 15, 16, 17, 22, 23, 34, 37, 40, 41)

numaric_col <- numaric_col[numaric_col <= ncol(survey_data)]
qual_col    <- qual_col[qual_col <= ncol(survey_data)]

cat("Numeric item indices (validated):", paste(numaric_col, collapse = ", "), "\n")
cat("Categorical item indices (validated):", paste(qual_col, collapse = ", "), "\n\n")

# ============================================================
# 2. Safe coercion helpers
# ============================================================
likert_map <- c(
  "strongly disagree" = 1, "disagree" = 2, "neutral" = 3,
  "agree" = 4, "strongly agree" = 5,
  "very dissatisfied" = 1, "dissatisfied" = 2,
  "very satisfied" = 4, "satisfied" = 4,
  "never" = 1, "rarely" = 2, "sometimes" = 3,
  "often" = 4, "always" = 5,
  "no" = 0, "yes" = 1
)

coerce_numeric <- function(x) {
  num <- suppressWarnings(as.numeric(as.character(x)))
  if (all(is.na(num))) {
    keys <- tolower(trimws(as.character(x)))
    num  <- unname(likert_map[keys])
  }
  num
}

# ============================================================
# 3. Build EFA numeric frame with diagnostics
# ============================================================
efa_raw  <- survey_data[, numaric_col, drop = FALSE]
efa_data <- as.data.frame(lapply(efa_raw, coerce_numeric))

na_counts <- colSums(is.na(efa_data))
cat("NA counts per numeric column:\n"); print(na_counts); cat("\n")

all_na_cols <- names(efa_data)[na_counts == nrow(efa_data)]
if (length(all_na_cols) > 0) {
  cat("WARNING: dropping all-NA columns:", paste(all_na_cols, collapse = ", "), "\n\n")
  efa_data <- efa_data[, !(names(efa_data) %in% all_na_cols), drop = FALSE]
}

var_ok <- sapply(efa_data, function(v) {
  v <- v[!is.na(v)]
  length(v) > 1 && sd(v, na.rm = TRUE) > 0
})
if (any(!var_ok)) {
  cat("WARNING: dropping zero-variance columns:",
      paste(names(efa_data)[!var_ok], collapse = ", "), "\n\n")
  efa_data <- efa_data[, var_ok, drop = FALSE]
}

# Track original row indices BEFORE na.omit (use complete.cases)
cc <- complete.cases(efa_data)
complete_idx <- which(cc)                      # original row positions
efa_data     <- efa_data[cc, , drop = FALSE]
rownames(efa_data) <- NULL                     # reset for clean alignment

cat("EFA complete cases:", nrow(efa_data),
    "| Variables:", ncol(efa_data), "\n")
cat("Variables used:\n"); print(names(efa_data)); cat("\n")

if (nrow(efa_data) == 0) {
  stop("efa_data has 0 complete cases after coercion. ",
       "Check that the numeric columns contain numeric or Likert-coded values.")
}
if (ncol(efa_data) < 2) {
  stop("efa_data has fewer than 2 variables; EFA cannot proceed.")
}

# ============================================================
# 4. Number of factors: PCA eigenvalues + scree + parallel analysis
# ============================================================
pca_result <- principal(efa_data, nfactors = ncol(efa_data), rotate = "none")
cat("Eigenvalues:\n"); print(pca_result$values); cat("\n")

eigen_df <- data.frame(
  component  = seq_along(pca_result$values),
  eigenvalue = as.numeric(pca_result$values),
  stringsAsFactors = FALSE
)
write.csv(eigen_df, file.path(result_dir, "S_02_eigenvalues.csv"), row.names = FALSE)

pdf_file <- file.path(result_dir, "S_02_EFA_plots.pdf")
pdf(pdf_file, width = 10, height = 8)

plot(pca_result$values, type = "b", main = "Scree Plot",
     xlab = "Factor Number", ylab = "Eigenvalue", pch = 19, col = "blue")
abline(h = 1, col = "red", lty = 2)

cat("Parallel Analysis:\n")
set.seed(123)
parallel_analysis_result <- fa.parallel(efa_data, fa = "fa", n.iter = 100)
print(parallel_analysis_result)

if (!is.null(parallel_analysis_result$fa.values)) {
  pa_df <- data.frame(
    factor    = seq_along(parallel_analysis_result$fa.values),
    fa_actual = as.numeric(parallel_analysis_result$fa.values),
    fa_sim    = as.numeric(parallel_analysis_result$fa.sim),
    stringsAsFactors = FALSE
  )
  write.csv(pa_df, file.path(result_dir, "S_02_parallel_analysis.csv"), row.names = FALSE)
}

# ============================================================
# 5. EFA (oblimin, minres)
# ============================================================
k_suggested <- tryCatch(as.integer(parallel_analysis_result$nfact), error = function(e) NA)
k_factors   <- if (!is.na(k_suggested) && k_suggested >= 1) k_suggested else 6
k_factors   <- min(k_factors, ncol(efa_data) - 1)
cat("\nFactors retained for EFA (k):", k_factors, "\n\n")

efa_result <- fa(efa_data, nfactors = k_factors, rotate = "oblimin", fm = "minres")

cat("EFA Results:\n"); print(efa_result)
cat("\nFactor Loadings (pattern matrix):\n"); print(efa_result$loadings)

loadings_mat <- unclass(efa_result$loadings)
loadings_df <- cbind(
  item = rownames(loadings_mat),
  as.data.frame(loadings_mat),
  h2 = efa_result$communality,
  u2 = efa_result$uniquenesses,
  com = efa_result$complexity
)
write.csv(loadings_df, file.path(result_dir, "S_02_efa_loadings.csv"), row.names = FALSE)

if (!is.null(efa_result$Phi)) {
  write.csv(efa_result$Phi,
            file.path(result_dir, "S_02_efa_factor_correlations.csv"),
            row.names = TRUE)
}

fa.diagram(efa_result, main = "EFA Factor Diagram (Oblimin, MinRes)")

# ============================================================
# 6. Per-response factor scores (MR1..MRk) + categorical variables
# ============================================================
cat("\n=== Section 6: Per-response factor scores + categoricals ===\n")

factor_scores <- as.data.frame(efa_result$scores)
# Rename to MR1..MRk (psych already names them MR1..MRk, but enforce)
colnames(factor_scores) <- paste0("MR", seq_len(ncol(factor_scores)))

# Attach categorical variables (original columns & original order)
cat_frame <- survey_data[complete_idx, qual_col, drop = FALSE]
# Make sure factor_scores and cat_frame align by row count
stopifnot(nrow(factor_scores) == nrow(cat_frame))

# Keep original category order per column (as character, unchanged values)
for (cn in names(cat_frame)) {
  cat_frame[[cn]] <- as.character(cat_frame[[cn]])
}

response_scores <- cbind(
  respondent_id = complete_idx,
  factor_scores,
  cat_frame
)

cat("Per-response table dimensions:", nrow(response_scores), "x", ncol(response_scores), "\n")
cat("Columns: respondent_id, MR1..MRk, categorical columns (original order)\n\n")

write.csv(response_scores,
          file.path(result_dir, "S_02_efa_response_factor_scores.csv"),
          row.names = FALSE, na = "")

# Also a per-category mean table (original category order preserved)
cat_loading_rows <- list()
for (col_name in names(cat_frame)) {
  vals <- cat_frame[[col_name]]
  if (all(is.na(vals))) next
  lvls <- unique(vals); lvls <- lvls[!is.na(lvls)]
  
  for (lv in lvls) {
    idx <- which(vals == lv)
    if (length(idx) == 0) next
    row <- data.frame(
      variable        = col_name,
      category        = lv,
      category_order  = match(lv, lvls),
      n               = length(idx),
      stringsAsFactors = FALSE
    )
    for (f in colnames(factor_scores)) {
      row[[f]] <- mean(factor_scores[[f]][idx], na.rm = TRUE)
    }
    cat_loading_rows[[length(cat_loading_rows) + 1]] <- row
  }
}

if (length(cat_loading_rows) > 0) {
  cat_loadings_df <- do.call(rbind, cat_loading_rows)
  cat_loadings_df <- cat_loadings_df[order(cat_loadings_df$variable,
                                           cat_loadings_df$category_order), ]
  rownames(cat_loadings_df) <- NULL
  cat("\nCategorical factor-mean profile (per category, original order):\n")
  print(cat_loadings_df)
  write.csv(cat_loadings_df,
            file.path(result_dir, "S_02_efa_categorical_loadings.csv"),
            row.names = FALSE, na = "")
} else {
  cat("No categorical variables available for profile summary.\n")
}

# ============================================================
# 7. For each MR: its components (items), their loadings, and
#    per-response component contributions
# ============================================================
cat("\n=== Section 7: MR -> components -> per-response contributions ===\n")

# Pattern matrix (item x factor) as data.frame
pattern <- as.data.frame(unclass(efa_result$loadings))
pattern$item <- rownames(pattern)
pattern <- pattern[, c("item", colnames(factor_scores))]
rownames(pattern) <- NULL

# Long-format component table: item, factor, loading, abs, share-in-factor
long_comp <- do.call(rbind, lapply(colnames(factor_scores), function(f) {
  data.frame(
    factor  = f,
    item    = pattern$item,
    loading = pattern[[f]],
    abs_loading = abs(pattern[[f]]),
    stringsAsFactors = FALSE
  )
}))
# Share of |loading| within each factor (how much each component participates)
long_comp$share_within_factor <- ave(long_comp$abs_loading, long_comp$factor,
                                     FUN = function(x) x / sum(x, na.rm = TRUE))
# Rank components within factor (highest loading first)
long_comp <- long_comp[order(long_comp$factor, -long_comp$abs_loading), ]
long_comp$rank_in_factor <- ave(seq_len(nrow(long_comp)), long_comp$factor, FUN = seq_along)
rownames(long_comp) <- NULL

cat("\nComponent table (factor -> items with loadings, participation):\n")
print(long_comp)

write.csv(long_comp,
          file.path(result_dir, "S_02_efa_MR_components.csv"),
          row.names = FALSE, na = "")

# Per-response component contribution to each MR:
#   contribution[response r, factor f, item i] = z(item_i[r]) * loading(i,f)
# Normalize so that for each factor, contributions are scaled to 0..1
z_items <- scale(efa_data)                       # z-score items across responses
z_items <- as.data.frame(z_items)

mr_contrib_rows <- list()
for (f in colnames(factor_scores)) {
  # loading vector for this factor (aligned to efa_data columns)
  ld <- pattern[[f]]
  names(ld) <- pattern$item
  ld <- ld[names(z_items)]
  # weighted contribution per item per respondent
  contrib <- sweep(as.matrix(z_items), 2, ld, `*`)   # n_response x n_items
  # per-response contribution of each component (item) to this MR
  for (r in seq_len(nrow(contrib))) {
    mr_contrib_rows[[length(mr_contrib_rows) + 1]] <- data.frame(
      respondent_id = complete_idx[r],
      MR            = f,
      item          = names(z_items),
      z_item        = as.numeric(z_items[r, ]),
      loading       = as.numeric(ld),
      contribution  = as.numeric(contrib[r, ]),
      stringsAsFactors = FALSE
    )
  }
}

mr_contrib_df <- do.call(rbind, mr_contrib_rows)
# Continuous 0..1 scaling of contribution within each (MR, item)
mr_contrib_df$contribution_scaled01 <- ave(
  mr_contrib_df$contribution,
  interaction(mr_contrib_df$MR, mr_contrib_df$item),
  FUN = function(x) {
    rng <- range(x, na.rm = TRUE)
    if (diff(rng) == 0) rep(0.5, length(x)) else (x - rng[1]) / diff(rng)
  }
)

cat("\nPer-response component contributions (head):\n")
print(head(mr_contrib_df))

write.csv(mr_contrib_df,
          file.path(result_dir, "S_02_efa_MR_per_response_components.csv"),
          row.names = FALSE, na = "")

# ============================================================
# 8. CONTINUOUS SCALING OF RANKING / CATEGORICAL VARIABLES
#    -> saved to its own file for downstream documents
# ============================================================
cat("\n=== Section 8: Continuous scaling of categorical/ranking variables ===\n")

# For each categorical column:
#   - preserve original category order (first-appearance order)
#   - ordinal encode 1..m  (continuous ordinal scale)
#   - min-max to 0..1      (continuous 0..1 scale)
#   - z-score              (continuous standardized)
#   - also include within-category factor-score means (already computed) so
#     each response carries both a continuous category value and its factor
#     profile.

cat_cont_rows <- list()

for (cn in names(cat_frame)) {
  vals <- cat_frame[[cn]]
  if (all(is.na(vals))) next
  
  lvls <- unique(vals); lvls <- lvls[!is.na(lvls)]     # original order
  ord_map   <- setNames(seq_along(lvls), lvls)          # 1..m ordinal
  ord_vals  <- unname(ord_map[vals])
  
  # min-max to 0..1 (handle single-level edge case)
  rng <- range(ord_vals, na.rm = TRUE)
  mm_vals <- if (diff(rng) == 0) rep(0.5, length(ord_vals)) else
    (ord_vals - rng[1]) / diff(rng)
  
  # z-score
  z_vals <- if (sd(ord_vals, na.rm = TRUE) == 0) rep(0, length(ord_vals)) else
    as.numeric(scale(ord_vals))
  
  # category-level factor means (for attaching factor context per response)
  cat_cont_rows[[cn]] <- data.frame(
    respondent_id  = complete_idx,
    variable       = cn,
    category       = vals,
    category_order = ord_vals,
    n_categories   = length(lvls),
    ordinal_value  = ord_vals,
    continuous_01  = mm_vals,
    continuous_z   = z_vals,
    stringsAsFactors = FALSE
  )
}

if (length(cat_cont_rows) > 0) {
  cat_continuous <- do.call(rbind, cat_cont_rows)
  rownames(cat_continuous) <- NULL
  
  # Add factor-score profile per response so the file is self-contained
  for (f in colnames(factor_scores)) {
    cat_continuous[[f]] <- factor_scores[[f]][
      match(cat_continuous$respondent_id, complete_idx)
    ]
  }
  
  cat("\nContinuous categorical scaling (head):\n")
  print(head(cat_continuous))
  
  write.csv(cat_continuous,
            file.path(result_dir, "S_02_categorical_continuous_scaling.csv"),
            row.names = FALSE, na = "")
  
  # Wide-format version: one row per respondent, one column per variable
  # (continuous_01 values), plus factor scores — convenient for modelling
  wide_mm <- reshape(
    cat_continuous[, c("respondent_id", "variable", "continuous_01")],
    idvar = "respondent_id", timevar = "variable",
    direction = "wide"
  )
  wide_z <- reshape(
    cat_continuous[, c("respondent_id", "variable", "continuous_z")],
    idvar = "respondent_id", timevar = "variable",
    direction = "wide"
  )
  wide_all <- merge(wide_mm, wide_z, by = "respondent_id", all = TRUE)
  wide_all <- merge(
    wide_all,
    cbind(respondent_id = complete_idx, factor_scores),
    by = "respondent_id", all = TRUE
  )
  wide_all <- wide_all[order(wide_all$respondent_id), ]
  rownames(wide_all) <- NULL
  
  write.csv(wide_all,
            file.path(result_dir, "S_02_categorical_continuous_scaling_wide.csv"),
            row.names = FALSE, na = "")
  cat("Wide continuous-scaling table:", nrow(wide_all), "x", ncol(wide_all), "\n")
} else {
  cat("No categorical variables available for continuous scaling.\n")
}

# ============================================================
# 9. Wrap up
# ============================================================
dev.off()
cat("\nSaved PDF :", pdf_file, "\n")
cat("Saved TXT :", txt_file, "\n")
cat("Saved CSVs in:", result_dir, "\n")
cat("Files written:\n")
print(list.files(result_dir, pattern = "^S_02", full.names = FALSE))

while (sink.number() > 0) sink() 