# ==============================================================================
# thematic_analysis_main.r — polished, robust & fully visualized
#
# Thematic analysis of the IEQ survey data on:
#   (A) CONTINUOUS CFA/BCFA factor-score dataset
#   (B) ORDINAL raw Likert-item dataset
# ==============================================================================

cat("\014")
while (dev.cur() > 1) dev.off()
rm(list = ls())
gc()

# --- Libraries --------------------------------------------------------------
library(readxl)
library(psych)
library(GPArotation)
library(R6)
library(ggplot2)
library(reshape2)

# --- Source helper classes (flexible location) ------------------------------
base_result_dir <- path.expand(
  "/home/meqdad/Dropbox/Code packages/Research result-Sreejt-Meqdad/Analysis/analysis with sreajeth/SecondDataSet/result"
)

helpers <- c("regrissorClass.r", "cfTestClass.r", "thematicAnalysisClass.r")
for (h in helpers) {
  cand <- c(h, file.path("SecondDataSet", h), file.path(base_result_dir, h))
  f <- cand[file.exists(cand)][1]
  if (!is.na(f)) {
    source(f)
    cat("Sourced:", f, "\n")
  } else {
    stop("Helper not found: ", h)
  }
}
cat("\014")

# --- Output directory (as requested) ----------------------------------------
result_dir <- base_result_dir
if (!dir.exists(result_dir)) dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)
if (!dir.exists(result_dir)) stop("Could not create output directory: ", result_dir)

plot_dir <- file.path(result_dir, "plots_thematic")
if (!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

# --- Safe ggplot save --------------------------------------------------------
save_plot <- function(p, filename, width = 11, height = 8) {
  if (is.null(p)) return(invisible(NULL))
  tryCatch(
    ggsave(file.path(plot_dir, filename), plot = p,
           width = width, height = height, dpi = 150),
    error = function(e) cat("ggsave failed for", filename, ":", conditionMessage(e), "\n")
  )
  invisible(p)
}

# ============================================================
# STEP 1: LOAD DATA (safe quoting)
# ============================================================
data_SCFs <- tryCatch(
  read.csv("SecondDataSet/Result of analysis/Grouped_cfa_SECOND_factors_outout_data.csv",
           header = TRUE, quote = "\""),
  error   = function(e) stop("Failed to read SCFA data: ", conditionMessage(e)),
  warning = function(w) {
    cat("WARNING while reading SCFA data:", conditionMessage(w), "\n")
    suppressWarnings(read.csv(
      "SecondDataSet/Result of analysis/Grouped_cfa_SECOND_factors_outout_data.csv",
      header = TRUE, quote = "\""))
  }
)

data_SOrRank <- as.data.frame(read_excel(
  "SecondDataSet/Source_DataSets_/SecondDataSet-Cleaned-Final-Analyzed.xlsx"))

# ============================================================
# STEP 2: CREATE thematicAnalysisClass INSTANCES
# ============================================================
clean_data_SCFs <- na.omit(data_SCFs)

thematic_continuous <- thematicAnalysisClass$new(input = clean_data_SCFs)
thematic_ordinal    <- thematicAnalysisClass$new(input = data_SOrRank,
                                                 unique_threshold = 10)

cat("\nAuto-detected CONTINUOUS variables:\n")
print(thematic_continuous$continuous_cols)
cat("\nAuto-detected ORDINAL variables:\n")
print(thematic_ordinal$ordinal_cols)

# ============================================================
# Console + PDF capture
# ============================================================
txt_file <- file.path(result_dir, "thematic_analysis_main_summary.txt")
sink(txt_file, split = TRUE)
on.exit(while (sink.number() > 0) sink(), add = TRUE)

pdf_file <- file.path(result_dir, "thematic_analysis_main_plots.pdf")
pdf(pdf_file, width = 11, height = 8.5, onefile = TRUE)

# ============================================================
# STEP 3: THEMATIC ANALYSIS — CONTINUOUS DATA
# ============================================================
cat("\n=== Running thematic analysis on CONTINUOUS data ===\n")
results_continuous <- tryCatch(
  thematic_continuous$perform_thematic_analysis(
    variables      = thematic_continuous$continuous_cols,
    cor_type       = "pearson",
    rotation       = "oblimin",
    fm             = "minres",
    cluster_method = "ward.D2",
    plot           = TRUE
  ),
  error = function(e) {
    cat("perform_thematic_analysis (continuous) failed:",
        conditionMessage(e), "\n"); NULL
  }
)

# ============================================================
# STEP 4: THEMATIC ANALYSIS — ORDINAL DATA
# ============================================================
cat("\n=== Running thematic analysis on ORDINAL data ===\n")
results_ordinal <- tryCatch(
  thematic_ordinal$perform_thematic_analysis(
    variables      = thematic_ordinal$ordinal_cols,
    cor_type       = "polychoric",
    rotation       = "oblimin",
    fm             = "minres",
    cluster_method = "ward.D2",
    plot           = TRUE
  ),
  error = function(e) {
    cat("perform_thematic_analysis (ordinal) failed:",
        conditionMessage(e), "\n"); NULL
  }
)

# ============================================================
# STEP 5: VARIABLE DETECTION SUMMARY
# ============================================================
detected_vars_df <- data.frame(
  type = c(rep("continuous", length(thematic_continuous$continuous_cols)),
           rep("ordinal",    length(thematic_ordinal$ordinal_cols))),
  variable = c(thematic_continuous$continuous_cols,
               thematic_ordinal$ordinal_cols),
  stringsAsFactors = FALSE
)
write.csv(detected_vars_df,
          file.path(result_dir, "thematic_detected_variables.csv"),
          row.names = FALSE)

# Bar chart of variable types
if (nrow(detected_vars_df) > 0) {
  p_types <- ggplot(detected_vars_df,
                    aes(x = reorder(variable, type), fill = type)) +
    geom_bar() +
    coord_flip() +
    labs(title = "Detected Variables by Type (continuous vs ordinal)",
         x = NULL, y = "Count", fill = "Type") +
    theme_minimal() +
    theme(axis.text.y = element_text(size = 6))
  save_plot(p_types, "thematic_detected_variable_types.png",
            width = 10, height = 10)
  print(p_types)
}

# ============================================================
# STEP 6: VISUALIZATION — scree plots, dendrograms, theme diagrams
# (from the perform_thematic_analysis plots already drawn via plot=TRUE;
#  we add our own ggplot-style summaries in case those are skipped)
# ============================================================

# Helper: extract scree / eigenvalues if available in results object
get_scree <- function(res, label) {
  if (is.null(res)) return(NULL)
  ev <- tryCatch(res$efa$values, error = function(e) NULL)
  if (is.null(ev)) ev <- tryCatch(res$efa$fa_result$values,
                                  error = function(e) NULL)
  if (is.null(ev)) return(NULL)
  df <- data.frame(factor = seq_along(ev), eigenvalue = as.numeric(ev),
                   dataset = label)
  df
}

scree_cont <- get_scree(results_continuous, "continuous")
scree_ord  <- get_scree(results_ordinal,    "ordinal")

if (!is.null(scree_cont) || !is.null(scree_ord)) {
  scree_all <- rbind(scree_cont, scree_ord)
  p_scree <- ggplot(scree_all, aes(x = factor, y = eigenvalue)) +
    geom_line(color = "blue") +
    geom_point(size = 2, color = "blue") +
    geom_hline(yintercept = 1, linetype = "dashed", color = "red") +
    facet_wrap(~ dataset, scales = "free") +
    labs(title = "Scree Plot per Dataset",
         x = "Factor Number", y = "Eigenvalue") +
    theme_minimal()
  save_plot(p_scree, "thematic_scree_combined.png", width = 12, height = 6)
  print(p_scree)
}

# EFA vs clustering cross-validation heatmap (per dataset)
plot_cross_validation <- function(res, label) {
  if (is.null(res)) return(NULL)
  
  comp_tbl <- tryCatch(res$cross_validation$comparison_table,
                       error = function(e) NULL)
  if (is.null(comp_tbl) || !is.data.frame(comp_tbl) || nrow(comp_tbl) == 0) {
    cat("No cross-validation table available for", label, "\n")
    return(NULL)
  }
  
  comp_tbl <- as.data.frame(comp_tbl)
  
  # --- 1. Find the row-key column name (or use rownames) ------------------
  key_candidates <- c("variable", "item", "name", "theme", "item_name")
  key_col <- intersect(key_candidates, colnames(comp_tbl))[1]
  
  if (is.na(key_col)) {
    # Use rownames as the key; if rownames are blank/numeric, generate ids
    rn <- rownames(comp_tbl)
    if (is.null(rn) || all(rn == as.character(seq_len(nrow(comp_tbl))))) {
      comp_tbl$.row_key <- paste0("row_", seq_len(nrow(comp_tbl)))
    } else {
      comp_tbl$.row_key <- rn
    }
    key_col <- ".row_key"
  }
  
  # --- 2. Melt ONLY numeric measure columns --------------------------------
  measure_cols <- setdiff(
    colnames(comp_tbl)[sapply(comp_tbl, is.numeric)],
    key_col
  )
  if (length(measure_cols) == 0) {
    cat("No numeric columns to plot in cross-validation for", label, "\n")
    return(NULL)
  }
  
  comp_long <- tryCatch(
    melt(comp_tbl,
         id.vars       = key_col,
         measure.vars  = measure_cols,
         variable.name = "Metric",
         value.name    = "Value"),
    error = function(e) {
      cat("melt failed for", label, ":", conditionMessage(e), "\n"); NULL
    }
  )
  if (is.null(comp_long) || nrow(comp_long) == 0) return(NULL)
  
  colnames(comp_long)[1] <- "Variable"
  
  p <- ggplot(comp_long,
              aes(x = Variable, y = Metric, fill = Value)) +
    geom_tile() +
    geom_text(aes(label = ifelse(is.na(Value), "",
                                 as.character(round(Value, 2)))),
              size = 2.5) +
    scale_fill_gradient(low = "white", high = "steelblue",
                        na.value = "gray80") +
    labs(title = paste0("EFA vs Clustering Cross-validation — ", label),
         x = NULL, y = NULL) +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 7),
          axis.text.y = element_text(size = 7))
  save_plot(p, sprintf("thematic_cross_validation_%s.png", label),
            width = 12, height = 8)
  p
}

p_cv_cont <- plot_cross_validation(results_continuous, "continuous")
if (!is.null(p_cv_cont)) print(p_cv_cont)
p_cv_ord  <- plot_cross_validation(results_ordinal,    "ordinal")
if (!is.null(p_cv_ord)) print(p_cv_ord)

# EFA loadings heatmap (per dataset)
plot_loadings <- function(res, label) {
  if (is.null(res)) return(NULL)
  fa_obj <- tryCatch(res$efa$fa_result, error = function(e) NULL)
  if (is.null(fa_obj)) return(NULL)
  lm <- tryCatch(unclass(fa_obj$loadings), error = function(e) NULL)
  if (is.null(lm)) return(NULL)
  lm_df <- as.data.frame(lm)
  lm_df$item <- rownames(lm_df)
  long <- melt(lm_df, id.vars = "item",
               variable.name = "factor", value.name = "loading")
  
  p <- ggplot(long, aes(x = factor, y = reorder(item, loading),
                        fill = loading)) +
    geom_tile() +
    geom_text(aes(label = ifelse(abs(loading) >= 0.3,
                                 round(loading, 2), "")),
              size = 2.5) +
    scale_fill_gradient2(low = "blue", mid = "white", high = "red",
                         midpoint = 0) +
    labs(title = paste0("EFA Loadings Heatmap — ", label),
         x = "Factor", y = "Item") +
    theme_minimal() +
    theme(axis.text.y = element_text(size = 6))
  save_plot(p, sprintf("thematic_loadings_heatmap_%s.png", label),
            width = 12, height = 12)
  p
}

p_lm_cont <- plot_loadings(results_continuous, "continuous")
if (!is.null(p_lm_cont)) print(p_lm_cont)
p_lm_ord  <- plot_loadings(results_ordinal,    "ordinal")
if (!is.null(p_lm_ord)) print(p_lm_ord)

# Cluster-size / theme-frequency bar (if available)
plot_theme_sizes <- function(res, label) {
  if (is.null(res)) return(NULL)
  hc <- tryCatch(res$clustering$hclust, error = function(e) NULL)
  if (is.null(hc)) return(NULL)
  # Assign k based on EFA factor count if possible, else 4
  k <- tryCatch(ncol(res$efa$fa_result$loadings), error = function(e) NULL)
  if (is.null(k) || is.na(k) || k < 2) k <- 4
  clusters <- cutree(hc, k = k)
  sizes <- as.data.frame(table(cluster = clusters))
  colnames(sizes) <- c("cluster", "size")
  p <- ggplot(sizes, aes(x = factor(cluster), y = size, fill = factor(cluster))) +
    geom_col() +
    geom_text(aes(label = size), vjust = -0.3) +
    labs(title = paste0("Theme Sizes (clustering cuts) — ", label),
         x = "Theme (cluster)", y = "Count") +
    theme_minimal() +
    theme(legend.position = "none")
  save_plot(p, sprintf("thematic_theme_sizes_%s.png", label),
            width = 8, height = 6)
  p
}

p_ts_cont <- plot_theme_sizes(results_continuous, "continuous")
if (!is.null(p_ts_cont)) print(p_ts_cont)
p_ts_ord  <- plot_theme_sizes(results_ordinal,    "ordinal")
if (!is.null(p_ts_ord)) print(p_ts_ord)

# ============================================================
# STEP 7: CLOSE PDF DEVICE & SAVE REPORT
# ============================================================
dev.off()

out_dir <- NULL
if (!is.null(thematic_continuous)) {
  out_dir <- tryCatch(
    thematic_continuous$save_thematic_report(
      results_continuous = results_continuous,
      results_ordinal    = results_ordinal,
      test_name          = "IEQ_Thematic_Analysis",
      base_dir           = result_dir
    ),
    error = function(e) {
      cat("save_thematic_report failed:", conditionMessage(e), "\n"); NULL
    }
  )
}

# ============================================================
# STEP 8: FINISH
# ============================================================
if (!is.null(out_dir)) {
  cat("\n\nThematic analysis complete. All outputs saved under:\n  ", out_dir, "\n", sep = "")
} else {
  cat("\nWARNING: save_thematic_report did not return an output directory.\n")
}
cat("Saved PDF :", pdf_file, "\n")
cat("Saved PNGs in:", plot_dir, "\n")
cat("Saved TXT :", txt_file, "\n")
cat("Saved CSVs in:", result_dir, "\n")
cat("Files written (thematic_*):\n")
print(list.files(result_dir, pattern = "^thematic", full.names = FALSE))

while (sink.number() > 0) sink()