# =============================================================================
# Split-half reliability, Cronbach's alpha, and factor analysis
# Single clean script — PDF device guaranteed to close.
# =============================================================================

suppressPackageStartupMessages({
  library(readxl)
  library(ggplot2)
  library(ltm)
  library(psych)
  library(splithalf)
})

if (file.exists("plottingFunctions.R")) source("plottingFunctions.R")

# ---- helpers ----------------------------------------------------------------
safe <- function(expr, label) {
  tryCatch(expr, error = function(e) {
    cat(sprintf("[WARN] %s failed: %s\n", label, conditionMessage(e)))
    NULL
  })
}

is_pd <- function(M) {
  if (anyNA(M)) return(FALSE)
  ev <- tryCatch(eigen(M, symmetric = TRUE, only.values = TRUE)$values,
                 error = function(e) NULL)
  if (is.null(ev)) return(FALSE)
  all(ev > 1e-8)
}

make_pd <- function(M) {
  if (is_pd(M)) return(M)
  ev <- eigen(M, symmetric = TRUE)
  vals <- pmax(ev$values, 1e-6)
  M2 <- ev$vectors %*% diag(vals, nrow = length(vals)) %*% t(ev$vectors)
  M2 <- (M2 + t(M2)) / 2
  dimnames(M2) <- dimnames(M)
  M2
}

# =============================================================================
# Main analysis wrapped in a function -> on.exit() ALWAYS runs
# =============================================================================
run_reliability_analysis <- function() {
  
  output_dir <- "/home/meqdad/Dropbox/Code packages/Research result-Sreejt-Meqdad/Analysis/analysis with sreajeth/BothdataSets/Results"
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  
  log_file <- file.path(output_dir, "B_00_Reliability_combinedDataset_results.txt")
  pdf_file <- file.path(output_dir, "B_00_Reliability_combinedDataset_plots.pdf")
  
  # ---- open sink + PDF ------------------------------------------------------
  log_con <- file(log_file, open = "wt")
  sink(log_con, type = "output", split = TRUE)
  
  pdf(pdf_file, width = 10, height = 7, onefile = TRUE)
  pdf_dev <- dev.cur()
  
  # ---- guaranteed cleanup ---------------------------------------------------
  on.exit({
    if (!is.null(pdf_dev) && pdf_dev %in% dev.list()) {
      try({
        dev.set(pdf_dev)
        dev.off(pdf_dev)
      }, silent = TRUE)
    }
    while (sink.number(type = "output") > 0) sink(type = "output")
    if (isOpen(log_con)) close(log_con)
  }, add = TRUE)
  
  # ---- body -----------------------------------------------------------------
  tryCatch({
    
    cat("Run started:", as.character(Sys.time()), "\n")
    cat("Output directory:", output_dir, "\n\n")
    
    # ---- load data (ONE canonical path) -------------------------------------
    data_path <- "BothdataSets/Source_DataSets_/BothDataSetsfull-Cleaned-Cleaned.csv"
    if (!file.exists(data_path)) {
      alt <- "BothdataSets/BothDataSetsfull-Cleaned-Cleaned.csv"
      if (file.exists(alt)) {
        data_path <- alt
        cat("[INFO] Using fallback data path:", alt, "\n")
      } else {
        stop("Data file not found. Tried:\n  ", data_path, "\n  ", alt)
      }
    }
    
    data <- read.csv(data_path, header = TRUE, stringsAsFactors = FALSE)
    cat("Raw data dimensions:", nrow(data), "rows x", ncol(data), "cols\n")
    if (ncol(data) < 9) stop("Dataset has fewer than 9 columns; cannot locate item columns.")
    
    # ---- coerce item columns to numeric -------------------------------------
    item_cols <- 9:ncol(data)
    items_df <- as.data.frame(
      lapply(data[, item_cols, drop = FALSE],
             function(x) suppressWarnings(as.numeric(x))),
      stringsAsFactors = FALSE
    )
    names(items_df) <- names(data)[item_cols]
    
    keep_cols <- colSums(!is.na(items_df)) > 0
    if (!any(keep_cols)) stop("No numeric item columns with valid data.")
    items_df <- items_df[, keep_cols, drop = FALSE]
    
    clean_items <- na.omit(items_df)
    cat("Complete-case rows used:", nrow(clean_items), "\n")
    
    vars <- apply(clean_items, 2, var, na.rm = TRUE)
    nonzero <- !is.na(vars) & vars > 0
    if (!any(nonzero)) stop("All item columns have zero variance.")
    if (sum(!nonzero) > 0) {
      cat("Dropping zero-variance columns:",
          paste(names(clean_items)[!nonzero], collapse = ", "), "\n")
    }
    clean_items <- clean_items[, nonzero, drop = FALSE]
    
    total_col <- ncol(clean_items)
    cat("Numeric item columns used:", total_col, "\n\n")
    if (total_col < 2) stop("Need at least 2 numeric item columns after cleaning.")
    
    # =======================================================================
    # 1) SPLIT-HALF (odd vs even)
    # =======================================================================
    n_pairs <- floor(total_col / 2)
    odd_cols  <- seq(1, by = 2, length.out = n_pairs)
    even_cols <- seq(2, by = 2, length.out = n_pairs)
    
    first_half  <- clean_items[, odd_cols,  drop = FALSE]
    second_half <- clean_items[, even_cols, drop = FALSE]
    
    split_cor <- sapply(seq_len(n_pairs), function(i) {
      x <- first_half[[i]]; y <- second_half[[i]]
      if (sd(x, na.rm = TRUE) == 0 || sd(y, na.rm = TRUE) == 0) return(NA_real_)
      suppressWarnings(cor(x, y, use = "complete.obs", method = "pearson"))
    })
    split_cor_adj <- ifelse(is.na(split_cor) | split_cor <= -1, NA_real_,
                            (2 * split_cor) / (1 + split_cor))
    
    split_pair_df <- data.frame(
      Odd_Column  = colnames(first_half),
      Even_Column = colnames(second_half),
      Pearson_r   = as.numeric(split_cor),
      Spearman_Brown_Adjusted = as.numeric(split_cor_adj),
      stringsAsFactors = FALSE
    )
    cat("=== Split-Half Correlation of Odd vs Even Columns ===\n")
    print(split_pair_df)
    write.csv(split_pair_df,
              file.path(output_dir, "split_half_correlations.csv"),
              row.names = FALSE)
    
    split_long <- rbind(
      data.frame(Pair = paste0(split_pair_df$Odd_Column, " vs ", split_pair_df$Even_Column),
                 Metric = "Raw Pearson r",
                 Correlation = split_pair_df$Pearson_r,
                 stringsAsFactors = FALSE),
      data.frame(Pair = paste0(split_pair_df$Odd_Column, " vs ", split_pair_df$Even_Column),
                 Metric = "Spearman-Brown Adjusted",
                 Correlation = split_pair_df$Spearman_Brown_Adjusted,
                 stringsAsFactors = FALSE)
    )
    p_split <- ggplot(split_long,
                      aes(x = Pair, y = Correlation, fill = Metric)) +
      geom_col(position = "dodge", na.rm = TRUE) +
      geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40") +
      theme_minimal(base_size = 11) +
      theme(axis.text.x = element_text(angle = 35, hjust = 1)) +
      labs(title = "Odd-Even Split-Half Correlations",
           x = "Column Pair", y = "Correlation")
    print(p_split)
    safe(ggsave(file.path(output_dir, "split_half_correlations.png"),
                p_split, width = 10, height = 7, dpi = 150), "ggsave split-half")
    
    # =======================================================================
    # 2) PSYCH RELIABILITY
    # =======================================================================
    set.seed(123)
    split_results <- safe(
      splitHalf(clean_items, raw = FALSE, brute = FALSE, n.sample = 5000,
                covar = FALSE, check.keys = FALSE, key = NULL,
                ci = 0.05, use = "pairwise"),
      "splitHalf"
    )
    if (!is.null(split_results)) {
      cat("\n=== psych::splitHalf Results ===\n"); print(split_results)
    }
    
    guttman_res  <- safe(guttman(clean_items, key = NULL), "guttman")
    tenberge_res <- safe(tenberge(clean_items),          "tenberge")
    glb_res      <- safe(glb(clean_items, key = NULL),   "glb")
    glb_fa_res   <- safe(glb.fa(clean_items, key = NULL),"glb.fa")
    
    if (!is.null(guttman_res))  { cat("\n=== Guttman Lambda Bounds ===\n"); print(guttman_res) }
    if (!is.null(tenberge_res)) { cat("\n=== Ten Berge Mu ===\n");          print(tenberge_res) }
    if (!is.null(glb_res))      { cat("\n=== GLB ===\n");                    print(glb_res) }
    if (!is.null(glb_fa_res))   { cat("\n=== GLB (FA) ===\n");               print(glb_fa_res) }
    
    get_val <- function(x, field) {
      if (is.null(x) || is.null(x[[field]])) NA_real_ else as.numeric(x[[field]])
    }
    reliability_summary_df <- data.frame(
      Metric = c(
        "Max_SplitHalf_Lambda4", "Min_SplitHalf_Lambda2", "Average_SplitHalf_r",
        "Guttman_Lambda1", "Guttman_Lambda2", "Guttman_Lambda3_Alpha",
        "Guttman_Lambda4", "Guttman_Lambda5", "Guttman_Lambda6",
        "GLB_FA_beta"
      ),
      Value = c(
        get_val(split_results, "maxrb"),
        get_val(split_results, "minrb"),
        get_val(split_results, "avbr"),
        get_val(guttman_res, "lambda.1"),
        get_val(guttman_res, "lambda.2"),
        get_val(guttman_res, "lambda.3"),
        get_val(guttman_res, "lambda.4"),
        get_val(guttman_res, "lambda.5"),
        get_val(guttman_res, "lambda.6"),
        get_val(glb_fa_res, "glb")
      ),
      stringsAsFactors = FALSE
    )
    write.csv(reliability_summary_df,
              file.path(output_dir, "split_half_summary.csv"), row.names = FALSE)
    cat("\n=== Reliability Summary ===\n"); print(reliability_summary_df)
    
    # =======================================================================
    # 3) CRONBACH'S ALPHA
    # =======================================================================
    cronbach_alpha <- safe(alpha(clean_items, check.keys = TRUE), "alpha")
    if (!is.null(cronbach_alpha)) {
      cat("\n=== Cronbach's Alpha ===\n"); print(cronbach_alpha)
      write.csv(as.data.frame(cronbach_alpha$total),
                file.path(output_dir, "cronbach_alpha_total.csv"), row.names = TRUE)
      write.csv(as.data.frame(cronbach_alpha$alpha.drop),
                file.path(output_dir, "cronbach_alpha_drop.csv"), row.names = TRUE)
      write.csv(as.data.frame(cronbach_alpha$item.stats),
                file.path(output_dir, "cronbach_alpha_item_stats.csv"), row.names = TRUE)
    }
    
    # =======================================================================
    # 4) KMO / CORRELATION / BARTLETT
    # =======================================================================
    kmo_result <- safe(KMO(clean_items), "KMO")
    if (!is.null(kmo_result)) {
      cat("\n=== KMO Test ===\n"); print(kmo_result)
      kmo_df <- data.frame(
        Variable = c("OVERALL_MSA", names(kmo_result$MSAi)),
        MSA      = c(kmo_result$MSA, as.numeric(kmo_result$MSAi)),
        stringsAsFactors = FALSE
      )
      write.csv(kmo_df, file.path(output_dir, "kmo_results.csv"), row.names = FALSE)
    }
    
    cor_matrix <- cor(clean_items, use = "pairwise.complete.obs")
    cat("\n=== Correlation Matrix ===\n"); print(round(cor_matrix, 3))
    write.csv(as.data.frame(cor_matrix),
              file.path(output_dir, "correlation_matrix.csv"), row.names = TRUE)
    
    bartlett_n <- nrow(clean_items)
    bartlett_result <- safe(
      cortest.bartlett(cor_matrix, n = bartlett_n, diag = TRUE),
      "Bartlett"
    )
    if (!is.null(bartlett_result)) {
      cat("\n=== Bartlett's Test of Sphericity (n =", bartlett_n, ") ===\n")
      print(bartlett_result)
      write.csv(data.frame(
        Chisq   = bartlett_result$chisq,
        p_value = bartlett_result$p.value,
        df      = bartlett_result$df,
        n       = bartlett_n,
        stringsAsFactors = FALSE
      ), file.path(output_dir, "bartlett_test.csv"), row.names = FALSE)
    }
    
    # =======================================================================
    # 5) FACTOR ANALYSIS
    # =======================================================================
    cor_pd <- make_pd(cor_matrix)
    eig <- eigen(cor_pd, symmetric = TRUE, only.values = TRUE)$values
    nfac <- min(3, max(1, sum(eig > 1)), total_col - 1)
    
    fa_result <- safe(
      fa(clean_items, nfactors = nfac, rotate = "varimax",
         use = "pairwise", cor = "cor"),
      "fa"
    )
    if (is.null(fa_result) && nfac > 1) {
      cat("[INFO] Retrying FA with 1 factor...\n")
      fa_result <- safe(
        fa(clean_items, nfactors = 1, rotate = "varimax",
           use = "pairwise", cor = "cor"),
        "fa (retry 1 factor)"
      )
      if (!is.null(fa_result)) nfac <- 1
    }
    
    if (!is.null(fa_result)) {
      cat("\n=== Factor Analysis (", nfac, "factors, varimax) ===\n")
      print(fa_result)
      
      loadings_df <- as.data.frame(unclass(fa_result$loadings))
      loadings_df <- cbind(Variable = rownames(loadings_df), loadings_df)
      write.csv(loadings_df,
                file.path(output_dir, "fa_loadings.csv"), row.names = FALSE)
      
      communalities_df <- data.frame(
        Variable      = names(fa_result$communality),
        h2_communality = as.numeric(fa_result$communality),
        u2_uniqueness  = as.numeric(fa_result$uniquenesses),
        complexity     = as.numeric(fa_result$complexity),
        stringsAsFactors = FALSE
      )
      write.csv(communalities_df,
                file.path(output_dir, "fa_communalities.csv"), row.names = FALSE)
      
      # ---- scree plot ------------------------------------------------------
      scree_df <- data.frame(
        Factor    = seq_along(fa_result$e.values),
        Eigenvalue = fa_result$e.values
      )
      p_scree <- ggplot(scree_df, aes(x = Factor, y = Eigenvalue)) +
        geom_line(colour = "steelblue", size = 0.9) +
        geom_point(colour = "steelblue", size = 2.5) +
        geom_hline(yintercept = 1, linetype = "dashed", colour = "red") +
        theme_minimal(base_size = 11) +
        labs(title = "Scree Plot (Reliability / FA)",
             x = "Factor Number", y = "Eigenvalue")
      print(p_scree)
      safe(ggsave(file.path(output_dir, "scree_plot.png"),
                  p_scree, width = 8, height = 6, dpi = 150), "ggsave scree")
      
      # ---- factor diagram --------------------------------------------------
      safe(fa.diagram(fa_result,
                      main = paste0("Factor Analysis Diagram (",
                                    nfac, " Factors, Varimax)")),
           "fa.diagram")
      safe(fa.graph(fa_result), "fa.graph")
    }
    
    cat("\nRun finished:", as.character(Sys.time()), "\n")
    
  }, error = function(e) {
    cat("\n[FATAL] Analysis aborted:", conditionMessage(e), "\n")
    traceback()
  })
}

# ---- execute ----------------------------------------------------------------
run_reliability_analysis()