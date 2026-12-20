cat("\014")
while (dev.cur() > 1) dev.off()
rm(list = ls())

# =============================================================================
# Factor scores for performance under adverse IEQ + density plots by group
# Hardened, function-scoped, guaranteed device/sink cleanup.
# =============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})

# Optional external plotter — only load if it exists
if (file.exists("BothdataSets/SRC_R_CodeBothDataSets/B_plotpdf.R")) {
  source("BothdataSets/SRC_R_CodeBothDataSets/B_plotpdf.R")
}

# ---- helpers ----------------------------------------------------------------
safe <- function(expr, label) {
  tryCatch(expr, error = function(e) {
    cat(sprintf("[WARN] %s failed: %s\n", label, conditionMessage(e)))
    NULL
  })
}

`%||%` <- function(a, b) if (is.null(a)) b else a

fallback_density_by_group <- function(df, numeric_var, group_var,
                                      plot_title = NULL) {
  d <- df[, c(numeric_var, group_var), drop = FALSE]
  names(d) <- c("x", "g")
  d$x <- suppressWarnings(as.numeric(d$x))
  d <- d[!is.na(d$x) & !is.na(d$g), ]
  if (nrow(d) < 3 || length(unique(d$g)) < 2) return(NULL)
  ggplot(d, aes(x = x, fill = factor(g), colour = factor(g))) +
    geom_density(alpha = 0.35, na.rm = TRUE) +
    theme_minimal(base_size = 11) +
    labs(title = plot_title %||% paste("Density of", numeric_var,
                                       "by", group_var),
         x = numeric_var, y = "Density", fill = group_var, colour = group_var)
}

# Call external plotter only if it accepts the arguments we intend to pass
external_plotter_ok <- function() {
  if (!exists("plot_density_by_group", mode = "function")) return(FALSE)
  args <- names(formals(plot_density_by_group))
  all(c("df", "numeric_var", "group_var") %in% args) ||
    (length(args) >= 3)
}

safe_density_plot <- function(df, numeric_var, group_var) {
  if (external_plotter_ok()) {
    ext_args <- list(
      df = df,
      numeric_var = numeric_var,
      group_var = group_var,
      caption_text = paste("Density plot of", numeric_var),
      plot_title = paste("Density by different", group_var),
      custom_colors = NULL
    )
    # Only pass export=FALSE if the external function declares it
    if ("export" %in% names(formals(plot_density_by_group))) {
      ext_args$export <- FALSE
    }
    p <- tryCatch(do.call(plot_density_by_group, ext_args),
                  error = function(e) NULL)
    if (!is.null(p)) return(p)
  }
  fallback_density_by_group(df, numeric_var, group_var)
}

# Weighted SD (matches original formula)
weighted.sd <- function(x, w) {
  sum.w  <- sum(w)
  sum.w2 <- sum(w^2)
  denom  <- sum.w^2 - sum.w2
  if (denom <= 0) return(sd(x, na.rm = TRUE))
  mean.w <- sum(x * w) / sum.w
  sqrt((sum.w / denom) * sum(w * (x - mean.w)^2))
}

# Rescale standardized factor scores back to the raw-item metric
re.scale <- function(f.scores, raw.data, loadings) {
  f.sd <- sd(f.scores, na.rm = TRUE)
  if (is.na(f.sd) || f.sd == 0) {
    stop("Factor scores have zero variance; cannot rescale.")
  }
  if (ncol(raw.data) < 2) {
    stop("raw.data must have at least 2 columns for re.scale().")
  }
  fz.scores  <- (f.scores - mean(f.scores, na.rm = TRUE)) / f.sd
  means      <- apply(raw.data, 1, weighted.mean, w = loadings)
  sds        <- apply(raw.data, 1, weighted.sd,  w = loadings)
  grand.mean <- mean(means, na.rm = TRUE)
  grand.sd   <- mean(sds,   na.rm = TRUE)
  (fz.scores * grand.sd) + grand.mean
}

# Fit 1-factor model and compute rescaled regression scores
get.scores.fun <- function(data) {
  if (nrow(data) < ncol(data) + 1) {
    stop("Not enough rows for a 1-factor model (need > ncol).")
  }
  fact <- factanal(data, factors = 1, scores = "regression")
  if (is.null(fact$scores)) {
    stop("factanal did not return regression scores.")
  }
  f.scores <- fact$scores[, 1]
  f.loads  <- abs(fact$loadings[, 1])
  rescaled <- re.scale(f.scores, data, f.loads)
  list(
    rescaled.scores = rescaled,
    factor.loadings = f.loads,
    uniquenesses    = fact$uniquenesses
  )
}

# =============================================================================
# Main wrapped so on.exit() always runs
# =============================================================================
run_factor_score_analysis <- function() {
  
  output_dir <- "/home/meqdad/Dropbox/Code packages/Research result-Sreejt-Meqdad/Analysis/analysis with sreajeth/BothdataSets/Results"
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  
  log_file <- file.path(output_dir, "B_04_Performance_factor_Analysis_results.txt")
  pdf_file <- file.path(output_dir, "B_04_Performance_factor_Analysis_plots.pdf")
  
  log_con <- file(log_file, open = "wt")
  sink(log_con, type = "output", split = TRUE)
  
  pdf(pdf_file, width = 10, height = 7, onefile = TRUE)
  pdf_dev <- dev.cur()
  
  on.exit({
    if (!is.null(pdf_dev) && pdf_dev %in% dev.list()) {
      try({ dev.set(pdf_dev); dev.off(pdf_dev) }, silent = TRUE)
    }
    while (sink.number(type = "output") > 0) sink(type = "output")
    if (isOpen(log_con)) close(log_con)
  }, add = TRUE)
  
  tryCatch({
    
    cat("Run started:", as.character(Sys.time()), "\n")
    cat("Output directory:", output_dir, "\n\n")
    
    # ---- load data ----------------------------------------------------------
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
    
    data.df1 <- read.csv(data_path, header = TRUE, stringsAsFactors = FALSE)
    cat("Raw data dimensions:", nrow(data.df1), "rows x",
        ncol(data.df1), "cols\n")
    if (ncol(data.df1) < 20) {
      stop("Dataset has fewer than 20 columns; cannot index items 9:20.")
    }
    
    # ---- dynamic column indexing --------------------------------------------
    qual_col <- 3:8
    num_cols <- 9:20
    
    # ---- coerce numeric block -----------------------------------------------
    for (ci in num_cols) {
      data.df1[[ci]] <- suppressWarnings(as.numeric(data.df1[[ci]]))
    }
    
    # ---- drop rows with any NA in the numeric block -------------------------
    n_before <- nrow(data.df1)
    complete_mask <- complete.cases(data.df1[, num_cols, drop = FALSE])
    data.df1 <- data.df1[complete_mask, , drop = FALSE]
    cat("Rows loaded:", n_before,
        "| Complete rows on numeric block:", nrow(data.df1), "\n\n")
    
    if (nrow(data.df1) < 30) stop("Too few complete rows for factor analysis.")
    
    # ---- zero-variance check per block --------------------------------------
    check_var <- function(df, cols, label) {
      v <- sapply(df[, cols, drop = FALSE], var, na.rm = TRUE)
      zero <- v == 0 | is.na(v)
      if (any(zero)) {
        cat("[WARN] Zero-variance items in", label, ":",
            paste(names(df)[cols][zero], collapse = ", "), "\n")
      }
      zero
    }
    check_var(data.df1, 9:12,  "MR1")
    check_var(data.df1, 13:16, "MR2")
    check_var(data.df1, 17:20, "MR3")
    
    # ---- build subsets ------------------------------------------------------
    subset.MR1 <- data.df1[,  9:12, drop = FALSE]
    subset.MR2 <- data.df1[, 13:16, drop = FALSE]
    subset.MR3 <- data.df1[, 17:20, drop = FALSE]
    
    cat("=== Subset Summaries ===\n")
    print(summary(subset.MR1))
    print(summary(subset.MR2))
    print(summary(subset.MR3))
    
    # ---- fit 1-factor models ------------------------------------------------
    mr1_res <- safe(get.scores.fun(subset.MR1), "factanal MR1")
    mr2_res <- safe(get.scores.fun(subset.MR2), "factanal MR2")
    mr3_res <- safe(get.scores.fun(subset.MR3), "factanal MR3")
    
    if (is.null(mr1_res) || is.null(mr2_res) || is.null(mr3_res)) {
      stop("One or more 1-factor models failed; cannot proceed.")
    }
    
    sensitivity.IEQ.change        <- mr1_res$rescaled.scores
    high.performance              <- mr2_res$rescaled.scores
    effect.of.IEQ.on.performance  <- mr3_res$rescaled.scores
    
    cat("\n=== Rescaled Factor Score Summaries ===\n")
    cat("Sensitivity to IEQ change:\n")
    print(summary(sensitivity.IEQ.change))
    cat("High performance:\n")
    print(summary(high.performance))
    cat("Effect of IEQ on performance:\n")
    print(summary(effect.of.IEQ.on.performance))
    
    # ---- factor loadings table ----------------------------------------------
    loadings_df <- rbind(
      data.frame(Factor = "Sensitivity_IEQ_Change",
                 Item = names(mr1_res$factor.loadings),
                 Loading = as.numeric(mr1_res$factor.loadings),
                 Uniqueness = as.numeric(mr1_res$uniquenesses),
                 stringsAsFactors = FALSE),
      data.frame(Factor = "High_Performance",
                 Item = names(mr2_res$factor.loadings),
                 Loading = as.numeric(mr2_res$factor.loadings),
                 Uniqueness = as.numeric(mr2_res$uniquenesses),
                 stringsAsFactors = FALSE),
      data.frame(Factor = "Effect_IEQ_Performance",
                 Item = names(mr3_res$factor.loadings),
                 Loading = as.numeric(mr3_res$factor.loadings),
                 Uniqueness = as.numeric(mr3_res$uniquenesses),
                 stringsAsFactors = FALSE)
    )
    cat("\n=== Factor Loadings & Uniquenesses ===\n")
    print(loadings_df)
    write.csv(loadings_df,
              file.path(output_dir, "factor_loadings.csv"),
              row.names = FALSE)
    
    # ---- factor score data frame --------------------------------------------
    numeric.data <- data.frame(
      sensitivity.IEQ.change       = sensitivity.IEQ.change,
      high.performance             = high.performance,
      effect.of.IEQ.on.performance = effect.of.IEQ.on.performance
    )
    
    # Merge with qualitative block (kept in the same row order)
    new.Factored.Data <- cbind(
      data.df1[, qual_col, drop = FALSE],
      numeric.data
    )
    write.csv(new.Factored.Data,
              file.path(output_dir, "factored_data_scores.csv"),
              row.names = FALSE)
    
    # ---- summary table ------------------------------------------------------
    score_summary_df <- data.frame(
      Factor = colnames(numeric.data),
      N      = colSums(!is.na(numeric.data)),
      Mean   = sapply(numeric.data, mean,   na.rm = TRUE),
      SD     = sapply(numeric.data, sd,     na.rm = TRUE),
      Median = sapply(numeric.data, median, na.rm = TRUE),
      IQR    = sapply(numeric.data, IQR,    na.rm = TRUE),
      Min    = sapply(numeric.data, min,    na.rm = TRUE),
      Max    = sapply(numeric.data, max,    na.rm = TRUE),
      stringsAsFactors = FALSE
    )
    write.csv(score_summary_df,
              file.path(output_dir, "factor_scores_summary.csv"),
              row.names = FALSE)
    cat("\n=== Factor Score Summary Table ===\n")
    print(score_summary_df)
    
    # ---- factor score correlations ------------------------------------------
    fscor <- cor(numeric.data, use = "pairwise.complete.obs")
    write.csv(as.data.frame(fscor),
              file.path(output_dir, "factor_score_correlations.csv"),
              row.names = TRUE)
    
    # =======================================================================
    # Density plots — one numeric × one qualitative per page
    # =======================================================================
    n_qual <- ncol(data.df1[, qual_col, drop = FALSE])
    n_num  <- ncol(numeric.data)
    
    for (j in seq_len(n_qual)) {
      gvar <- colnames(new.Factored.Data)[j]
      plot_list <- list()
      
      for (k in seq_len(n_num)) {
        nvar <- colnames(new.Factored.Data)[n_qual + k]
        p <- safe_density_plot(new.Factored.Data, nvar, gvar)
        if (!is.null(p)) plot_list[[length(plot_list) + 1]] <- p
      }
      
      if (length(plot_list) == 0) next
      
      if (length(plot_list) == 1) {
        print(plot_list[[1]])
      } else {
        combined <- wrap_plots(plot_list,
                               ncol = min(2, length(plot_list))) +
          plot_annotation(title = paste("Factor-score densities by", gvar))
        print(combined)
      }
      
      # PNG export per demographic
      combined_for_png <- if (length(plot_list) == 1) {
        plot_list[[1]]
      } else {
        wrap_plots(plot_list, ncol = min(2, length(plot_list))) +
          plot_annotation(title = paste("Factor-score densities by", gvar))
      }
      png_file <- file.path(
        output_dir,
        paste0("factor_scores_by_", gsub("[^A-Za-z0-9_]", "_", gvar), ".png")
      )
      safe(ggsave(png_file, combined_for_png,
                  width = 11, height = 8, dpi = 150),
           paste("ggsave", gvar))
    }
    
    cat("\nRun finished:", as.character(Sys.time()), "\n")
    
  }, error = function(e) {
    cat("\n[FATAL] Analysis aborted:", conditionMessage(e), "\n")
    traceback()
  })
}

# ---- execute ----------------------------------------------------------------
run_factor_score_analysis()