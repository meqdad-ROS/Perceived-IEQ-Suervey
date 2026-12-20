# =============================================================================
# Descriptive analysis: numeric (mean, median, SD, variance, density, histogram)
# and qualitative frequencies. Hardened, function-scoped, guaranteed cleanup.
# =============================================================================

suppressPackageStartupMessages({
  library(psych)
  library(dplyr)
  library(ggplot2)
})

# ---- helpers ----------------------------------------------------------------
safe <- function(expr, label) {
  tryCatch(expr, error = function(e) {
    cat(sprintf("[WARN] %s failed: %s\n", label, conditionMessage(e)))
    NULL
  })
}

# =============================================================================
# Main analysis wrapped in a function so on.exit() always runs
# =============================================================================
run_descriptive_analysis <- function() {
  
  output_dir <- "/home/meqdad/Dropbox/Code packages/Research result-Sreejt-Meqdad/Analysis/analysis with sreajeth/BothdataSets/Results"
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  
  log_file <- file.path(output_dir, "B_01_descriptiveAnalysis_results.txt")
  pdf_file <- file.path(output_dir, "B_01_descriptiveAnalysis_plots.pdf")
  
  # ---- open sink + PDF ------------------------------------------------------
  log_con <- file(log_file, open = "wt")
  sink(log_con, type = "output", split = TRUE)
  
  pdf(pdf_file, width = 11, height = 7, onefile = TRUE)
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
    
    data <- read.csv(data_path, header = TRUE, stringsAsFactors = FALSE)
    cat("Raw data dimensions:", nrow(data), "rows x", ncol(data), "cols\n")
    if (ncol(data) < 9) stop("Dataset has fewer than 9 columns; cannot locate item columns.")
    
    # ---- define column blocks dynamically -----------------------------------
    # Qualitative: columns 2..8 (or 1..8 if only 8 columns before items)
    qual_start <- 2
    qual_end   <- min(8, ncol(data) - 1)
    if (qual_end < qual_start) {
      qual_cols <- integer(0)
    } else {
      qual_cols <- qual_start:qual_end
    }
    
    # Numeric: all columns from 9 onward, coerced to numeric
    num_cols <- 9:ncol(data)
    
    # ---- qualitative block (keep original, no NA drop across whole data) ----
    qualit_data <- data[, qual_cols, drop = FALSE]
    
    # ---- numeric block: coerce, then drop NA rows within numeric only -------
    numeric_raw <- as.data.frame(
      lapply(data[, num_cols, drop = FALSE],
             function(x) suppressWarnings(as.numeric(x))),
      stringsAsFactors = FALSE
    )
    names(numeric_raw) <- names(data)[num_cols]
    
    # Drop all-NA columns
    keep_cols <- colSums(!is.na(numeric_raw)) > 0
    if (!any(keep_cols)) stop("No numeric item columns with valid data.")
    numeric_raw <- numeric_raw[, keep_cols, drop = FALSE]
    
    # Drop zero-variance columns (they break density plots and skew summaries)
    vars <- apply(numeric_raw, 2, var, na.rm = TRUE)
    nonzero <- !is.na(vars) & vars > 0
    if (sum(!nonzero) > 0) {
      cat("Dropping zero-variance columns:",
          paste(names(numeric_raw)[!nonzero], collapse = ", "), "\n")
    }
    numeric_data <- numeric_raw[, nonzero, drop = FALSE]
    numeric_data <- na.omit(numeric_data)
    
    cat("Numeric rows after complete-case filtering:", nrow(numeric_data), "\n")
    cat("Numeric columns used:", ncol(numeric_data), "\n\n")
    
    # =======================================================================
    # 1) OVERALL SUMMARY
    # =======================================================================
    cat("=== Overall Dataset Summary (raw data) ===\n")
    print(summary(data))
    
    # =======================================================================
    # 2) PSYCH::DESCRIBE
    # =======================================================================
    psych_desc <- safe(as.data.frame(psych::describe(numeric_data)),
                       "psych::describe")
    if (!is.null(psych_desc)) {
      psych_desc <- cbind(Variable = rownames(psych_desc), psych_desc)
      rownames(psych_desc) <- NULL
      cat("\n=== Detailed Numeric Descriptive Statistics (psych::describe) ===\n")
      print(psych_desc)
      write.csv(psych_desc,
                file.path(output_dir, "psych_describe_numeric.csv"),
                row.names = FALSE)
    }
    
    # =======================================================================
    # 3) CUSTOM NUMERIC SUMMARY TABLE
    # =======================================================================
    safe_num <- function(f) as.numeric(safe(f, deparse(substitute(f))))
    
    mean_value     <- colMeans(numeric_data, na.rm = TRUE)
    variance_value <- apply(numeric_data, 2, var, na.rm = TRUE)
    std_dev        <- apply(numeric_data, 2, sd, na.rm = TRUE)
    median_value   <- apply(numeric_data, 2, median, na.rm = TRUE)
    iqr_value      <- apply(numeric_data, 2, IQR, na.rm = TRUE)
    q1_value       <- apply(numeric_data, 2, quantile, probs = 0.25, na.rm = TRUE)
    q3_value       <- apply(numeric_data, 2, quantile, probs = 0.75, na.rm = TRUE)
    min_value      <- apply(numeric_data, 2, min, na.rm = TRUE)
    max_value      <- apply(numeric_data, 2, max, na.rm = TRUE)
    skew_value     <- apply(numeric_data, 2, function(x) {
      x <- x[!is.na(x)]
      if (length(x) < 3 || sd(x) == 0) return(NA_real_)
      mean((x - mean(x))^3) / sd(x)^3
    })
    kurt_value     <- apply(numeric_data, 2, function(x) {
      x <- x[!is.na(x)]
      if (length(x) < 4 || sd(x) == 0) return(NA_real_)
      mean((x - mean(x))^4) / sd(x)^4 - 3
    })
    
    numeric_summary_df <- data.frame(
      Variable = colnames(numeric_data),
      N        = colSums(!is.na(numeric_data)),
      Mean     = as.numeric(mean_value),
      SD       = as.numeric(std_dev),
      Variance = as.numeric(variance_value),
      Median   = as.numeric(median_value),
      Q1       = as.numeric(q1_value),
      Q3       = as.numeric(q3_value),
      IQR      = as.numeric(iqr_value),
      Min      = as.numeric(min_value),
      Max      = as.numeric(max_value),
      Skewness = as.numeric(skew_value),
      Kurtosis = as.numeric(kurt_value),
      stringsAsFactors = FALSE
    )
    write.csv(numeric_summary_df,
              file.path(output_dir, "numeric_descriptive_stats.csv"),
              row.names = FALSE)
    cat("\n=== Custom Numeric Summary Table ===\n")
    print(numeric_summary_df)
    
    # =======================================================================
    # 4) DENSITY + HISTOGRAM PLOTS (one page per numeric variable)
    # =======================================================================
    for (i in seq_len(ncol(numeric_data))) {
      col_name <- colnames(numeric_data)[i]
      vals <- numeric_data[[i]]
      vals <- vals[!is.na(vals)]
      
      if (length(vals) < 3 || length(unique(vals)) < 2) {
        cat("[SKIP] Density/histogram for", col_name,
            "(insufficient variation)\n")
        next
      }
      
      # Side-by-side density + histogram on one PDF page
      op <- par(mfrow = c(1, 2), mar = c(4.5, 4.5, 3, 1))
      
      dens <- tryCatch(density(vals), error = function(e) NULL)
      if (!is.null(dens)) {
        plot(dens,
             main = paste("Density:", col_name),
             xlab = col_name, ylab = "Density",
             col = "steelblue", lwd = 2)
      } else {
        plot.new(); title(paste("Density failed:", col_name))
      }
      
      hist(vals,
           main = paste("Histogram:", col_name),
           xlab = col_name, col = "lightblue", border = "white",
           freq = FALSE)
      if (!is.null(dens)) lines(dens, col = "red", lwd = 2)
      
      par(op)
      
      # Also export a standalone PNG per variable
      png_file <- file.path(output_dir,
                            paste0("density_hist_",
                                   gsub("[^A-Za-z0-9_]", "_", col_name),
                                   ".png"))
      safe({
        png(png_file, width = 1400, height = 700, res = 150)
        op2 <- par(mfrow = c(1, 2), mar = c(4.5, 4.5, 3, 1))
        if (!is.null(dens)) {
          plot(dens, main = paste("Density:", col_name),
               xlab = col_name, ylab = "Density",
               col = "steelblue", lwd = 2)
        }
        hist(vals, main = paste("Histogram:", col_name),
             xlab = col_name, col = "lightblue", border = "white",
             freq = FALSE)
        if (!is.null(dens)) lines(dens, col = "red", lwd = 2)
        par(op2)
        dev.off()
      }, paste("PNG export", col_name))
    }
    
    # =======================================================================
    # 5) QUALITATIVE FREQUENCIES + BAR CHARTS (safer than pie)
    # =======================================================================
    qual_summary_list <- list()
    
    for (i in seq_len(ncol(qualit_data))) {
      col_name <- colnames(qualit_data)[i]
      vec <- qualit_data[[i]]
      vec <- vec[!is.na(vec)]
      if (length(vec) == 0) {
        cat("[SKIP] Qualitative variable", col_name, "has no non-NA values\n")
        next
      }
      
      freq_table <- table(vec, useNA = "ifany")
      prob_table <- prop.table(freq_table)
      
      cat("\n--- Qualitative Variable:", col_name, "---\n")
      print(freq_table)
      cat("\nProportions:\n")
      print(round(prob_table, 4))
      
      qdf <- data.frame(
        Variable   = col_name,
        Category   = names(freq_table),
        Count      = as.integer(freq_table),
        Proportion = as.numeric(prob_table),
        Percent    = round(100 * as.numeric(prob_table), 2),
        stringsAsFactors = FALSE
      )
      qual_summary_list[[col_name]] <- qdf
      
      # ---- ggplot bar chart (replaces pie; no label collisions) -----------
      p_bar <- ggplot(qdf, aes(x = reorder(Category, -Count),
                               y = Count, fill = Category)) +
        geom_col(show.legend = FALSE) +
        geom_text(aes(label = paste0(Count, " (", Percent, "%)")),
                  vjust = -0.4, size = 3.2) +
        theme_minimal(base_size = 11) +
        theme(axis.text.x = element_text(angle = 35, hjust = 1)) +
        labs(title = paste("Distribution of", col_name),
             x = col_name, y = "Count")
      
      print(p_bar)
      
      png_file <- file.path(output_dir,
                            paste0("qual_bar_",
                                   gsub("[^A-Za-z0-9_]", "_", col_name),
                                   ".png"))
      safe(ggsave(png_file, p_bar, width = 9, height = 6, dpi = 150),
           paste("ggsave", col_name))
    }
    
    # ---- combined qualitative table -----------------------------------------
    if (length(qual_summary_list) > 0) {
      qual_summary_all <- do.call(rbind, qual_summary_list)
      rownames(qual_summary_all) <- NULL
      write.csv(qual_summary_all,
                file.path(output_dir, "qualitative_frequencies_all.csv"),
                row.names = FALSE)
      cat("\n=== Combined Qualitative Frequencies Written ===\n")
    } else {
      cat("[WARN] No qualitative variables processed; skipping CSV export.\n")
    }
    
    cat("\nRun finished:", as.character(Sys.time()), "\n")
    
  }, error = function(e) {
    cat("\n[FATAL] Analysis aborted:", conditionMessage(e), "\n")
    traceback()
  })
}

# ---- execute ----------------------------------------------------------------
run_descriptive_analysis()