# =============================================================================
# Correlation, linear regression, outlier detection, cleaned-model comparison
# Hardened, function-scoped, guaranteed device/sink cleanup.
# =============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(reshape2)
  library(dplyr)
  library(corrplot)
})

# ---- helpers ----------------------------------------------------------------
safe <- function(expr, label) {
  tryCatch(expr, error = function(e) {
    cat(sprintf("[WARN] %s failed: %s\n", label, conditionMessage(e)))
    NULL
  })
}

resolve_col <- function(df, target) {
  if (target %in% colnames(df)) return(target)
  norm <- function(x) gsub("[^A-Za-z0-9]+", "_", x)
  hits <- which(norm(colnames(df)) == norm(target))
  if (length(hits) == 1) {
    cat(sprintf("[INFO] Column '%s' matched as '%s'\n",
                target, colnames(df)[hits]))
    return(colnames(df)[hits])
  }
  hits2 <- grep(norm(target), norm(colnames(df)), fixed = TRUE)
  if (length(hits2) == 1) {
    cat(sprintf("[INFO] Column '%s' matched loosely as '%s'\n",
                target, colnames(df)[hits2]))
    return(colnames(df)[hits2])
  }
  NA_character_
}

# =============================================================================
# Main wrapped so on.exit() always runs
# =============================================================================
run_regression_analysis <- function() {
  
  output_dir <- "/home/meqdad/Dropbox/Code packages/Research result-Sreejt-Meqdad/Analysis/analysis with sreajeth/BothdataSets/Results"
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  
  log_file <- file.path(output_dir, "B_plottingRegression_results.txt")
  pdf_file <- file.path(output_dir, "B_plottingRegression_plots.pdf")
  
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
    data_path <- "BothdataSets/Exploratory Factor Analysis/group_cfa_factors_input_data.csv"
    if (!file.exists(data_path)) {
      candidates <- c(
        "BothdataSets/Source_DataSets_/group_cfa_factors_input_data.csv",
        "BothdataSets/Source_DataSets_/BothDataSetsfull-Cleaned-Cleaned.csv",
        "BothdataSets/BothDataSetsfull-Cleaned-Cleaned.csv"
      )
      found <- candidates[file.exists(candidates)]
      if (length(found) > 0) {
        data_path <- found[1]
        cat("[INFO] Using fallback data path:", data_path, "\n")
      } else {
        stop("Data file not found. Tried:\n  ", data_path, "\n  ",
             paste(" ", candidates, collapse = "\n  "))
      }
    }
    
    data <- as.data.frame(read.csv(data_path, header = TRUE,
                                   stringsAsFactors = FALSE))
    cat("Loaded columns:", paste(colnames(data), collapse = ", "), "\n")
    cat("Rows loaded:", nrow(data), "\n\n")
    
    # ---- resolve key columns ------------------------------------------------
    x_col <- resolve_col(data, "Li_So_Effect")
    y_col <- resolve_col(data, "Th_AQ_Effect")
    if (is.na(x_col) || is.na(y_col)) {
      stop("Required columns 'Li_So_Effect' / 'Th_AQ_Effect' not found.")
    }
    data[[x_col]] <- suppressWarnings(as.numeric(data[[x_col]]))
    data[[y_col]] <- suppressWarnings(as.numeric(data[[y_col]]))
    
    # Preserve original row ID for outlier indexing
    data$Row_ID <- seq_len(nrow(data))
    
    # ---- 1) UNSORTED and SORTED line plots ----------------------------------
    x <- data[[x_col]]; y <- data[[y_col]]
    safe({
      plot(x, y, type = "l", col = "blue",
           main = paste0(y_col, " vs ", x_col, " (Unsorted)"),
           xlab = x_col, ylab = y_col)
      points(x, y, col = "red", pch = 19)
    }, "unsorted line plot")
    
    sorted_data <- data[order(data[[x_col]]), , drop = FALSE]
    safe({
      plot(sorted_data[[x_col]], sorted_data[[y_col]],
           type = "l", col = "blue",
           main = paste0(y_col, " vs ", x_col,
                         " (Sorted by ", x_col, ")"),
           xlab = x_col, ylab = y_col)
      points(sorted_data[[x_col]], sorted_data[[y_col]],
             col = "red", pch = 19)
    }, "sorted line plot")
    
    # ---- 2) SIMPLE CORRELATION ----------------------------------------------
    correlation <- safe(cor(x, y, method = "pearson", use = "complete.obs"),
                        "pearson cor x~y")
    cat("Pearson Correlation Coefficient (", x_col, " vs ", y_col, "): ",
        correlation, "\n\n", sep = "")
    
    # ---- 3) CORRELATION MATRIX ----------------------------------------------
    outcome_names <- c("Sensitivity", "Performance",
                       "Th_AQ_Effect", "Li_So_Effect")
    outcome_resolved <- sapply(outcome_names, function(x) resolve_col(data, x))
    if (any(is.na(outcome_resolved))) {
      cat("[WARN] Some outcome columns missing; falling back to 7:10.\n")
      cor_cols <- colnames(data)[7:10]
    } else {
      cor_cols <- unname(outcome_resolved)
    }
    cor_block <- data[, cor_cols, drop = FALSE]
    cor_block[] <- lapply(cor_block, function(c) suppressWarnings(as.numeric(c)))
    
    correlation_matrix <- safe(
      cor(cor_block, method = "pearson", use = "pairwise.complete.obs"),
      "correlation matrix (all)"
    )
    if (!is.null(correlation_matrix)) {
      cat("=== Correlation Matrix (All Data) ===\n")
      print(correlation_matrix)
      write.csv(as.data.frame(correlation_matrix),
                file.path(output_dir, "correlation_matrix_all.csv"),
                row.names = TRUE)
      safe(corrplot(correlation_matrix, method = "circle",
                    title = "Correlation Matrix (All Data)",
                    mar = c(0, 0, 2, 0), na.label = "NA"),
           "corrplot all")
    }
    
    # ---- 4) LINEAR REGRESSION (all data) ------------------------------------
    formula_str <- paste(y_col, "~", x_col)
    cat("\nFitting model:", formula_str, "\n")
    model <- safe(lm(as.formula(formula_str), data = data),
                  "lm all")
    if (is.null(model)) stop("Initial linear model failed to fit.")
    
    cat("\n=== Linear Regression Summary (All Data) ===\n")
    print(summary(model))
    
    coef_df <- as.data.frame(summary(model)$coefficients)
    coef_df <- cbind(Term = rownames(coef_df), coef_df)
    rownames(coef_df) <- NULL
    write.csv(coef_df,
              file.path(output_dir, "model_coefficients_all.csv"),
              row.names = FALSE)
    
    # ---- 5) GRID PREDICTIONS ------------------------------------------------
    fixed_grid <- data.frame(seq(from = -2, to = 2, by = 0.1))
    names(fixed_grid) <- x_col
    fixed_pred <- safe(predict(model, newdata = fixed_grid),
                       "predict fixed grid")
    if (!is.null(fixed_pred)) {
      pred_df <- data.frame(x_col = fixed_grid[[x_col]],
                            Predicted_y = as.numeric(fixed_pred))
      names(pred_df) <- c(x_col, paste0("Predicted_", y_col))
      cat("\n=== Fixed-Grid Predictions (-2 to 2) ===\n")
      print(pred_df)
      write.csv(pred_df,
                file.path(output_dir, "grid_predictions.csv"),
                row.names = FALSE)
    }
    
    xr <- range(data[[x_col]], na.rm = TRUE)
    dyn_grid <- data.frame(seq(from = xr[1], to = xr[2], length.out = 100))
    names(dyn_grid) <- x_col
    dyn_pred <- safe(predict(model, newdata = dyn_grid),
                     "predict dynamic grid")
    if (!is.null(dyn_pred)) {
      dyn_df <- data.frame(x_col = dyn_grid[[x_col]],
                           Predicted_y = as.numeric(dyn_pred))
      names(dyn_df) <- c(x_col, paste0("Predicted_", y_col))
      write.csv(dyn_df,
                file.path(output_dir, "grid_predictions_data_range.csv"),
                row.names = FALSE)
    }
    
    coefficients <- coef(model)
    b <- coefficients[1]
    a <- coefficients[2]
    cat("Slope (a):", a, "\n")
    cat("Intercept (b):", b, "\n")
    
    safe({
      plot(data[[x_col]], data[[y_col]],
           main = "Linear Regression (All Data)",
           xlab = x_col, ylab = y_col, pch = 19)
      abline(model, col = "blue", lwd = 2)
    }, "regression plot all")
    
    p_fit_all <- ggplot(data, aes(x = .data[[x_col]], y = .data[[y_col]])) +
      geom_point(alpha = 0.6) +
      geom_smooth(method = "lm", se = TRUE, colour = "steelblue") +
      theme_minimal(base_size = 11) +
      labs(title = "Linear Regression (All Data)",
           x = x_col, y = y_col)
    print(p_fit_all)
    safe(ggsave(file.path(output_dir, "regression_all.png"),
                p_fit_all, width = 9, height = 6, dpi = 150),
         "ggsave regression all")
    
    # ---- 6) RESIDUAL DIAGNOSTICS --------------------------------------------
    op <- par(mfrow = c(2, 2))
    safe(plot(model, main = "Diagnostics: All Data Model"),
         "plot.lm all")
    par(op)
    
    resid_vec <- residuals(model)
    fitted_vec <- fitted(model)
    used_rows <- as.integer(rownames(model$model))
    resid_df <- data.frame(
      Row_ID          = used_rows,
      x               = data[[x_col]][used_rows],
      y               = data[[y_col]][used_rows],
      Fitted          = as.numeric(fitted_vec),
      Residual        = as.numeric(resid_vec),
      Std_Residual    = as.numeric(rstandard(model)),
      stringsAsFactors = FALSE
    )
    
    IQR_value <- IQR(resid_vec, na.rm = TRUE)
    outlier_threshold <- 1.5 * IQR_value
    resid_df$Outlier_IQR <- abs(resid_df$Residual) > outlier_threshold
    resid_df$Outlier_Std <- abs(resid_df$Std_Residual) > 2
    
    write.csv(resid_df,
              file.path(output_dir, "residuals_with_flags.csv"),
              row.names = FALSE)
    
    outliers <- resid_df[resid_df$Outlier_IQR, , drop = FALSE]
    cat("\n=== Residual Outliers (|residual| > 1.5 * IQR) ===\n")
    cat("Error range:", min(resid_vec, na.rm = TRUE), "to",
        max(resid_vec, na.rm = TRUE), "\n")
    cat("Outlier threshold:", outlier_threshold,
        "| Outliers found:", nrow(outliers), "\n")
    print(outliers)
    write.csv(outliers,
              file.path(output_dir, "residual_outliers.csv"),
              row.names = FALSE)
    
    max_difference <- max(abs(resid_vec), na.rm = TRUE)
    variance_of_residuals <- var(resid_vec, na.rm = TRUE)
    std_dev_of_residuals <- sd(resid_vec, na.rm = TRUE)
    sse_all <- sum(resid_vec^2, na.rm = TRUE)
    
    cat("Maximum Difference:", max_difference, "\n")
    cat("Variance of Residuals:", variance_of_residuals, "\n")
    cat("Standard Deviation of Residuals:", std_dev_of_residuals, "\n")
    cat("SSE (All Data):", sse_all, "\n")
    
    # ---- 7) CLEAN MODEL (refit without outliers) ---------------------------
    clean_row_ids <- resid_df$Row_ID[!resid_df$Outlier_IQR]
    clean_data <- data[clean_row_ids, , drop = FALSE]
    
    if (nrow(clean_data) < 3) {
      cat("\n[WARN] Fewer than 3 clean rows — clean model skipped.\n")
    } else {
      clean_model <- safe(lm(as.formula(formula_str), data = clean_data),
                          "lm clean")
      if (!is.null(clean_model)) {
        cat("\n=== Linear Regression Summary (Clean Data, Outliers Removed) ===\n")
        print(summary(clean_model))
        
        coef_clean_df <- as.data.frame(summary(clean_model)$coefficients)
        coef_clean_df <- cbind(Term = rownames(coef_clean_df), coef_clean_df)
        rownames(coef_clean_df) <- NULL
        write.csv(coef_clean_df,
                  file.path(output_dir, "model_coefficients_clean.csv"),
                  row.names = FALSE)
        
        coefficients_clean <- coef(clean_model)
        b_clean <- coefficients_clean[1]
        a_clean <- coefficients_clean[2]
        cat("Clean Slope (a):", a_clean, "\n")
        cat("Clean Intercept (b):", b_clean, "\n")
        
        predictions_clean <- predict(clean_model)
        residuals_clean <- residuals(clean_model)
        error_range_clean <- range(residuals_clean, na.rm = TRUE)
        max_difference_clean <- max(abs(residuals_clean), na.rm = TRUE)
        variance_of_residuals_clean <- var(residuals_clean, na.rm = TRUE)
        std_dev_of_residuals_clean <- sd(residuals_clean, na.rm = TRUE)
        SSE <- sum(residuals_clean^2, na.rm = TRUE)
        
        cat("Clean Error range:", error_range_clean[1], "to",
            error_range_clean[2], "\n")
        cat("Clean Maximum Difference:", max_difference_clean, "\n")
        cat("Clean Variance of Residuals:", variance_of_residuals_clean, "\n")
        cat("Clean Standard Deviation of Residuals:",
            std_dev_of_residuals_clean, "\n")
        cat("SSE (Clean Data):", SSE, "\n")
        
        safe({
          plot(clean_data[[x_col]], clean_data[[y_col]],
               main = "Linear Regression (Outliers Removed)",
               xlab = x_col, ylab = y_col,
               pch = 19, col = "darkgreen")
          abline(clean_model, col = "blue", lwd = 2)
        }, "regression plot clean")
        
        p_fit_clean <- ggplot(clean_data,
                              aes(x = .data[[x_col]], y = .data[[y_col]])) +
          geom_point(alpha = 0.6, colour = "darkgreen") +
          geom_smooth(method = "lm", se = TRUE, colour = "steelblue") +
          theme_minimal(base_size = 11) +
          labs(title = "Linear Regression (Outliers Removed)",
               x = x_col, y = y_col)
        print(p_fit_clean)
        safe(ggsave(file.path(output_dir, "regression_clean.png"),
                    p_fit_clean, width = 9, height = 6, dpi = 150),
             "ggsave regression clean")
        
        # ---- 8) COMPARISON TABLE --------------------------------------------
        comparison_df <- data.frame(
          Dataset       = c("All_Data", "Clean_Data_No_Outliers"),
          N             = c(nrow(data), nrow(clean_data)),
          Intercept     = c(unname(b), unname(b_clean)),
          Slope         = c(unname(a), unname(a_clean)),
          R_Squared     = c(summary(model)$r.squared,
                            summary(clean_model)$r.squared),
          Adj_R_Squared = c(summary(model)$adj.r.squared,
                            summary(clean_model)$adj.r.squared),
          SSE           = c(sse_all, SSE),
          Resid_Var     = c(variance_of_residuals,
                            variance_of_residuals_clean),
          Resid_SD      = c(std_dev_of_residuals,
                            std_dev_of_residuals_clean),
          Max_Abs_Resid = c(max_difference, max_difference_clean),
          RMSE          = c(sqrt(mean(resid_vec^2, na.rm = TRUE)),
                            sqrt(mean(residuals_clean^2, na.rm = TRUE))),
          AIC           = c(AIC(model), AIC(clean_model)),
          BIC           = c(BIC(model), BIC(clean_model)),
          stringsAsFactors = FALSE
        )
        write.csv(comparison_df,
                  file.path(output_dir,
                            "regression_summary_comparison.csv"),
                  row.names = FALSE)
        cat("\n=== Regression Comparison ===\n")
        print(comparison_df)
        
        # ---- 9) CLEAN CORRELATION MATRIX ------------------------------------
        clean_cor_block <- clean_data[, cor_cols, drop = FALSE]
        clean_cor_block[] <- lapply(clean_cor_block,
                                    function(c) suppressWarnings(as.numeric(c)))
        correlation_matrix_clean <- safe(
          cor(clean_cor_block, method = "pearson",
              use = "pairwise.complete.obs"),
          "correlation matrix (clean)"
        )
        if (!is.null(correlation_matrix_clean)) {
          cat("\n=== Correlation Matrix (Clean Data) ===\n")
          print(correlation_matrix_clean)
          write.csv(as.data.frame(correlation_matrix_clean),
                    file.path(output_dir, "correlation_matrix_clean.csv"),
                    row.names = TRUE)
          safe(corrplot(correlation_matrix_clean, method = "circle",
                        title = "Correlation Matrix (Clean Data)",
                        mar = c(0, 0, 2, 0), na.label = "NA"),
               "corrplot clean")
        }
      }
    }
    
    cat("\nRun finished:", as.character(Sys.time()), "\n")
    
  }, error = function(e) {
    cat("\n[FATAL] Analysis aborted:", conditionMessage(e), "\n")
    traceback()
  })
}

# ---- execute ----------------------------------------------------------------
run_regression_analysis()