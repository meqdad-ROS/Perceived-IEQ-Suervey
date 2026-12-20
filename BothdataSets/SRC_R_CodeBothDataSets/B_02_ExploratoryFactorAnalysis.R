cat("\014")
while (dev.cur() > 1) dev.off()
rm(list = ls())


# =============================================================================
# Exploratory Factor Analysis (EFA)
# Hardened, function-scoped, guaranteed device/sink cleanup.
# =============================================================================

suppressPackageStartupMessages({
  library(psych)
  library(GPArotation)
  library(ggplot2)
  library(patchwork)
})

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
# Main EFA wrapped so on.exit() always runs
# =============================================================================
run_efa <- function() {
  
  output_dir <- "/home/meqdad/Dropbox/Code packages/Research result-Sreejt-Meqdad/Analysis/analysis with sreajeth/BothdataSets/Results"
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  
  log_file <- file.path(output_dir, "B_02_ExploratoryFactorAnalysis_results.txt")
  pdf_file <- file.path(output_dir, "B_02_ExploratoryFactorAnalysis_plots.pdf")
  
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
    
    survey_data <- read.csv(data_path, header = TRUE, stringsAsFactors = FALSE)
    cat("Raw data dimensions:", nrow(survey_data), "rows x",
        ncol(survey_data), "cols\n")
    if (ncol(survey_data) < 9) stop("Dataset has fewer than 9 columns.")
    
    efa_vars <- 9:ncol(survey_data)
    efa_data <- as.data.frame(
      lapply(survey_data[, efa_vars, drop = FALSE],
             function(x) suppressWarnings(as.numeric(x))),
      stringsAsFactors = FALSE
    )
    names(efa_data) <- names(survey_data)[efa_vars]
    
    n_before <- nrow(efa_data)
    efa_data <- na.omit(efa_data)
    cat("Rows loaded:", n_before,
        "| Complete rows used for EFA:", nrow(efa_data), "\n")
    
    # ---- drop zero-variance / all-NA columns --------------------------------
    vars <- apply(efa_data, 2, var, na.rm = TRUE)
    nonzero <- !is.na(vars) & vars > 0
    if (sum(!nonzero) > 0) {
      cat("Dropping zero-variance/all-NA columns:",
          paste(names(efa_data)[!nonzero], collapse = ", "), "\n")
    }
    efa_data <- efa_data[, nonzero, drop = FALSE]
    cat("Numeric columns used:", ncol(efa_data), "\n\n")
    if (ncol(efa_data) < 3) stop("Need at least 3 usable numeric columns for EFA.")
    if (nrow(efa_data) < 10) stop("Too few complete rows for EFA.")
    
    # =======================================================================
    # 1) KMO
    # =======================================================================
    kmo_res <- safe(KMO(efa_data), "KMO")
    if (!is.null(kmo_res)) {
      cat("=== KMO Measure of Sampling Adequacy ===\n")
      print(kmo_res)
      kmo_df <- data.frame(
        Variable = c("OVERALL_MSA", names(kmo_res$MSAi)),
        MSA      = c(kmo_res$MSA, as.numeric(kmo_res$MSAi)),
        stringsAsFactors = FALSE
      )
      write.csv(kmo_df, file.path(output_dir, "efa_kmo.csv"), row.names = FALSE)
    }
    
    # =======================================================================
    # 2) CORRELATION MATRIX + BARTLETT
    # =======================================================================
    cor_mat <- cor(efa_data, use = "pairwise.complete.obs")
    cat("\n=== Correlation Matrix ===\n")
    print(round(cor_mat, 3))
    write.csv(as.data.frame(cor_mat),
              file.path(output_dir, "efa_correlation_matrix.csv"),
              row.names = TRUE)
    
    bartlett_res <- safe(
      cortest.bartlett(cor_mat, n = nrow(efa_data), diag = TRUE),
      "Bartlett"
    )
    if (!is.null(bartlett_res)) {
      cat("\n=== Bartlett's Test of Sphericity ===\n")
      print(bartlett_res)
      write.csv(data.frame(
        Chisq   = bartlett_res$chisq,
        p_value = bartlett_res$p.value,
        df      = bartlett_res$df,
        n       = nrow(efa_data),
        stringsAsFactors = FALSE
      ), file.path(output_dir, "efa_bartlett.csv"), row.names = FALSE)
    }
    
    # =======================================================================
    # 3) EIGENVALUES + SCREE PLOT
    # =======================================================================
    pca_result <- safe(
      principal(efa_data, nfactors = ncol(efa_data), rotate = "none"),
      "principal (for eigenvalues)"
    )
    
    if (!is.null(pca_result)) {
      cat("\n=== Eigenvalues ===\n")
      print(pca_result$values)
      
      eig <- as.numeric(pca_result$values)
      eigen_df <- data.frame(
        Component           = seq_along(eig),
        Eigenvalue          = eig,
        Variance_Proportion = eig / sum(eig),
        Cumulative_Variance = cumsum(eig) / sum(eig),
        stringsAsFactors    = FALSE
      )
      write.csv(eigen_df,
                file.path(output_dir, "efa_eigenvalues.csv"),
                row.names = FALSE)
      
      # ggplot scree
      p_scree <- ggplot(eigen_df, aes(x = Component, y = Eigenvalue)) +
        geom_line(colour = "steelblue", size = 0.9) +
        geom_point(colour = "steelblue", size = 2.5) +
        geom_hline(yintercept = 1, linetype = "dashed", colour = "red") +
        theme_minimal(base_size = 11) +
        labs(title = "Scree Plot", x = "Factor Number", y = "Eigenvalue")
      print(p_scree)
      safe(ggsave(file.path(output_dir, "efa_scree.png"),
                  p_scree, width = 8, height = 6, dpi = 150),
           "ggsave scree")
    }
    
    # =======================================================================
    # 4) PARALLEL ANALYSIS
    # =======================================================================
    set.seed(123)
    cat("\n=== Parallel Analysis ===\n")
    parallel_analysis_result <- safe(
      fa.parallel(efa_data, fa = "fa", n.iter = 100,
                  main = "Parallel Analysis Scree Plot"),
      "fa.parallel"
    )
    
    if (!is.null(parallel_analysis_result)) {
      print(parallel_analysis_result)
      
      # Build parallel-analysis table defensively
      fa_vals <- parallel_analysis_result$fa.values
      fa_sim  <- parallel_analysis_result$fa.sim
      n_fa <- length(fa_vals)
      n_sim <- if (is.null(fa_sim)) 0 else length(fa_sim)
      
      parallel_df <- data.frame(
        Factor = seq_len(max(n_fa, n_sim)),
        Actual_FA_Eigenvalues    = c(as.numeric(fa_vals),
                                     rep(NA_real_, max(0, n_sim - n_fa))),
        Simulated_FA_Eigenvalues = c(as.numeric(fa_sim),
                                     rep(NA_real_, max(0, n_fa - n_sim))),
        stringsAsFactors = FALSE
      )
      write.csv(parallel_df,
                file.path(output_dir, "efa_parallel_analysis.csv"),
                row.names = FALSE)
      
      # ggplot parallel analysis
      p_pa <- ggplot(parallel_df, aes(x = Factor)) +
        geom_line(aes(y = Actual_FA_Eigenvalues, colour = "Actual"),
                  size = 0.9, na.rm = TRUE) +
        geom_point(aes(y = Actual_FA_Eigenvalues, colour = "Actual"),
                   size = 2.2, na.rm = TRUE) +
        geom_line(aes(y = Simulated_FA_Eigenvalues, colour = "Simulated"),
                  linetype = "dashed", size = 0.9, na.rm = TRUE) +
        geom_point(aes(y = Simulated_FA_Eigenvalues, colour = "Simulated"),
                   size = 2.2, na.rm = TRUE) +
        scale_colour_manual(values = c(Actual = "steelblue",
                                       Simulated = "firebrick")) +
        theme_minimal(base_size = 11) +
        labs(title = "Parallel Analysis Scree Plot",
             x = "Factor Number", y = "Eigenvalue", colour = NULL)
      print(p_pa)
      safe(ggsave(file.path(output_dir, "efa_parallel_analysis.png"),
                  p_pa, width = 8, height = 6, dpi = 150),
           "ggsave parallel")
    }
    
    # =======================================================================
    # 5) EFA — adaptive nfactors
    # =======================================================================
    # Prefer 4 factors; clamp to feasible max
    max_fac <- ncol(efa_data) - 1
    n_eig_gt1 <- if (!is.null(pca_result))
      sum(as.numeric(pca_result$values) > 1) else 4
    k_factors <- min(4, max_fac, max(1, n_eig_gt1))
    cat("\nChoosing k_factors =", k_factors, "\n")
    
    efa_result <- safe(
      fa(efa_data, nfactors = k_factors, rotate = "oblimin", fm = "minres"),
      "fa (minres, oblimin)"
    )
    
    # Fallback: 1 factor
    if (is.null(efa_result) && k_factors > 1) {
      cat("[INFO] Retrying EFA with 1 factor...\n")
      efa_result <- safe(
        fa(efa_data, nfactors = 1, rotate = "oblimin", fm = "minres"),
        "fa (retry 1 factor)"
      )
      if (!is.null(efa_result)) k_factors <- 1
    }
    
    if (!is.null(efa_result)) {
      cat("\n=== EFA Results ===\n")
      print(efa_result)
      
      cat("\n=== Factor Loadings ===\n")
      print(efa_result$loadings)
      
      loadings_df <- as.data.frame(unclass(efa_result$loadings))
      loadings_df <- cbind(Variable = rownames(loadings_df), loadings_df)
      rownames(loadings_df) <- NULL
      write.csv(loadings_df,
                file.path(output_dir, "efa_loadings.csv"),
                row.names = FALSE)
      
      communalities_df <- data.frame(
        Variable       = names(efa_result$communality),
        h2_communality = as.numeric(efa_result$communality),
        u2_uniqueness  = as.numeric(efa_result$uniquenesses),
        complexity     = as.numeric(efa_result$complexity),
        stringsAsFactors = FALSE
      )
      write.csv(communalities_df,
                file.path(output_dir, "efa_communalities.csv"),
                row.names = FALSE)
      
      if (!is.null(efa_result$Vaccounted)) {
        va_df <- as.data.frame(efa_result$Vaccounted)
        va_df <- cbind(Metric = rownames(va_df), va_df)
        rownames(va_df) <- NULL
        write.csv(va_df,
                  file.path(output_dir, "efa_variance_accounted.csv"),
                  row.names = FALSE)
      }
      
      if (!is.null(efa_result$Phi)) {
        phi_df <- as.data.frame(efa_result$Phi)
        phi_df <- cbind(Factor = rownames(phi_df), phi_df)
        rownames(phi_df) <- NULL
        write.csv(phi_df,
                  file.path(output_dir, "efa_factor_correlations.csv"),
                  row.names = FALSE)
      }
      
      # ---- loading heatmap (ggplot) ----------------------------------------
      ldf <- as.data.frame(unclass(efa_result$loadings))
      ldf$Variable <- rownames(ldf)
      long <- do.call(rbind, lapply(setdiff(names(ldf), "Variable"),
                                    function(col) {
                                      data.frame(Variable = ldf$Variable,
                                                 Factor = col,
                                                 Loading = as.numeric(ldf[[col]]),
                                                 stringsAsFactors = FALSE)
                                    }))
      
      p_heat <- ggplot(long, aes(x = Factor, y = Variable, fill = Loading)) +
        geom_tile(colour = "white") +
        geom_text(aes(label = sprintf("%.2f", Loading)), size = 3) +
        scale_fill_gradient2(low = "firebrick", mid = "white",
                             high = "steelblue", midpoint = 0,
                             limits = c(-1, 1)) +
        theme_minimal(base_size = 11) +
        labs(title = "EFA Loadings Heatmap",
             x = "Factor", y = "Item")
      print(p_heat)
      safe(ggsave(file.path(output_dir, "efa_loadings_heatmap.png"),
                  p_heat, width = 9, height = 7, dpi = 150),
           "ggsave heatmap")
      
      # ---- fa.diagram (base graphics on PDF) -------------------------------
      safe(fa.diagram(efa_result,
                      main = paste0("EFA Factor Diagram (Oblimin, Minres, ",
                                    k_factors, " factors)")),
           "fa.diagram")
    }
    
    cat("\nRun finished:", as.character(Sys.time()), "\n")
    
  }, error = function(e) {
    cat("\n[FATAL] Analysis aborted:", conditionMessage(e), "\n")
    traceback()
  })
}

# ---- execute ----------------------------------------------------------------
run_efa()