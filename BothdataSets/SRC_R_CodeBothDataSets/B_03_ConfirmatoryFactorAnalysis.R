cat("\014")
while (dev.cur() > 1) dev.off()
rm(list = ls())
# =============================================================================
# Confirmatory Factor Analysis (CFA)
# Hardened, function-scoped, guaranteed device/sink cleanup.
# =============================================================================

suppressPackageStartupMessages({
  library(lavaan)
  library(semPlot)
  library(ggplot2)
})

# ---- helpers ----------------------------------------------------------------
safe <- function(expr, label) {
  tryCatch(expr, error = function(e) {
    cat(sprintf("[WARN] %s failed: %s\n", label, conditionMessage(e)))
    NULL
  })
}

# Resolve a possibly-mangled column name
resolve_col <- function(df, target) {
  if (target %in% colnames(df)) return(target)
  # Normalize: collapse dots/underscores/spaces to a single underscore
  norm <- function(x) gsub("[^A-Za-z0-9]+", "_", x)
  hits <- which(norm(colnames(df)) == norm(target))
  if (length(hits) == 1) {
    cat(sprintf("[INFO] Column '%s' matched as '%s'\n",
                target, colnames(df)[hits]))
    return(colnames(df)[hits])
  }
  # Loose fallback
  hits2 <- grep(norm(target), norm(colnames(df)), fixed = TRUE)
  if (length(hits2) == 1) {
    cat(sprintf("[INFO] Column '%s' matched loosely as '%s'\n",
                target, colnames(df)[hits2]))
    return(colnames(df)[hits2])
  }
  NA_character_
}

# =============================================================================
# Main CFA wrapped so on.exit() always runs
# =============================================================================
run_cfa <- function() {
  
  output_dir <- "/home/meqdad/Dropbox/Code packages/Research result-Sreejt-Meqdad/Analysis/analysis with sreajeth/BothdataSets/Results"
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  
  log_file <- file.path(output_dir, "B_03_ConfirmatoryFactorAnalysis_results.txt")
  pdf_file <- file.path(output_dir, "B_03_ConfirmatoryFactorAnalysis_plots.pdf")
  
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
    
    # ---- resolve required columns -------------------------------------------
    required_cols <- c(
      "AQ.sensitivity", "TC.sensitivity", "SQ.sensitivity", "LQ.sensitivity",
      "Performance.under.AQ", "Performance.under.TC",
      "Performance.under.LQ", "Performance.under.SQ",
      "Effect...AQ", "Effect...TC", "Effect...LQ", "Effect...SQ"
    )
    resolved <- sapply(required_cols, function(x) resolve_col(survey_data, x))
    missing_cols <- names(resolved)[is.na(resolved)]
    if (length(missing_cols) > 0) {
      stop("Missing required columns in dataset: ",
           paste(missing_cols, collapse = ", "),
           "\nAvailable columns:\n  ",
           paste(colnames(survey_data), collapse = ", "))
    }
    cat("\nResolved columns:\n")
    for (i in seq_along(required_cols)) {
      cat("  ", required_cols[i], " -> ", resolved[i], "\n")
    }
    
    # ---- coerce to numeric and filter complete cases ------------------------
    cfa_items <- as.data.frame(
      lapply(survey_data[, resolved, drop = FALSE],
             function(x) suppressWarnings(as.numeric(x))),
      stringsAsFactors = FALSE
    )
    names(cfa_items) <- required_cols  # canonical names for lavaan
    
    n_before <- nrow(cfa_items)
    cfa_items <- na.omit(cfa_items)
    cat("Rows loaded:", n_before,
        "| Complete rows on CFA items:", nrow(cfa_items), "\n\n")
    
    # ---- zero-variance check ------------------------------------------------
    vars <- apply(cfa_items, 2, var, na.rm = TRUE)
    zero <- !is.na(vars) & vars == 0
    if (any(zero)) {
      stop("Zero-variance columns cannot be modelled: ",
           paste(names(cfa_items)[zero], collapse = ", "))
    }
    if (nrow(cfa_items) < 20) {
      stop("Too few complete rows for CFA: ", nrow(cfa_items))
    }
    
    # =======================================================================
    # 1) DEFINE AND FIT MODEL
    # =======================================================================
    cfa_model <- '
      MR3 =~ AQ.sensitivity + TC.sensitivity + SQ.sensitivity + LQ.sensitivity
      MR2 =~ Performance.under.AQ + Performance.under.TC + Performance.under.LQ + Performance.under.SQ
      MR1 =~ Effect...AQ + Effect...TC
      MR4 =~ Effect...LQ + Effect...SQ

      MR2 ~~ MR4
      MR2 ~~ MR3
      MR2 ~~ MR1
      MR4 ~~ MR3
      MR4 ~~ MR1
      MR3 ~~ MR1
    '
    
    cfa_fit <- safe(
      cfa(cfa_model, data = cfa_items),
      "cfa (initial fit)"
    )
    if (is.null(cfa_fit)) stop("CFA model failed to fit — see log.")
    
    converged <- isTRUE(lavInspect(cfa_fit, "converged"))
    cat("Converged:", converged, "\n")
    if (!converged) {
      cat("[WARN] CFA did not converge; downstream exports may be unreliable.\n")
    }
    
    # ---- full summary -------------------------------------------------------
    cat("\n=== CFA Summary ===\n")
    print(summary(cfa_fit, fit.measures = TRUE, standardized = TRUE))
    
    # =======================================================================
    # 2) PARAMETER ESTIMATES
    # =======================================================================
    param_est <- safe(parameterEstimates(cfa_fit, standardized = TRUE),
                      "parameterEstimates")
    if (!is.null(param_est)) {
      cat("\n=== Parameter Estimates (Standardized) ===\n")
      print(param_est)
      write.csv(param_est,
                file.path(output_dir, "cfa_parameter_estimates.csv"),
                row.names = FALSE)
      
      std_loadings <- param_est[param_est$op == "=~", ]
      write.csv(std_loadings,
                file.path(output_dir, "cfa_standardized_loadings.csv"),
                row.names = FALSE)
      
      # Regressions (none in pure CFA, but useful if future models add them)
      reg_rows <- param_est[param_est$op == "~", ]
      if (nrow(reg_rows) > 0) {
        write.csv(reg_rows,
                  file.path(output_dir, "cfa_regressions.csv"),
                  row.names = FALSE)
      }
      
      # Covariances among latent factors
      cov_rows <- param_est[param_est$op == "~~" & param_est$lhs != param_est$rhs, ]
      if (nrow(cov_rows) > 0) {
        write.csv(cov_rows,
                  file.path(output_dir, "cfa_latent_covariances.csv"),
                  row.names = FALSE)
      }
    }
    
    # =======================================================================
    # 3) FIT MEASURES (full + key subset)
    # =======================================================================
    fit_meas <- safe(fitMeasures(cfa_fit), "fitMeasures")
    if (!is.null(fit_meas)) {
      fit_df <- data.frame(
        Measure = names(fit_meas),
        Value   = as.numeric(fit_meas),
        stringsAsFactors = FALSE
      )
      write.csv(fit_df,
                file.path(output_dir, "cfa_fit_measures.csv"),
                row.names = FALSE)
      
      key_names <- c("chisq", "df", "pvalue", "cfi", "tli", "rmsea",
                     "rmsea.ci.lower", "rmsea.ci.upper", "srmr",
                     "aic", "bic", "npar")
      key_df <- fit_df[fit_df$Measure %in% key_names, ]
      write.csv(key_df,
                file.path(output_dir, "cfa_fit_measures_key.csv"),
                row.names = FALSE)
      
      cat("\n=== Key Fit Measures ===\n")
      print(key_df)
    }
    
    # =======================================================================
    # 4) R², RESIDUALS, MODIFICATION INDICES
    # =======================================================================
    rsq <- safe(lavInspect(cfa_fit, "rsquare"), "rsquare")
    if (!is.null(rsq)) {
      rsq_df <- data.frame(Variable = names(rsq),
                           R2 = as.numeric(rsq),
                           stringsAsFactors = FALSE)
      write.csv(rsq_df,
                file.path(output_dir, "cfa_rsquare.csv"),
                row.names = FALSE)
    }
    
    resid <- safe(residuals(cfa_fit, type = "cor.bollen"),
                  "residuals (cor.bollen)")
    if (!is.null(resid)) {
      write.csv(as.data.frame(resid),
                file.path(output_dir, "cfa_residuals.csv"),
                row.names = TRUE)
    }
    
    mi <- safe(modindices(cfa_fit, sort. = TRUE), "modindices")
    if (!is.null(mi)) {
      write.csv(mi,
                file.path(output_dir, "cfa_modification_indices.csv"),
                row.names = FALSE)
    }
    
    # =======================================================================
    # 5) FACTOR SCORES
    # =======================================================================
    if (converged) {
      factor_scores <- safe(as.data.frame(lavPredict(cfa_fit)),
                            "lavPredict")
      if (!is.null(factor_scores)) {
        factor_scores$Row_ID <- rownames(cfa_items)[seq_len(nrow(factor_scores))]
        write.csv(factor_scores,
                  file.path(output_dir, "cfa_factors_output_data.csv"),
                  row.names = FALSE)
        cat("\nFactor scores exported:", nrow(factor_scores),
            "rows x", ncol(factor_scores) - 1, "columns.\n")
      }
    } else {
      cat("\n[WARN] CFA did not converge; factor scores not exported.\n")
    }
    
    # =======================================================================
    # 6) PLOTS — semPaths (unstandardized + standardized) on PDF + PNG
    # =======================================================================
    draw_sempaths <- function(fit, what, main_title, png_file) {
      safe({
        semPaths(fit, whatLabels = what, layout = "tree",
                 curvePivot = TRUE, exoCov = TRUE,
                 esize = 0.5, edge.label.cex = 0.8,
                 fade = FALSE, intercepts = FALSE, residuals = FALSE,
                 main = main_title)
      }, paste("semPaths", what, "(PDF)"))
      
      safe({
        png(png_file, width = 1400, height = 1000, res = 150)
        semPaths(fit, whatLabels = what, layout = "tree",
                 curvePivot = TRUE, exoCov = TRUE,
                 esize = 0.5, edge.label.cex = 0.8,
                 fade = FALSE, intercepts = FALSE, residuals = FALSE,
                 main = main_title)
        dev.off()
      }, paste("semPaths", what, "(PNG)"))
    }
    
    draw_sempaths(cfa_fit, "est",
                  "Confirmatory Factor Analysis Model (Unstandardized)",
                  file.path(output_dir, "cfa_semPaths_unstandardized.png"))
    draw_sempaths(cfa_fit, "std",
                  "Confirmatory Factor Analysis Model (Standardized)",
                  file.path(output_dir, "cfa_semPaths_standardized.png"))
    
    # ---- optional: ggplot loading bar chart ---------------------------------
    if (!is.null(param_est)) {
      ldf <- param_est[param_est$op == "=~", ]
      if (nrow(ldf) > 0 && "std.all" %in% names(ldf)) {
        ldf$path <- paste(ldf$lhs, "->", ldf$rhs)
        p_load <- ggplot(ldf,
                         aes(x = reorder(path, std.all),
                             y = std.all, fill = lhs)) +
          geom_col(show.legend = FALSE) +
          coord_flip() +
          theme_minimal(base_size = 11) +
          labs(title = "Standardized CFA Loadings",
               x = "Path", y = "Standardized loading")
        print(p_load)
        safe(ggsave(file.path(output_dir,
                              "cfa_standardized_loadings.png"),
                    p_load, width = 9, height = 7, dpi = 150),
             "ggsave cfa loadings")
      }
    }
    
    cat("\nRun finished:", as.character(Sys.time()), "\n")
    
  }, error = function(e) {
    cat("\n[FATAL] Analysis aborted:", conditionMessage(e), "\n")
    traceback()
  })
}

# ---- execute ----------------------------------------------------------------
run_cfa()