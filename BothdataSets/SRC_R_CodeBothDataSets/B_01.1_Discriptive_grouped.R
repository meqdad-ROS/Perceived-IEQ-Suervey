cat("\014")
while (dev.cur() > 1) dev.off()
rm(list = ls())
# =============================================================================
# Grouped descriptive analysis comparing Sensitivity, Performance, and Effect
# across demographics. Hardened, function-scoped, guaranteed cleanup.
# =============================================================================

suppressPackageStartupMessages({
  library(readxl)
  library(ggplot2)
  library(ggtext)
  library(psych)
  library(patchwork)
  library(dplyr)
})

# Optional external plotter — only load if it exists
if (file.exists("SecondDataSet/plotpdf.R")) {
  source("SecondDataSet/plotpdf.R")
}

# ---- helpers ----------------------------------------------------------------
safe <- function(expr, label) {
  tryCatch(expr, error = function(e) {
    cat(sprintf("[WARN] %s failed: %s\n", label, conditionMessage(e)))
    NULL
  })
}

# Fallback density plotter used if plot_density_by_group is not available
fallback_density_by_group <- function(df, numeric_var, group_var,
                                      plot_title = NULL) {
  d <- df[, c(numeric_var, group_var), drop = FALSE]
  names(d) <- c("x", "g")
  d$x <- suppressWarnings(as.numeric(d$x))
  d <- d[!is.na(d$x) & !is.na(d$g), ]
  if (nrow(d) < 3 || length(unique(d$g)) < 2) {
    return(NULL)
  }
  ggplot(d, aes(x = x, fill = factor(g), colour = factor(g))) +
    geom_density(alpha = 0.35, na.rm = TRUE) +
    theme_minimal(base_size = 11) +
    labs(title = plot_title %||% paste("Density of", numeric_var,
                                       "by", group_var),
         x = numeric_var, y = "Density", fill = group_var, colour = group_var)
}

`%||%` <- function(a, b) if (is.null(a)) b else a

# Wrapper around external plotter with graceful fallback
safe_density_plot <- function(df, numeric_var, group_var) {
  if (exists("plot_density_by_group", mode = "function")) {
    p <- tryCatch(
      plot_density_by_group(
        df,
        numeric_var = numeric_var,
        group_var   = group_var,
        caption_text = paste("Density plot of", numeric_var),
        plot_title   = paste("Density by different", group_var),
        custom_colors = NULL
      ),
      error = function(e) {
        cat("[INFO] external plot_density_by_group failed for",
            numeric_var, "by", group_var, "-> using fallback\n")
        NULL
      }
    )
    if (!is.null(p)) return(p)
  }
  fallback_density_by_group(df, numeric_var, group_var)
}

# =============================================================================
# Main analysis wrapped so on.exit() always fires
# =============================================================================
run_grouped_descriptive <- function() {
  
  output_dir <- "/home/meqdad/Dropbox/Code packages/Research result-Sreejt-Meqdad/Analysis/analysis with sreajeth/BothdataSets/Results"
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  
  log_file <- file.path(output_dir, "B_01.1_GroupedDescriptive_results.txt")
  pdf_file <- file.path(output_dir, "B_01.1_GroupedDescriptive_plots.pdf")
  
  log_con <- file(log_file, open = "wt")
  sink(log_con, type = "output", split = TRUE)
  
  pdf(pdf_file, width = 12, height = 8, onefile = TRUE)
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
    
    data <- read.csv(data_path, header = TRUE, stringsAsFactors = FALSE)
    cat("Raw data dimensions:", nrow(data), "rows x", ncol(data), "cols\n")
    if (ncol(data) < 9) stop("Dataset has fewer than 9 columns; cannot locate item columns.")
    
    # ---- dynamic column blocks ----------------------------------------------
    qual_col   <- 3:min(8, ncol(data))
    numeric_col <- 9:ncol(data)
    if (length(numeric_col) < 2) stop("Need at least 2 numeric columns.")
    
    # ---- coerce numeric block -----------------------------------------------
    for (ci in numeric_col) {
      data[[ci]] <- suppressWarnings(as.numeric(data[[ci]]))
    }
    
    # ---- drop all-NA / zero-variance numeric columns ------------------------
    keep_num <- sapply(data[, numeric_col, drop = FALSE], function(x) {
      any(!is.na(x)) && var(x, na.rm = TRUE) > 0
    })
    if (sum(keep_num) == 0) stop("No usable numeric columns.")
    dropped <- names(data)[numeric_col][!keep_num]
    if (length(dropped) > 0) {
      cat("Dropping zero-variance/all-NA numeric cols:",
          paste(dropped, collapse = ", "), "\n")
    }
    numeric_col <- numeric_col[keep_num]
    
    # ---- keep complete cases on (qual + numeric) ----------------------------
    data <- data[complete.cases(data[, c(qual_col, numeric_col), drop = FALSE]), ]
    cat("Complete observations retained:", nrow(data), "\n\n")
    if (nrow(data) < 5) stop("Too few complete rows for grouped descriptives.")
    
    # =======================================================================
    # 1) OVERALL NUMERIC DESCRIPTIVES
    # =======================================================================
    overall_desc <- safe(
      as.data.frame(psych::describe(data[, numeric_col, drop = FALSE])),
      "psych::describe overall"
    )
    if (!is.null(overall_desc)) {
      overall_desc <- cbind(Variable = rownames(overall_desc), overall_desc)
      rownames(overall_desc) <- NULL
      write.csv(overall_desc,
                file.path(output_dir, "overall_numeric_descriptives.csv"),
                row.names = FALSE)
      cat("=== Overall Numeric Descriptives ===\n")
      print(overall_desc)
    }
    
    # =======================================================================
    # 2) GROUPED DESCRIPTIVES (numeric x qual)
    # =======================================================================
    grouped_rows <- list()
    n_groups_total <- 0
    
    for (j in qual_col) {
      gvar <- colnames(data)[j]
      for (i in numeric_col) {
        nvar <- colnames(data)[i]
        stats_by_g <- safe(
          psych::describeBy(data[[nvar]], group = data[[gvar]], mat = TRUE),
          paste("describeBy", nvar, "by", gvar)
        )
        if (is.null(stats_by_g) || nrow(stats_by_g) == 0) next
        
        stats_by_g$Numeric_Var <- nvar
        stats_by_g$Group_Var   <- gvar
        grouped_rows[[length(grouped_rows) + 1]] <- stats_by_g
        n_groups_total <- n_groups_total + nrow(stats_by_g)
      }
    }
    
    if (length(grouped_rows) > 0) {
      grouped_df <- do.call(rbind, grouped_rows)
      rownames(grouped_df) <- NULL
      write.csv(grouped_df,
                file.path(output_dir, "grouped_descriptives_summary.csv"),
                row.names = FALSE)
      cat("\nGrouped descriptive statistics saved (",
          nrow(grouped_df), "rows).\n")
    } else {
      cat("[WARN] No grouped descriptives produced.\n")
    }
    
    # =======================================================================
    # 3) DENSITY PLOTS — grouped by each qualitative variable
    # =======================================================================
    # Detect construct blocks from column names when possible
    nc <- colnames(data)[numeric_col]
    detect_block <- function(pattern) {
      hit <- grep(pattern, nc, ignore.case = TRUE, value = TRUE)
      if (length(hit) == 0) return(character(0))
      hit
    }
    
    sens_names   <- detect_block("^sens|sensitivity")
    perf_names   <- detect_block("^perf|performance")
    effect_names <- detect_block("^eff|effect")
    
    # If detection fails, fall back to the original fixed offsets 1:4, 5:8, 9:12
    used_fallback <- FALSE
    if (length(sens_names) == 0 && length(perf_names) == 0 &&
        length(effect_names) == 0) {
      used_fallback <- TRUE
      idx <- seq_along(numeric_col)
      sens_names   <- nc[idx[idx %% 12 %in% 1:4]]
      perf_names   <- nc[idx[idx %% 12 %in% 5:8]]
      effect_names <- nc[idx[idx %% 12 %in% 9:12]]
      cat("[INFO] Construct blocks not detected from names; using offset fallback.\n")
    }
    
    cat("\nDetected blocks:\n",
        "  Sensitivity:", paste(sens_names,   collapse = ", "), "\n",
        "  Performance:", paste(perf_names,   collapse = ", "), "\n",
        "  Effect:     ", paste(effect_names, collapse = ", "), "\n\n")
    
    # Remaining numeric columns not in the three blocks -> "other" block
    other_names <- setdiff(nc, c(sens_names, perf_names, effect_names))
    
    # ---- plot each block by each demographic --------------------------------
    blocks <- list(Sensitivity = sens_names,
                   Performance = perf_names,
                   Effect      = effect_names,
                   Other       = other_names)
    
    for (block_name in names(blocks)) {
      vars <- blocks[[block_name]]
      if (length(vars) == 0) next
      
      for (j in qual_col) {
        gvar <- colnames(data)[j]
        plot_list <- list()
        
        for (v in vars) {
          p <- safe_density_plot(data, v, gvar)
          if (!is.null(p)) plot_list[[length(plot_list) + 1]] <- p
        }
        
        if (length(plot_list) == 0) next
        
        combined <- wrap_plots(plot_list,
                               ncol = min(2, length(plot_list))) +
          plot_annotation(
            title = paste0(block_name, " — density by ", gvar)
          )
        
        print(combined)
        
        png_file <- file.path(
          output_dir,
          paste0("grouped_density_",
                 gsub("[^A-Za-z0-9_]", "_", block_name), "_by_",
                 gsub("[^A-Za-z0-9_]", "_", gvar), ".png")
        )
        safe(ggsave(png_file, combined,
                    width = 12, height = 8, dpi = 150),
             paste("ggsave", block_name, gvar))
      }
    }
    
    cat("\nRun finished:", as.character(Sys.time()), "\n")
    
  }, error = function(e) {
    cat("\n[FATAL] Analysis aborted:", conditionMessage(e), "\n")
    traceback()
  })
}

# ---- execute ----------------------------------------------------------------
run_grouped_descriptive()