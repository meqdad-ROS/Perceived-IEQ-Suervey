# Hypotheses testing and ANOVA/MANOVA tests for different groups
# Written by Meqdad Hasan

cat("\014")
while (dev.cur() > 1) dev.off()
rm(list = ls())
# =============================================================================
# Hypotheses testing and ANOVA / MANOVA / Tukey HSD / emmeans
# Hardened, function-scoped, guaranteed device/sink cleanup.
# =============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(reshape2)
  library(car)
  library(multcomp)
  library(emmeans)
})

# ---- optional external ANOVA helpers ----------------------------------------
if (file.exists("BothdataSets/anova.r")) {
  source("BothdataSets/anova.r")
}

# ---- inline fallbacks if anova.r is missing ---------------------------------
if (!exists("One_way_Anova", mode = "function")) {
  One_way_Anova <- function(variable, value, plot = TRUE, export = TRUE,
                            output_dir = tempdir(), label = NULL) {
    df <- data.frame(Variable = as.factor(variable),
                     value    = suppressWarnings(as.numeric(value)))
    df <- df[!is.na(df$Variable) & !is.na(df$value), ]
    if (nrow(df) < 3 || nlevels(droplevels(df$Variable)) < 2) return(NA_real_)
    df$Variable <- droplevels(df$Variable)
    fit <- aov(value ~ Variable, data = df)
    p <- summary(fit)[[1]][["Pr(>F)"]][1]
    p
  }
}

if (!exists("two_way_anova", mode = "function")) {
  two_way_anova <- function(variable1, variable2, value, plot = TRUE,
                            export = TRUE, output_dir = tempdir(),
                            label = NULL) {
    df <- data.frame(Variable = as.factor(variable1),
                     group    = as.factor(variable2),
                     value    = suppressWarnings(as.numeric(value)))
    df <- df[!is.na(df$Variable) & !is.na(df$group) & !is.na(df$value), ]
    if (nrow(df) < 4 ||
        nlevels(droplevels(df$Variable)) < 2 ||
        nlevels(droplevels(df$group)) < 2) {
      return(c(Variable = NA_real_, group = NA_real_,
               `Variable:group` = NA_real_))
    }
    df$Variable <- droplevels(df$Variable)
    df$group    <- droplevels(df$group)
    fit <- aov(value ~ Variable * group, data = df)
    tab <- summary(fit)[[1]]
    rn <- trimws(rownames(tab))
    rownames(tab) <- rn
    pvec <- tab[["Pr(>F)"]]
    names(pvec) <- rn
    c(Variable         = unname(pvec["Variable"]),
      group            = unname(pvec["group"]),
      `Variable:group` = unname(pvec["Variable:group"]))
  }
}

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

`%||%` <- function(a, b) if (is.null(a)) b else a

# =============================================================================
# Main wrapped so on.exit() always runs
# =============================================================================
run_hypothesis_testing <- function() {
  
  output_dir <- "/home/meqdad/Dropbox/Code packages/Research result-Sreejt-Meqdad/Analysis/analysis with sreajeth/BothdataSets/Results"
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  
  log_file <- file.path(output_dir, "B_06_Hypothesis_testing_results.txt")
  pdf_file <- file.path(output_dir, "B_06_Hypothesis_testing_plots.pdf")
  
  log_con <- file(log_file, open = "wt")
  sink(log_con, type = "output", split = TRUE)
  
  pdf(pdf_file, width = 11, height = 7, onefile = TRUE)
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
    cat("Raw data dimensions:", nrow(data), "rows x", ncol(data), "cols\n")
    if (ncol(data) < 10) {
      stop("Dataset has fewer than 10 columns; expected 6 demographics + 4 outcomes.")
    }
    Names <- colnames(data)
    
    # ---- dynamic column blocks ----------------------------------------------
    qual_idx <- 1:6
    out_idx  <- 7:10
    if (length(out_idx) == 0) stop("No outcome columns detected.")
    cat("Demographic columns:", paste(Names[qual_idx], collapse = ", "), "\n")
    cat("Outcome columns:   ", paste(Names[out_idx],  collapse = ", "), "\n\n")
    
    # =======================================================================
    # 1) ONE-WAY ANOVA (6 x 4)
    # =======================================================================
    cat("=== Output result of ONE-WAY ANOVA test over variables and factors ===\n")
    one_way_rows <- list()
    l <- 1
    for (i in qual_idx) {
      for (j in out_idx) {
        res_p <- safe(
          One_way_Anova(data[, i], data[, j], plot = FALSE, export = FALSE),
          paste("One-way", Names[i], "~", Names[j])
        )
        p_scalar <- if (is.null(res_p)) NA_real_ else as.numeric(res_p)[1]
        cat("[", l, "] One-way ANOVA of group ", Names[i],
            " regarding ", Names[j], " p = ", p_scalar, "\n", sep = "")
        one_way_rows[[l]] <- data.frame(
          Index        = l,
          Group_Var    = Names[i],
          Outcome_Var  = Names[j],
          P_Value      = p_scalar,
          Significant  = !is.na(p_scalar) && p_scalar < 0.05,
          stringsAsFactors = FALSE
        )
        l <- l + 1
      }
    }
    one_way_df <- if (length(one_way_rows) > 0) do.call(rbind, one_way_rows) else
      data.frame(Index = integer(), Group_Var = character(),
                 Outcome_Var = character(), P_Value = numeric(),
                 Significant = logical(), stringsAsFactors = FALSE)
    
    # BH-FDR adjustment (additive)
    one_way_df$P_Value_BH_FDR       <- p.adjust(one_way_df$P_Value, method = "BH")
    one_way_df$Significant_BH_FDR   <- !is.na(one_way_df$P_Value_BH_FDR) &
      one_way_df$P_Value_BH_FDR < 0.05
    
    write.csv(one_way_df,
              file.path(output_dir, "one_way_anova_summary.csv"),
              row.names = FALSE)
    
    # =======================================================================
    # 2) TWO-WAY ANOVA (15 pairs x 4 outcomes)
    # =======================================================================
    cat("\n=== Output result of TWO-WAY ANOVA test over variables and factors ===\n")
    two_way_rows <- list()
    l <- 1
    for (i in 1:5) {
      for (n in (i + 1):6) {
        for (j in out_idx) {
          res_p <- safe(
            two_way_anova(data[, i], data[, n], data[, j],
                          plot = FALSE, export = FALSE),
            paste("Two-way", Names[i], "x", Names[n], "~", Names[j])
          )
          p_vec <- if (is.null(res_p)) rep(NA_real_, 3) else as.numeric(res_p)
          cat("[", l, "] Two-way ANOVA of ", Names[i], " x ", Names[n],
              " regarding ", Names[j], " p = ",
              paste(format(p_vec, digits = 4), collapse = ", "),
              "\n", sep = "")
          two_way_rows[[l]] <- data.frame(
            Index         = l,
            Factor1       = Names[i],
            Factor2       = Names[n],
            Outcome_Var   = Names[j],
            P_Factor1     = p_vec[1],
            P_Factor2     = p_vec[2],
            P_Interaction = p_vec[3],
            stringsAsFactors = FALSE
          )
          l <- l + 1
        }
      }
    }
    two_way_df <- if (length(two_way_rows) > 0) do.call(rbind, two_way_rows) else
      data.frame(Index = integer(), Factor1 = character(),
                 Factor2 = character(), Outcome_Var = character(),
                 P_Factor1 = numeric(), P_Factor2 = numeric(),
                 P_Interaction = numeric(), stringsAsFactors = FALSE)
    
    two_way_df$P_Interaction_BH_FDR <- p.adjust(two_way_df$P_Interaction,
                                                method = "BH")
    two_way_df$Significant_Interaction <- !is.na(two_way_df$P_Interaction) &
      two_way_df$P_Interaction < 0.05
    
    write.csv(two_way_df,
              file.path(output_dir, "two_way_anova_summary.csv"),
              row.names = FALSE)
    
    # ---- simple boxplot (base graphics) -------------------------------------
    if (all(c("Sensitivity", "Gender") %in% colnames(data))) {
      safe({
        boxplot(Sensitivity ~ Gender, data = data,
                main = "Boxplot of Sensitivity by Gender",
                xlab = "Gender", ylab = "Sensitivity",
                col = c("lightblue", "lightgreen", "lightpink"),
                border = "darkblue")
      }, "boxplot Sensitivity ~ Gender")
    } else {
      cat("[INFO] Skipping 'Sensitivity ~ Gender' boxplot ",
          "(columns not found by exact name).\n")
    }
    
    # =======================================================================
    # 3) MANOVA — one demographic at a time
    # =======================================================================
    cat("\n=== MANOVA Tests ===\n")
    manova_factors <- c("Location.of.Leaving", "Occupation", "age",
                        "Length", "Weight", "Gender")
    outcome_names  <- c("Sensitivity", "Performance",
                        "Th_AQ_Effect", "Li_So_Effect")
    
    manova_factors_resolved <- sapply(manova_factors,
                                      function(x) resolve_col(data, x))
    outcome_names_resolved  <- sapply(outcome_names,
                                      function(x) resolve_col(data, x))
    
    manova_rows <- list()
    for (idx in seq_along(manova_factors_resolved)) {
      mf <- manova_factors_resolved[idx]
      if (is.na(mf)) {
        cat("[WARN] MANOVA factor not found: ", manova_factors[idx], "\n")
        next
      }
      if (any(is.na(outcome_names_resolved))) {
        cat("[WARN] Some MANOVA outcomes missing: ",
            paste(outcome_names[is.na(outcome_names_resolved)],
                  collapse = ", "), "\n")
        next
      }
      
      cat("\n--- MANOVA (", idx, "): ", manova_factors[idx],
          " (", mf, ") ---\n", sep = "")
      
      # Keep only rows complete on the involved columns
      cols_used <- c(outcome_names_resolved, mf)
      fit_df <- data[complete.cases(data[, cols_used, drop = FALSE]),
                     cols_used, drop = FALSE]
      fit_df[[mf]] <- as.factor(fit_df[[mf]])
      
      lhs <- paste0("cbind(", paste(outcome_names_resolved, collapse = ", "), ")")
      fml <- as.formula(paste(lhs, "~", mf))
      
      manova_results <- safe(manova(fml, data = fit_df),
                             paste("manova", mf))
      if (is.null(manova_results)) next
      
      sm <- summary(manova_results)
      print(sm)
      print(summary.aov(manova_results))
      stats_mat <- sm$stats
      manova_rows[[idx]] <- data.frame(
        Factor   = manova_factors[idx],
        Pillai   = stats_mat[1, "Pillai"],
        Approx_F = stats_mat[1, "approx F"],
        Num_DF   = stats_mat[1, "num Df"],
        Den_DF   = stats_mat[1, "den Df"],
        P_Value  = stats_mat[1, "Pr(>F)"],
        stringsAsFactors = FALSE
      )
    }
    manova_df <- if (length(manova_rows) > 0) do.call(rbind, manova_rows) else
      data.frame(Factor = character(), Pillai = numeric(),
                 Approx_F = numeric(), Num_DF = numeric(),
                 Den_DF = numeric(), P_Value = numeric(),
                 stringsAsFactors = FALSE)
    write.csv(manova_df,
              file.path(output_dir, "manova_summary.csv"),
              row.names = FALSE)
    
    # =======================================================================
    # 4) ONE-WAY ANOVA + TukeyHSD POST-HOC
    # =======================================================================
    cat("\n=== ANOVA + TukeyHSD Post-Hoc Tests ===\n")
    tukey_specs <- list(
      c("Performance",      "Location.of.Leaving"),
      c("Th_AQ_Effect",     "Location.of.Leaving"),
      c("Performance",      "Occupation"),
      c("Th_AQ_Effect",     "Occupation"),
      c("Li_So_Effect",     "Occupation"),
      c("Th_AQ_Effect",     "age"),
      c("Li_So_Effect",     "age"),
      c("Performance",      "Length"),
      c("Th_AQ_Effect",     "Weight"),
      c("Sensitivity",      "Gender"),
      c("Performance",      "Gender"),
      c("Th_AQ_Effect",     "Gender")
    )
    
    tukey_sig_list <- list()
    for (idx in seq_along(tukey_specs)) {
      resp_raw <- tukey_specs[[idx]][1]
      grp_raw  <- tukey_specs[[idx]][2]
      resp     <- resolve_col(data, resp_raw)
      grp      <- resolve_col(data, grp_raw)
      if (is.na(resp) || is.na(grp)) {
        cat("[WARN] Tukey spec skipped — column not found: ",
            resp_raw, " ~ ", grp_raw, "\n")
        next
      }
      cat("\n--- (", idx, ") ", resp_raw, " ~ ", grp_raw, " ---\n", sep = "")
      
      # Complete cases only
      fit_df <- data[complete.cases(data[, c(resp, grp), drop = FALSE]),
                     , drop = FALSE]
      fit_df[[grp]] <- as.factor(fit_df[[grp]])
      fit_df[[resp]] <- suppressWarnings(as.numeric(fit_df[[resp]]))
      fit_df <- fit_df[!is.na(fit_df[[resp]]), , drop = FALSE]
      
      if (nrow(fit_df) < 4 || nlevels(droplevels(fit_df[[grp]])) < 2) {
        cat("[WARN] Tukey spec skipped — insufficient data\n")
        next
      }
      fit_df[[grp]] <- droplevels(fit_df[[grp]])
      
      anova_model <- lm(reformulate(grp, resp), data = fit_df)
      anova_results <- safe(Anova(anova_model),
                            paste("car::Anova", resp_raw, grp_raw))
      if (!is.null(anova_results)) print(anova_results)
      
      tukey_results <- safe(TukeyHSD(aov(anova_model)),
                            paste("TukeyHSD", resp_raw, grp_raw))
      if (is.null(tukey_results)) next
      
      print(tukey_results)
      safe(plot(tukey_results, las = 1),
           paste("plot TukeyHSD", resp_raw, grp_raw))
      
      # PNG version of the Tukey plot for convenience
      png_file <- file.path(
        output_dir,
        paste0("tukey_",
               gsub("[^A-Za-z0-9_]", "_", resp_raw), "_by_",
               gsub("[^A-Za-z0-9_]", "_", grp_raw), ".png")
      )
      safe({
        png(png_file, width = 1400, height = 900, res = 150)
        plot(tukey_results, las = 1)
        dev.off()
      }, paste("PNG TukeyHSD", resp_raw, grp_raw))
      
      tmat <- tukey_results[[grp]]
      sig_mask <- !is.na(tmat[, "p adj"]) & tmat[, "p adj"] < 0.05
      sig_mat <- tmat[sig_mask, , drop = FALSE]
      cat("Significant pairwise comparisons (p adj < 0.05):\n")
      print(sig_mat)
      if (nrow(sig_mat) > 0) {
        sig_df <- as.data.frame(sig_mat)
        sig_df <- cbind(
          Outcome    = resp_raw,
          Factor     = grp_raw,
          Comparison = rownames(sig_mat),
          sig_df,
          stringsAsFactors = FALSE
        )
        rownames(sig_df) <- NULL
        tukey_sig_list[[length(tukey_sig_list) + 1]] <- sig_df
      }
    }
    
    tukey_sig_df <- if (length(tukey_sig_list) > 0) {
      do.call(rbind, tukey_sig_list)
    } else {
      data.frame(Outcome = character(), Factor = character(),
                 Comparison = character(), diff = numeric(),
                 lwr = numeric(), upr = numeric(),
                 `p adj` = numeric(), check.names = FALSE,
                 stringsAsFactors = FALSE)
    }
    write.csv(tukey_sig_df,
              file.path(output_dir, "tukey_posthoc_significant.csv"),
              row.names = FALSE)
    
    # =======================================================================
    # 5) TWO-WAY INTERACTION ANALYSES (emmeans + plots)
    # =======================================================================
    cat("\n=== Two-Way Interaction Analyses (emmeans) ===\n")
    interaction_specs <- list(
      c("Sensitivity",    "Location.of.Leaving", "Occupation"),
      c("Th_AQ_Effect",   "Location.of.Leaving", "Occupation"),
      c("Performance",    "Location.of.Leaving", "age"),
      c("Th_AQ_Effect",   "Weight",              "Gender"),
      c("Li_So_Effect",   "Weight",              "Gender")
    )
    
    emm_sig_list <- list()
    for (idx in seq_along(interaction_specs)) {
      resp_raw <- interaction_specs[[idx]][1]
      f1_raw   <- interaction_specs[[idx]][2]
      f2_raw   <- interaction_specs[[idx]][3]
      
      resp <- resolve_col(data, resp_raw)
      f1   <- resolve_col(data, f1_raw)
      f2   <- resolve_col(data, f2_raw)
      
      if (any(is.na(c(resp, f1, f2)))) {
        cat("[WARN] Interaction spec skipped — column not found\n")
        next
      }
      cat("\n--- Interaction [", idx, "]: ", resp_raw, " ~ ",
          f1_raw, " * ", f2_raw, " ---\n", sep = "")
      
      fit_df <- data[complete.cases(data[, c(resp, f1, f2), drop = FALSE]),
                     , drop = FALSE]
      fit_df[[f1]] <- as.factor(fit_df[[f1]])
      fit_df[[f2]] <- as.factor(fit_df[[f2]])
      fit_df[[resp]] <- suppressWarnings(as.numeric(fit_df[[resp]]))
      fit_df <- fit_df[!is.na(fit_df[[resp]]), , drop = FALSE]
      fit_df[[f1]] <- droplevels(fit_df[[f1]])
      fit_df[[f2]] <- droplevels(fit_df[[f2]])
      
      if (nrow(fit_df) < 4 ||
          nlevels(fit_df[[f1]]) < 2 || nlevels(fit_df[[f2]]) < 2) {
        cat("[WARN] Interaction spec skipped — insufficient data\n")
        next
      }
      
      # base interaction.plot
      safe({
        n_f2 <- nlevels(fit_df[[f2]])
        interaction.plot(
          fit_df[[f1]], fit_df[[f2]], fit_df[[resp]],
          xlab = f1_raw, ylab = paste("Mean", resp_raw),
          trace.label = f2_raw,
          col = seq_len(max(2, n_f2)),
          pch = seq_len(max(2, n_f2)), lwd = 2,
          main = paste("Interaction Plot:", resp_raw,
                       "by", f1_raw, "and", f2_raw)
        )
      }, paste("interaction.plot", resp_raw, f1_raw, f2_raw))
      
      # ggplot boxplot
      p_box <- ggplot(fit_df,
                      aes(x = interaction(.data[[f1]], .data[[f2]]),
                          y = .data[[resp]])) +
        geom_boxplot(fill = "lightblue", alpha = 0.7) +
        labs(x = paste("Interaction of", f1_raw, "and", f2_raw),
             y = resp_raw,
             title = paste(resp_raw, "by", f1_raw, "x", f2_raw)) +
        theme_minimal() +
        theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 7))
      print(p_box)
      
      png_file <- file.path(
        output_dir,
        paste0("interaction_boxplot_",
               gsub("[^A-Za-z0-9_]", "_", resp_raw), "_",
               gsub("[^A-Za-z0-9_]", "_", f1_raw), "_x_",
               gsub("[^A-Za-z0-9_]", "_", f2_raw), ".png")
      )
      safe(ggsave(png_file, p_box, width = 10, height = 6, dpi = 150),
           paste("ggsave interaction", resp_raw, f1_raw, f2_raw))
      
      # emmeans
      fml <- as.formula(paste(resp, "~", f1, "*", f2))
      anova_model <- aov(fml, data = fit_df)
      emm_fml <- as.formula(paste("~", f1, "*", f2))
      emm <- safe(emmeans(anova_model, emm_fml),
                  paste("emmeans", resp_raw, f1_raw, f2_raw))
      if (is.null(emm)) next
      
      cmp <- safe(pairs(emm, adjust = "tukey"),
                  paste("pairs emmeans", resp_raw, f1_raw, f2_raw))
      if (is.null(cmp)) next
      
      cmp_df <- as.data.frame(cmp)
      sig_cmp <- cmp_df[!is.na(cmp_df$p.value) & cmp_df$p.value < 0.05, ,
                        drop = FALSE]
      print(sig_cmp)
      if (nrow(sig_cmp) > 0) {
        sig_cmp$Outcome <- resp_raw
        sig_cmp$Factor1 <- f1_raw
        sig_cmp$Factor2 <- f2_raw
        emm_sig_list[[length(emm_sig_list) + 1]] <- sig_cmp
      }
    }
    emm_sig_df <- if (length(emm_sig_list) > 0) {
      do.call(rbind, emm_sig_list)
    } else {
      data.frame(contrast = character(), estimate = numeric(),
                 SE = numeric(), df = numeric(),
                 t.ratio = numeric(), p.value = numeric(),
                 Outcome = character(), Factor1 = character(),
                 Factor2 = character(),
                 stringsAsFactors = FALSE)
    }
    write.csv(emm_sig_df,
              file.path(output_dir, "emmeans_pairwise_significant.csv"),
              row.names = FALSE)
    
    cat("\nRun finished:", as.character(Sys.time()), "\n")
    
  }, error = function(e) {
    cat("\n[FATAL] Analysis aborted:", conditionMessage(e), "\n")
    traceback()
  })
}

# ---- execute ----------------------------------------------------------------
run_hypothesis_testing()