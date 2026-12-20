# ============================================================
# S_06b MANOVA and Pairwise Post-Hoc Analysis — polished & visualized
# ============================================================
cat("\014")
while (dev.cur() > 1) dev.off()
rm(list = ls())
gc()

# --- Libraries --------------------------------------------------------------
library(ggplot2)
library(reshape2)
library(car)
library(multcomp)

# --- Source helper (flexible location) --------------------------------------
base_result_dir <- path.expand(
  "/home/meqdad/Dropbox/Code packages/Research result-Sreejt-Meqdad/Analysis/analysis with sreajeth/SecondDataSet/result"
)

helper_candidates <- c(
  "SecondDataSet/SRC_R_CodeSecondDataSets/S_anova.r",
  "S_anova.r",
  file.path(base_result_dir, "S_anova.r")
)
helper_found <- helper_candidates[file.exists(helper_candidates)][1]
if (!is.na(helper_found)) {
  source(helper_found)
  cat("Sourced helper:", helper_found, "\n")
} else {
  stop("S_anova.r not found; cannot run ANOVA helpers.")
}

# --- Output directory (as requested) ----------------------------------------
result_dir <- base_result_dir
if (!dir.exists(result_dir)) dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)
if (!dir.exists(result_dir)) stop("Could not create output directory: ", result_dir)

plot_dir <- file.path(result_dir, "plots_manova")
if (!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

txt_file <- file.path(result_dir, "Manova_post_hoc_summary.txt")
sink(txt_file, split = TRUE)
on.exit(while (sink.number() > 0) sink(), add = TRUE)

cat("=== MANOVA and Pairwise Post-Hoc Analysis ===\n")
cat("Run timestamp:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
cat("Output directory:", result_dir, "\n")
cat("Plots directory :", plot_dir, "\n\n")

# --- Safe ggplot save --------------------------------------------------------
save_plot <- function(p, filename, width = 10, height = 8) {
  if (is.null(p)) return(invisible(NULL))
  tryCatch(
    ggsave(file.path(plot_dir, filename), plot = p,
           width = width, height = height, dpi = 150),
    error = function(e) cat("ggsave failed for", filename, ":", conditionMessage(e), "\n")
  )
  invisible(p)
}

# ============================================================
# 1. Load data
# ============================================================
myData <- read.csv("SecondDataSet/Result of analysis/Grouped_cfa_SECOND_factors_outout_data.csv",
                   header = TRUE, quote = "\"")
Data <- myData
Names <- colnames(myData)
cat("Raw data:", nrow(Data), "rows x", ncol(Data), "cols\n\n")

dv_cols <- c(
  "productivity",
  "Work_effectively",
  "performance_decrease_under_thermal_and_Air",
  "Sensitivity",
  "performance_decrease_under_noise_and_light",
  "Combined_Effect_of_Air_thermal_noise_light"
)
dv_cols <- dv_cols[dv_cols %in% Names]
cat("DV columns found:", paste(dv_cols, collapse = ", "), "\n\n")

group_vars <- c(
  "Language", "Age", "Gender", "height", "Weight",
  "How_long_in_this_role_environment", "Typical_daily_work_schedule",
  "Does_your_work_involve_high_cognitive_load",
  "Actively_adjust_environment_during_IEQ_fluctuations",
  "More_sensitive_to_IEQ_changes_due_to_health_conditions",
  "How_quickly_notice_IEQ_parameter_change",
  "Typical_response_to_IEQ_discomfort",
  "Ever_requested_workplace_modifications",
  "Headache_sleepy_at_work_enough_sleep_due_to_light_air",
  "IEQ_training_receivedWilling_to_join_IEQ_programs",
  "Country", "profession"
)

# Ensure DVs are numeric
for (dv in dv_cols) {
  if (dv %in% names(Data)) {
    Data[[dv]] <- suppressWarnings(as.numeric(as.character(Data[[dv]])))
  }
}

overall_manova_df <- data.frame(
  Group_Var = character(),
  n_obs = integer(),
  n_groups = integer(),
  Pillai = numeric(),
  F_stat = numeric(),
  num_Df = numeric(),
  den_Df = numeric(),
  p_value = numeric(),
  Significant = character(),
  stringsAsFactors = FALSE
)

pairwise_all_df <- data.frame(
  Group_Var = character(),
  Comparison = character(),
  n_total = integer(),
  Pillai = numeric(),
  F_stat = numeric(),
  p_value = numeric(),
  Alpha_Adjusted = numeric(),
  Significant = character(),
  stringsAsFactors = FALSE
)

univariate_rows <- list()

pdf_file <- file.path(result_dir, "Manova_post_hoc_plots.pdf")
pdf(pdf_file, width = 10, height = 7)

# ============================================================
# 2. Main loop over grouping variables
# ============================================================
for (gv in group_vars) {
  if (!gv %in% names(Data)) {
    cat("Skipping missing grouping column:", gv, "\n")
    next
  }
  
  cat("\n####################################################################\n")
  cat("MANOVA for group variable:", gv, "\n")
  cat("####################################################################\n")
  
  sub_df <- Data[, c(gv, dv_cols), drop = FALSE]
  sub_df[[gv]] <- as.character(sub_df[[gv]])
  sub_df <- sub_df[!is.na(sub_df[[gv]]) & nzchar(trimws(sub_df[[gv]])), , drop = FALSE]
  sub_df[[gv]] <- as.factor(sub_df[[gv]])
  sub_df <- sub_df[stats::complete.cases(sub_df[, dv_cols, drop = FALSE]), , drop = FALSE]
  sub_df[[gv]] <- droplevels(sub_df[[gv]])
  
  groups <- levels(sub_df[[gv]])
  numbOfGroups <- length(groups)
  if (numbOfGroups < 2 || nrow(sub_df) <= length(dv_cols) + 1) {
    cat("Skipping", gv, ": insufficient groups or complete rows.\n")
    next
  }
  
  dv_mat  <- as.matrix(sub_df[, dv_cols, drop = FALSE])
  grp_fac <- sub_df[[gv]]
  
  m_fit <- tryCatch(stats::manova(dv_mat ~ grp_fac), error = function(e) e)
  if (inherits(m_fit, "error")) {
    cat("MANOVA error for", gv, ":", conditionMessage(m_fit), "\n")
    next
  }
  
  m_sum <- tryCatch(summary(m_fit, test = "Pillai"), error = function(e) e)
  if (inherits(m_sum, "error")) {
    cat("MANOVA summary error for", gv, ":", conditionMessage(m_sum), "\n")
    next
  }
  
  print(m_sum)
  aov_sum <- summary.aov(m_fit)
  print(aov_sum)
  
  overall_manova_df <- rbind(
    overall_manova_df,
    data.frame(
      Group_Var = gv,
      n_obs = nrow(sub_df),
      n_groups = numbOfGroups,
      Pillai = m_sum$stats[1, "Pillai"],
      F_stat = m_sum$stats[1, "approx F"],
      num_Df = m_sum$stats[1, "num Df"],
      den_Df = m_sum$stats[1, "den Df"],
      p_value = m_sum$stats[1, "Pr(>F)"],
      Significant = ifelse(!is.na(m_sum$stats[1, "Pr(>F)"]) &&
                             m_sum$stats[1, "Pr(>F)"] < 0.05, "Yes*", "No"),
      stringsAsFactors = FALSE
    )
  )
  
  for (resp_name in names(aov_sum)) {
    tbl <- aov_sum[[resp_name]]
    univariate_rows[[length(univariate_rows) + 1]] <- data.frame(
      Group_Var = gv,
      Response = sub("^ Response ", "", resp_name),
      Df_Group = tbl[1, "Df"],
      Df_Resid = tbl[2, "Df"],
      F_value = tbl[1, "F value"],
      p_value = tbl[1, "Pr(>F)"],
      Significant = ifelse(!is.na(tbl[1, "Pr(>F)"]) && tbl[1, "Pr(>F)"] < 0.05, "Yes*", "No"),
      stringsAsFactors = FALSE
    )
  }
  
  # Pairwise Bonferroni-corrected MANOVA comparisons
  n_comparisons  <- choose(numbOfGroups, 2)
  alpha_adjusted <- 0.05 / n_comparisons
  cat("\nPairwise comparisons:", n_comparisons, "| Bonferroni alpha:", alpha_adjusted, "\n")
  
  for (i in 1:(numbOfGroups - 1)) {
    for (j in (i + 1):numbOfGroups) {
      g1 <- groups[i]; g2 <- groups[j]
      pair_df  <- sub_df[sub_df[[gv]] %in% c(g1, g2), , drop = FALSE]
      pair_grp <- droplevels(pair_df[[gv]])
      pair_dv  <- as.matrix(pair_df[, dv_cols, drop = FALSE])
      
      if (nrow(pair_dv) <= ncol(pair_dv) || nlevels(pair_grp) < 2) next
      
      pw_sum <- tryCatch({
        pw_fit <- stats::manova(pair_dv ~ pair_grp)
        summary(pw_fit, test = "Pillai")
      }, error = function(e) NULL)
      
      if (is.null(pw_sum)) next
      
      pillai <- pw_sum$stats[1, "Pillai"]
      f_stat <- pw_sum$stats[1, "approx F"]
      p_val  <- pw_sum$stats[1, "Pr(>F)"]
      sig_lbl <- ifelse(!is.na(p_val) && p_val < alpha_adjusted, "Yes*", "No")
      
      pairwise_all_df <- rbind(
        pairwise_all_df,
        data.frame(
          Group_Var = gv,
          Comparison = paste(g1, "vs", g2),
          n_total = nrow(pair_dv),
          Pillai = pillai,
          F_stat = f_stat,
          p_value = p_val,
          Alpha_Adjusted = alpha_adjusted,
          Significant = sig_lbl,
          stringsAsFactors = FALSE
        )
      )
      
      cat(sprintf("  %s vs %s | Pillai=%.4f | F=%.4f | p=%s | Sig=%s\n",
                  g1, g2, pillai, f_stat, format(p_val, scientific = TRUE), sig_lbl))
    }
  }
  
  # --- Boxplot per grouping variable (ggplot) ------------------------------
  long_df <- reshape2::melt(sub_df, id.vars = gv, measure.vars = dv_cols,
                            variable.name = "Factor", value.name = "Score")
  p_box <- tryCatch(
    ggplot(long_df, aes(x = Factor, y = Score, fill = .data[[gv]])) +
      geom_boxplot(alpha = 0.75, outlier.size = 0.8) +
      theme_minimal(base_size = 10) +
      labs(
        title = paste("Factor Score Distributions by", gv),
        subtitle = sprintf("Overall MANOVA Pillai=%.3f, F=%.3f, p=%s",
                           m_sum$stats[1, "Pillai"], m_sum$stats[1, "approx F"],
                           formatC(m_sum$stats[1, "Pr(>F)"], format = "g", digits = 3)),
        x = "Factor", y = "Score", fill = gv
      ) +
      theme(axis.text.x = element_text(angle = 30, hjust = 1), legend.position = "bottom"),
    error = function(e) { cat("boxplot failed for", gv, ":", conditionMessage(e), "\n"); NULL }
  )
  if (!is.null(p_box)) {
    print(p_box)
    save_plot(p_box, sprintf("manova_boxplot_%s.png",
                             gsub("[^A-Za-z0-9]", "_", gv)),
              width = 11, height = 8)
  }
}

# ============================================================
# 3. Overall MANOVA summary plot (Pillai's Trace)
# ============================================================
if (nrow(overall_manova_df) > 0) {
  p_overall <- ggplot(overall_manova_df,
                      aes(x = reorder(Group_Var, Pillai), y = Pillai, fill = Significant)) +
    geom_col(alpha = 0.85) +
    geom_text(aes(label = sprintf("%.3f", Pillai)), hjust = -0.15, size = 3.2) +
    coord_flip() +
    scale_fill_manual(values = c("Yes*" = "#D95F02", "No" = "#7570B3")) +
    theme_minimal(base_size = 11) +
    labs(
      title = "Overall MANOVA Summary: Pillai's Trace by Grouping Variable",
      x = "Grouping Variable", y = "Pillai's Trace", fill = "p < 0.05"
    )
  print(p_overall)
  save_plot(p_overall, "manova_overall_pillai.png", width = 10, height = 8)
}

# ============================================================
# 4. Univariate ANOVA heatmap (response x grouping variable)
# ============================================================
univariate_df <- if (length(univariate_rows) > 0) do.call(rbind, univariate_rows) else data.frame()
if (nrow(univariate_df) > 0) {
  univariate_df$neglogp <- -log10(pmax(univariate_df$p_value, 1e-12))
  p_uni <- ggplot(univariate_df,
                  aes(x = Group_Var, y = Response, fill = neglogp)) +
    geom_tile(colour = "white") +
    geom_text(aes(label = ifelse(Significant == "Yes*",
                                 sprintf("%.2g", p_value), "")),
              size = 2.3) +
    scale_fill_viridis_c(option = "C", direction = -1, name = "-log10(p)") +
    labs(title = "Univariate ANOVA on each DV across grouping variables",
         subtitle = "cells labeled when raw p < .05", x = NULL, y = NULL) +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 7),
          axis.text.y = element_text(size = 7))
  print(p_uni)
  save_plot(p_uni, "manova_univariate_heatmap.png", width = 14, height = 9)
}

# ============================================================
# 5. Pairwise post-hoc significance heatmap
# ============================================================
if (nrow(pairwise_all_df) > 0) {
  pw <- pairwise_all_df
  pw$sig_flag <- pw$Significant == "Yes*"
  pw$neglogp  <- -log10(pmax(pw$p_value, 1e-12))
  p_pw <- ggplot(pw,
                 aes(x = Group_Var, y = Comparison, fill = neglogp)) +
    geom_tile(colour = "white") +
    geom_text(aes(label = ifelse(sig_flag, sprintf("%.2g", p_value), "")),
              size = 2.0) +
    scale_fill_viridis_c(option = "C", direction = -1, name = "-log10(p)") +
    labs(title = "Pairwise MANOVA post-hoc (Bonferroni alpha per grouping variable)",
         subtitle = "cells labeled when p < alpha_adjusted", x = NULL, y = NULL) +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 6),
          axis.text.y = element_text(size = 5))
  print(p_pw)
  save_plot(p_pw, "manova_pairwise_posthoc_heatmap.png",
            width = 14, height = max(6, min(30, 0.35 * nrow(pw))))
}

dev.off()

# ============================================================
# 6. Save tables
# ============================================================
write.csv(overall_manova_df,
          file.path(result_dir, "Manova_overall_results.csv"), row.names = FALSE)
write.csv(univariate_df,
          file.path(result_dir, "Manova_univariate_anova_results.csv"), row.names = FALSE)
write.csv(pairwise_all_df,
          file.path(result_dir, "Manova_pairwise_posthoc_results.csv"), row.names = FALSE)

cat("\n--- Overall MANOVA Summary ---\n")
print(overall_manova_df)

# ============================================================
# 7. Finish
# ============================================================
cat("\nSaved PDF :", pdf_file, "\n")
cat("Saved PNGs in:", plot_dir, "\n")
cat("Saved TXT :", txt_file, "\n")
cat("Saved CSVs in:", result_dir, "\n")
cat("Files written (Manova_*):\n")
print(list.files(result_dir, pattern = "^Manova", full.names = FALSE))

while (sink.number() > 0) sink()