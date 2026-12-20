# ============================================================
# S_06 Hypothesis Testing: ANOVA, MANOVA & Post-Hoc Tests
# ============================================================
cat("\014")
while (dev.cur() > 1) dev.off()
rm(list = ls())
gc()

library(ggplot2)
library(reshape2)
library(car)
library(multcomp)
library(patchwork)

# --- Source helper (flexible location) --------------------------------------
helper_candidates <- c(
  "SecondDataSet/SRC_R_CodeSecondDataSets/S_anova.r",
  "S_anova.r",
  file.path(path.expand(
    "/home/meqdad/Dropbox/Code packages/Research result-Sreejt-Meqdad/Analysis/analysis with sreajeth/SecondDataSet/result"
  ), "S_anova.r")
)
helper_found <- helper_candidates[file.exists(helper_candidates)][1]
if (!is.na(helper_found)) {
  source(helper_found)
  cat("Sourced helper:", helper_found, "\n")
} else {
  stop("S_anova.r not found; cannot run ANOVA helpers.")
}

# --- Output directory (as requested) ----------------------------------------
result_dir <- path.expand(
  "/home/meqdad/Dropbox/Code packages/Research result-Sreejt-Meqdad/Analysis/analysis with sreajeth/SecondDataSet/result"
)
if (!dir.exists(result_dir)) dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)
if (!dir.exists(result_dir)) stop("Could not create output directory: ", result_dir)

plot_dir <- file.path(result_dir, "plots_S06")
if (!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

txt_file <- file.path(result_dir, "S_06_Hypothesis_testing_summary.txt")
sink(txt_file, split = TRUE)
on.exit(while (sink.number() > 0) sink(), add = TRUE)

cat("=== S_06 Hypothesis Testing: ANOVA, MANOVA & Post-Hoc Tests ===\n")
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
                   header = TRUE)
Data <- myData
Names <- colnames(myData)
cat("Raw data:", nrow(Data), "rows x", ncol(Data), "cols\n")

cat_idx <- intersect(1:17, seq_len(ncol(Data)))
num_idx <- intersect(18:23, seq_len(ncol(Data)))
cat("Categorical column indices:", paste(cat_idx, collapse = ", "), "\n")
cat("Numeric column indices    :", paste(num_idx, collapse = ", "), "\n\n")

for (j in num_idx) {
  Data[[j]] <- suppressWarnings(as.numeric(as.character(Data[[j]])))
}
myData <- Data

# ============================================================
# 2. One-Way ANOVA over all categorical × numeric pairs
# ============================================================
cat("--- ONE-WAY ANOVA results ---\n")
one_way_rows <- list()
l <- 1
for (i in cat_idx) {
  for (j in num_idx) {
    p_val <- tryCatch(
      One_way_Anova(myData[[i]], myData[[j]],
                    var_name = Names[i], val_name = Names[j],
                    export_results = FALSE),
      error = function(e) NA_real_
    )
    cat(sprintf("[%d] One-Way ANOVA: %s ~ %s | p = %s\n",
                l, Names[j], Names[i], formatC(p_val, format = "g", digits = 5)))
    one_way_rows[[length(one_way_rows) + 1]] <- data.frame(
      test_id = l,
      group_var = Names[i],
      numeric_var = Names[j],
      p_value = p_val,
      significant_0.05 = ifelse(!is.na(p_val) && p_val < 0.05, "Yes*", "No"),
      stringsAsFactors = FALSE
    )
    l <- l + 1
  }
}
one_way_df <- if (length(one_way_rows) > 0) do.call(rbind, one_way_rows) else data.frame()
write.csv(one_way_df, file.path(result_dir, "S_06_one_way_anova.csv"), row.names = FALSE)

# ============================================================
# 3. Two-Way ANOVA over all categorical pairs × numeric
# ============================================================
cat("\n--- TWO-WAY ANOVA results ---\n")
two_way_rows <- list()
l <- 1
if (length(cat_idx) >= 2) {
  for (idx1 in 1:(length(cat_idx) - 1)) {
    for (idx2 in (idx1 + 1):length(cat_idx)) {
      i <- cat_idx[idx1]
      n <- cat_idx[idx2]
      for (j in num_idx) {
        p_vec <- tryCatch(
          two_way_anova(Data[[i]], Data[[n]], Data[[j]],
                        var1_name = Names[i], var2_name = Names[n], val_name = Names[j],
                        export_results = FALSE),
          error = function(e) c(Variable = NA_real_, group = NA_real_,
                                "Variable:group" = NA_real_)
        )
        p_v1  <- if ("Variable" %in% names(p_vec)) unname(p_vec["Variable"]) else NA_real_
        p_v2  <- if ("group" %in% names(p_vec)) unname(p_vec["group"]) else NA_real_
        p_int <- if ("Variable:group" %in% names(p_vec)) unname(p_vec["Variable:group"]) else NA_real_
        cat(sprintf("[%d] Two-Way ANOVA: %s ~ %s * %s | p_var1=%s, p_var2=%s, p_int=%s\n",
                    l, Names[j], Names[i], Names[n],
                    formatC(p_v1, format = "g", digits = 4),
                    formatC(p_v2, format = "g", digits = 4),
                    formatC(p_int, format = "g", digits = 4)))
        two_way_rows[[length(two_way_rows) + 1]] <- data.frame(
          test_id = l,
          var1 = Names[i],
          var2 = Names[n],
          numeric_var = Names[j],
          p_var1 = p_v1,
          p_var2 = p_v2,
          p_interaction = p_int,
          sig_interaction = ifelse(!is.na(p_int) && p_int < 0.05, "Yes*", "No"),
          stringsAsFactors = FALSE
        )
        l <- l + 1
      }
    }
  }
}
two_way_df <- if (length(two_way_rows) > 0) do.call(rbind, two_way_rows) else data.frame()
write.csv(two_way_df, file.path(result_dir, "S_06_two_way_anova.csv"), row.names = FALSE)

# ============================================================
# 4. MANOVA across all grouping variables
# ============================================================
cat("\n--- MANOVA results ---\n")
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

manova_rows <- list()
for (i in cat_idx) {
  gv <- Names[i]
  sub_df <- Data[, c(gv, dv_cols), drop = FALSE]
  sub_df[[gv]] <- as.character(sub_df[[gv]])
  sub_df <- sub_df[!is.na(sub_df[[gv]]) & nzchar(trimws(sub_df[[gv]])), , drop = FALSE]
  sub_df[[gv]] <- droplevels(as.factor(sub_df[[gv]]))
  sub_df <- sub_df[stats::complete.cases(sub_df[, dv_cols, drop = FALSE]), , drop = FALSE]
  sub_df[[gv]] <- droplevels(sub_df[[gv]])
  
  if (nlevels(sub_df[[gv]]) < 2 || nrow(sub_df) <= length(dv_cols) + 1) next
  
  dv_mat <- as.matrix(sub_df[, dv_cols, drop = FALSE])
  grp_fac <- sub_df[[gv]]
  
  m_fit <- tryCatch(stats::manova(dv_mat ~ grp_fac), error = function(e) NULL)
  if (is.null(m_fit)) next
  m_sum <- tryCatch(summary(m_fit, test = "Pillai"), error = function(e) NULL)
  if (is.null(m_sum)) next
  
  cat(sprintf("\nMANOVA for %s:\n", gv))
  print(m_sum)
  print(summary.aov(m_fit))
  
  if (gv == "Language" && "productivity" %in% dv_cols) {
    aov_prod <- stats::aov(productivity ~ grp_fac,
                           data = data.frame(productivity = sub_df$productivity, grp_fac = grp_fac))
    cat("\nPost-hoc TukeyHSD for Productivity ~ Language:\n")
    print(stats::TukeyHSD(aov_prod))
  }
  
  manova_rows[[length(manova_rows) + 1]] <- data.frame(
    group_var = gv,
    n_obs = nrow(sub_df),
    n_groups = nlevels(grp_fac),
    Pillai = m_sum$stats[1, "Pillai"],
    approx_F = m_sum$stats[1, "approx F"],
    num_Df = m_sum$stats[1, "num Df"],
    den_Df = m_sum$stats[1, "den Df"],
    p_value = m_sum$stats[1, "Pr(>F)"],
    significant_0.05 = ifelse(!is.na(m_sum$stats[1, "Pr(>F)"]) &&
                                m_sum$stats[1, "Pr(>F)"] < 0.05, "Yes*", "No"),
    stringsAsFactors = FALSE
  )
}
manova_df <- if (length(manova_rows) > 0) do.call(rbind, manova_rows) else data.frame()
write.csv(manova_df, file.path(result_dir, "S_06_manova.csv"), row.names = FALSE)

# ============================================================
# 5. Targeted ANOVA + TukeyHSD post-hoc
# ============================================================
cat("\n--- Targeted ANOVA & TukeyHSD Post-Hoc Tests ---\n")
targeted_tests <- list(
  c("performance_decrease_under_thermal_and_Air", "Language"),
  c("Work_effectively", "Age"),
  c("Work_effectively", "How_long_in_this_role_environment"),
  c("performance_decrease_under_thermal_and_Air", "Actively_adjust_environment_during_IEQ_fluctuations"),
  c("performance_decrease_under_noise_and_light", "Actively_adjust_environment_during_IEQ_fluctuations"),
  c("productivity", "More_sensitive_to_IEQ_changes_due_to_health_conditions"),
  c("performance_decrease_under_thermal_and_Air", "More_sensitive_to_IEQ_changes_due_to_health_conditions"),
  c("Sensitivity", "More_sensitive_to_IEQ_changes_due_to_health_conditions"),
  c("performance_decrease_under_noise_and_light", "More_sensitive_to_IEQ_changes_due_to_health_conditions"),
  c("Combined_Effect_of_Air_thermal_noise_light", "More_sensitive_to_IEQ_changes_due_to_health_conditions"),
  c("productivity", "How_quickly_notice_IEQ_parameter_change"),
  c("performance_decrease_under_thermal_and_Air", "How_quickly_notice_IEQ_parameter_change"),
  c("performance_decrease_under_noise_and_light", "How_quickly_notice_IEQ_parameter_change"),
  c("Combined_Effect_of_Air_thermal_noise_light", "How_quickly_notice_IEQ_parameter_change"),
  c("productivity", "Typical_response_to_IEQ_discomfort"),
  c("productivity", "Ever_requested_workplace_modifications"),
  c("performance_decrease_under_thermal_and_Air", "Ever_requested_workplace_modifications"),
  c("performance_decrease_under_noise_and_light", "Ever_requested_workplace_modifications"),
  c("Combined_Effect_of_Air_thermal_noise_light", "Ever_requested_workplace_modifications"),
  c("Work_effectively", "Headache_sleepy_at_work_enough_sleep_due_to_light_air"),
  c("performance_decrease_under_noise_and_light", "Headache_sleepy_at_work_enough_sleep_due_to_light_air"),
  c("Combined_Effect_of_Air_thermal_noise_light", "Headache_sleepy_at_work_enough_sleep_due_to_light_air")
)

tukey_rows <- list()
for (k in seq_along(targeted_tests)) {
  dv <- targeted_tests[[k]][1]
  gv <- targeted_tests[[k]][2]
  if (!all(c(dv, gv) %in% Names)) next
  
  sub_df <- Data[, c(dv, gv), drop = FALSE]
  sub_df[[gv]] <- as.character(sub_df[[gv]])
  sub_df <- sub_df[!is.na(sub_df[[dv]]) & !is.na(sub_df[[gv]]) &
                     nzchar(trimws(sub_df[[gv]])), , drop = FALSE]
  sub_df[[gv]] <- droplevels(as.factor(sub_df[[gv]]))
  if (nlevels(sub_df[[gv]]) < 2) next
  
  form <- stats::reformulate(gv, response = dv)
  lm_fit <- stats::lm(form, data = sub_df)
  cat(sprintf("\n[%d] %s ~ %s\n", k, dv, gv))
  print(car::Anova(lm_fit))
  
  tk <- stats::TukeyHSD(stats::aov(lm_fit))
  print(tk)
  
  tk_mat <- tk[[gv]]
  sig_mask <- !is.na(tk_mat[, "p adj"]) & tk_mat[, "p adj"] < 0.05
  cat("Significant TukeyHSD pairs (p adj < 0.05):\n")
  print(tk_mat[sig_mask, , drop = FALSE])
  
  tk_df <- as.data.frame(tk_mat)
  tk_df$comparison <- rownames(tk_mat)
  tk_df$response <- dv
  tk_df$group_var <- gv
  tk_df$significant_0.05 <- ifelse(sig_mask, "Yes*", "No")
  rownames(tk_df) <- NULL
  tukey_rows[[length(tukey_rows) + 1]] <- tk_df
}
tukey_all_df <- if (length(tukey_rows) > 0) do.call(rbind, tukey_rows) else data.frame()
write.csv(tukey_all_df, file.path(result_dir, "S_06_tukey_posthoc.csv"), row.names = FALSE)

# ============================================================
# 6. VISUALIZATION
# ============================================================
cat("\n=== Generating visualizations ===\n")

pdf_file <- file.path(result_dir, "S_06_Hypothesis_testing_plots.pdf")
pdf(pdf_file, width = 10, height = 7)

# --- 6a. One-Way ANOVA p-value heatmap -------------------------------------
if (nrow(one_way_df) > 0) {
  p_ow_heat <- ggplot(one_way_df,
                      aes(x = numeric_var, y = group_var, fill = p_value)) +
    geom_tile() +
    geom_text(aes(label = ifelse(!is.na(p_value) & p_value < 0.05,
                                 sprintf("%.3g", p_value), "")),
              size = 2.5, color = "white") +
    scale_fill_gradient(low = "red", high = "steelblue",
                        limits = c(0, 1), na.value = "gray80") +
    labs(title = "One-Way ANOVA p-value heatmap (significant cells labeled)",
         x = "Numeric Variable", y = "Grouping Variable", fill = "p") +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 7),
          axis.text.y = element_text(size = 7))
  save_plot(p_ow_heat, "S06_oneway_heatmap.png", width = 12, height = 10)
  print(p_ow_heat)
  
  # Bar chart of significant counts per group_var
  sig_counts <- as.data.frame(table(one_way_df$group_var[one_way_df$significant_0.05 == "Yes*"]))
  if (nrow(sig_counts) > 0) {
    colnames(sig_counts) <- c("group_var", "n_significant")
    p_ow_sig <- ggplot(sig_counts,
                       aes(x = reorder(group_var, n_significant), y = n_significant)) +
      geom_col(fill = "steelblue") +
      geom_text(aes(label = n_significant), hjust = -0.15) +
      coord_flip() +
      labs(title = "One-Way ANOVA — Significant Results per Grouping Variable",
           x = NULL, y = "# significant (p < 0.05)") +
      theme_minimal()
    save_plot(p_ow_sig, "S06_oneway_significant_counts.png", width = 10, height = 6)
    print(p_ow_sig)
  }
}

# --- 6b. Two-Way ANOVA interaction p-value heatmap --------------------------
if (nrow(two_way_df) > 0) {
  tw <- two_way_df
  tw$pair <- paste(tw$var1, "x", tw$var2, sep = " × ")
  p_tw_heat <- ggplot(tw,
                      aes(x = numeric_var, y = pair, fill = p_interaction)) +
    geom_tile() +
    geom_text(aes(label = ifelse(!is.na(p_interaction) & p_interaction < 0.05,
                                 sprintf("%.3g", p_interaction), "")),
              size = 2.2, color = "white") +
    scale_fill_gradient(low = "red", high = "steelblue",
                        limits = c(0, 1), na.value = "gray80") +
    labs(title = "Two-Way ANOVA interaction p-value heatmap",
         x = "Numeric Variable", y = "Categorical Pair", fill = "p (int)") +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 6),
          axis.text.y = element_text(size = 5))
  save_plot(p_tw_heat, "S06_twoway_interaction_heatmap.png", width = 14, height = 14)
  print(p_tw_heat)
}

# --- 6c. MANOVA summary bar --------------------------------------------------
if (nrow(manova_df) > 0) {
  p_manova <- ggplot(manova_df,
                     aes(x = reorder(group_var, Pillai), y = Pillai,
                         fill = significant_0.05 == "Yes*")) +
    geom_col() +
    geom_text(aes(label = sprintf("P=%.3f\np=%.3g", Pillai, p_value)),
              hjust = -0.1, size = 2.8) +
    coord_flip() +
    scale_fill_manual(values = c("FALSE" = "steelblue", "TRUE" = "tomato"),
                      name = "Significant (p<.05)") +
    labs(title = "MANOVA Pillai's Trace per Grouping Variable",
         x = NULL, y = "Pillai's Trace") +
    theme_minimal()
  save_plot(p_manova, "S06_manova_pillai.png", width = 10, height = 8)
  print(p_manova)
}

# --- 6d. TukeyHSD significant pairs bar -------------------------------------
if (nrow(tukey_all_df) > 0 && "p adj" %in% colnames(tukey_all_df)) {
  tk_sig <- tukey_all_df[tukey_all_df$significant_0.05 == "Yes*", , drop = FALSE]
  if (nrow(tk_sig) > 0) {
    tk_sig$label <- paste0(tk_sig$response, " | ", tk_sig$group_var,
                           "\n", tk_sig$comparison)
    tk_sig$neglogp <- -log10(pmax(tk_sig$`p adj`, 1e-300))
    p_tk_sig <- ggplot(tk_sig,
                       aes(x = reorder(label, neglogp), y = neglogp,
                           fill = response)) +
      geom_col(show.legend = FALSE) +
      geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "red") +
      geom_text(aes(label = sprintf("%.2g", `p adj`)),
                hjust = -0.1, size = 2.6) +
      coord_flip() +
      labs(title = "TukeyHSD — Significant Pairwise Comparisons",
           x = NULL, y = "-log10(p adj)") +
      theme_minimal() +
      theme(axis.text.y = element_text(size = 6))
    save_plot(p_tk_sig, "S06_tukey_significant_pairs.png",
              width = 12, height = max(6, min(30, 0.35 * nrow(tk_sig))))
    print(p_tk_sig)
  }
}

# --- 6e. Example boxplot (kept from original) --------------------------------
if (all(c("Gender", "Sensitivity") %in% Names)) {
  bp <- ggplot(myData, aes(x = Gender, y = Sensitivity, fill = Gender)) +
    geom_boxplot(alpha = 0.8) +
    geom_jitter(width = 0.15, alpha = 0.4, size = 1) +
    labs(title = "Boxplot of Sensitivity by Gender",
         x = "Gender", y = "Sensitivity") +
    theme_minimal() +
    theme(legend.position = "none")
  save_plot(bp, "S06_example_sensitivity_by_gender.png", width = 8, height = 6)
  print(bp)
}

# --- 6f. Native Tukey plot pages into PDF (kept, but guarded) ----------------
old_mar <- par("mar")
for (k in seq_along(targeted_tests)) {
  dv <- targeted_tests[[k]][1]
  gv <- targeted_tests[[k]][2]
  if (!all(c(dv, gv) %in% Names)) next
  
  sub_df <- Data[, c(dv, gv), drop = FALSE]
  sub_df[[gv]] <- as.character(sub_df[[gv]])
  sub_df <- sub_df[!is.na(sub_df[[dv]]) & !is.na(sub_df[[gv]]) &
                     nzchar(trimws(sub_df[[gv]])), , drop = FALSE]
  sub_df[[gv]] <- droplevels(as.factor(sub_df[[gv]]))
  if (nlevels(sub_df[[gv]]) < 2) next
  
  ok <- tryCatch({
    form <- stats::reformulate(gv, response = dv)
    tk <- stats::TukeyHSD(stats::aov(stats::lm(form, data = sub_df)))
    par(mar = c(5, 14, 4, 3))
    plot(tk, las = 1)
    title(sub = paste(dv, "~", gv))
    par(mar = old_mar)
    TRUE
  }, error = function(e) {
    par(mar = old_mar)
    cat("Tukey plot failed for", dv, "~", gv, ":", conditionMessage(e), "\n")
    FALSE
  })
}

dev.off()

# ============================================================
# 7. Finish
# ============================================================
cat("\nSaved PDF :", pdf_file, "\n")
cat("Saved PNGs in:", plot_dir, "\n")
cat("Saved TXT :", txt_file, "\n")
cat("Saved CSVs in:", result_dir, "\n")
cat("Files written (S_06 + plots):\n")
print(list.files(result_dir, pattern = "^S_06", full.names = FALSE))

while (sink.number() > 0) sink()