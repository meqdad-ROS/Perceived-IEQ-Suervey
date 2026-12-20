# Hypotheses testing: One-Way ANOVA, Two-Way ANOVA, MANOVA, and TukeyHSD post-hoc
# Written by Meqdad Hasan

cat("\014")  # Clear console
while (dev.cur() > 1) dev.off()  # Close open plot devices
rm(list = ls()) # Clear environment variables

# Step 0: Load necessary libraries
library(ggplot2)
library(reshape2)
library(car)
library(multcomp)
source("SecondDataSet/SRC_R_CodeSecondDataSets/S_anova.r")

# Ensure result directory exists inside current folder
result_dir <- "result"
if (!dir.exists(result_dir)) {
  dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)
}

txt_file <- file.path(result_dir, "2_Hypothesis_testing_summary.txt")
sink(txt_file, split = TRUE)
on.exit(while (sink.number() > 0) sink(), add = TRUE)

cat("=== 2_Hypothesis_testing: ANOVA, MANOVA & Post-Hoc Tests ===\n")
cat("Run timestamp:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n\n")

# Step 1: Load data
myData <- read.csv("SecondDataSet/Result of analysis/Grouped_cfa_SECOND_factors_outout_data.csv", header = TRUE)
Data <- myData
Names <- colnames(myData)

cat_idx <- intersect(1:17, seq_len(ncol(Data)))
num_idx <- intersect(18:23, seq_len(ncol(Data)))

for (j in num_idx) {
  Data[[j]] <- suppressWarnings(as.numeric(as.character(Data[[j]])))
}
myData <- Data

pdf_file <- file.path(result_dir, "2_Hypothesis_testing_plots.pdf")
pdf(pdf_file, width = 10, height = 7)

# --- 1. One-Way ANOVA over all categorical x numeric pairs ---
cat("\n--- Output result of ONE-WAY ANOVA tests ---\n")
one_way_rows <- list()
l <- 1
for (i in cat_idx) {
  for (j in num_idx) {
    p_val <- One_way_Anova(
      myData[[i]], myData[[j]],
      var_name = Names[i], val_name = Names[j],
      export_results = FALSE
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
write.csv(one_way_df, file.path(result_dir, "2_Hypothesis_testing_one_way_anova.csv"), row.names = FALSE)

# --- 2. Two-Way ANOVA over all pairs of categorical variables x numeric ---
cat("\n--- Output result of TWO-WAY ANOVA tests ---\n")
two_way_rows <- list()
l <- 1
if (length(cat_idx) >= 2) {
  for (idx1 in 1:(length(cat_idx) - 1)) {
    for (idx2 in (idx1 + 1):length(cat_idx)) {
      i <- cat_idx[idx1]
      n <- cat_idx[idx2]
      for (j in num_idx) {
        p_vec <- two_way_anova(
          Data[[i]], Data[[n]], Data[[j]],
          var1_name = Names[i], var2_name = Names[n], val_name = Names[j],
          export_results = FALSE
        )
        p_v1 <- if ("Variable" %in% names(p_vec)) unname(p_vec["Variable"]) else NA_real_
        p_v2 <- if ("group" %in% names(p_vec)) unname(p_vec["group"]) else NA_real_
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
write.csv(two_way_df, file.path(result_dir, "2_Hypothesis_testing_two_way_anova.csv"), row.names = FALSE)

# Example boxplot: Sensitivity by Gender
if (all(c("Gender", "Sensitivity") %in% Names)) {
  boxplot(Sensitivity ~ Gender, data = myData,
          main = "Boxplot of Sensitivity by Gender",
          xlab = "Gender",
          ylab = "Sensitivity",
          col = c("lightblue", "lightgreen", "lightpink"),
          border = "darkblue")
}

# --- 3. MANOVA across all 17 grouping variables ---
cat("\n--- MANOVA Results ---\n")
dv_cols <- c(
  "productivity",
  "Work_effectively",
  "performance_decrease_under_thermal_and_Air",
  "Sensitivity",
  "performance_decrease_under_noise_and_light",
  "Combined_Effect_of_Air_thermal_noise_light"
)
dv_cols <- dv_cols[dv_cols %in% Names]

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

  # Post-hoc TukeyHSD on Productivity for Language (fixes undefined posthoc_glht/posthoc_productivity)
  if (gv == "Language" && "productivity" %in% dv_cols) {
    aov_prod <- stats::aov(productivity ~ grp_fac, data = data.frame(productivity = sub_df$productivity, grp_fac = grp_fac))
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
    significant_0.05 = ifelse(!is.na(m_sum$stats[1, "Pr(>F)"]) && m_sum$stats[1, "Pr(>F)"] < 0.05, "Yes*", "No"),
    stringsAsFactors = FALSE
  )
}
manova_df <- if (length(manova_rows) > 0) do.call(rbind, manova_rows) else data.frame()
write.csv(manova_df, file.path(result_dir, "2_Hypothesis_testing_manova.csv"), row.names = FALSE)

# --- 4. Targeted Post-Hoc TukeyHSD Tests (fixes key mismatches) ---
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
old_mar <- par("mar")
for (k in seq_along(targeted_tests)) {
  dv <- targeted_tests[[k]][1]
  gv <- targeted_tests[[k]][2]
  if (!all(c(dv, gv) %in% Names)) next

  sub_df <- Data[, c(dv, gv), drop = FALSE]
  sub_df[[gv]] <- as.character(sub_df[[gv]])
  sub_df <- sub_df[!is.na(sub_df[[dv]]) & !is.na(sub_df[[gv]]) & nzchar(trimws(sub_df[[gv]])), , drop = FALSE]
  sub_df[[gv]] <- droplevels(as.factor(sub_df[[gv]]))
  if (nlevels(sub_df[[gv]]) < 2) next

  form <- stats::reformulate(gv, response = dv)
  lm_fit <- stats::lm(form, data = sub_df)
  cat(sprintf("\n[%d] %s ~ %s\n", k, dv, gv))
  print(car::Anova(lm_fit))

  tk <- stats::TukeyHSD(stats::aov(lm_fit))
  tk_mat <- tk[[gv]]
  sig_mask <- !is.na(tk_mat[, "p adj"]) & tk_mat[, "p adj"] < 0.05
  sig_mat <- tk_mat[sig_mask, , drop = FALSE]
  cat("Significant TukeyHSD pairs (p adj < 0.05):\n")
  print(sig_mat)

  tk_df <- as.data.frame(tk_mat)
  tk_df$comparison <- rownames(tk_mat)
  tk_df$response <- dv
  tk_df$group_var <- gv
  tk_df$significant_0.05 <- ifelse(sig_mask, "Yes*", "No")
  rownames(tk_df) <- NULL
  tukey_rows[[length(tukey_rows) + 1]] <- tk_df

  par(mar = c(5, 14, 4, 3))
  plot(tk, las = 1)
  title(sub = paste(dv, "~", gv))
}
par(mar = old_mar)

tukey_all_df <- if (length(tukey_rows) > 0) do.call(rbind, tukey_rows) else data.frame()
write.csv(tukey_all_df, file.path(result_dir, "2_Hypothesis_testing_tukey_posthoc.csv"), row.names = FALSE)

dev.off()

cat("\nSaved PDF:", pdf_file, "\n")
cat("Saved TXT:", txt_file, "\n")
cat("Saved CSVs in:", result_dir, "\n")
while (sink.number() > 0) sink()
