library(ggplot2)

pairwise_com <- function(dataSet, numeric_var, group_var,
                         export_results = TRUE,
                         output_prefix = "pairwise_manova",
                         result_dir = "result") {

  if (!group_var %in% names(dataSet)) {
    stop(sprintf("Group variable '%s' not found in dataSet.", group_var))
  }

  # Allow numeric_var to be a character vector of column names, integer indices, or a data.frame
  if (is.data.frame(numeric_var)) {
    dv_cols <- colnames(numeric_var)
  } else {
    dv_cols <- numeric_var
  }

  if (is.character(dv_cols)) {
    missing_cols <- setdiff(dv_cols, names(dataSet))
    if (length(missing_cols) > 0) {
      stop(sprintf("Numeric variable(s) not found in dataSet: %s", paste(missing_cols, collapse = ", ")))
    }
  }

  # Clean NA group values
  grp_vals <- as.character(dataSet[[group_var]])
  valid_rows <- !is.na(grp_vals) & nzchar(trimws(grp_vals))
  df_clean <- dataSet[valid_rows, , drop = FALSE]
  df_clean[[group_var]] <- as.factor(df_clean[[group_var]])

  groups <- levels(droplevels(df_clean[[group_var]]))
  numbOfGroups <- length(groups)

  if (numbOfGroups < 2) {
    warning(sprintf("Group variable '%s' has fewer than 2 groups; cannot perform pairwise MANOVA.", group_var))
    return(data.frame())
  }

  # Correct Bonferroni count: choose(k, 2) = k * (k - 1) / 2
  n_comparisons <- choose(numbOfGroups, 2)
  alpha_adjusted <- 0.05 / n_comparisons

  cat("Number of groups:", numbOfGroups, "\n")
  cat("Number of pairwise comparisons:", n_comparisons, "\n")
  cat("Adjusted alpha level (Bonferroni):", alpha_adjusted, "\n\n")

  pairwise_results <- data.frame(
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

  for (i in 1:(numbOfGroups - 1)) {
    for (j in (i + 1):numbOfGroups) {
      g1 <- groups[i]
      g2 <- groups[j]

      subset_data <- df_clean[df_clean[[group_var]] %in% c(g1, g2), , drop = FALSE]
      dv_df <- as.data.frame(lapply(subset_data[, dv_cols, drop = FALSE], function(x) {
        suppressWarnings(as.numeric(as.character(x)))
      }))
      complete_idx <- stats::complete.cases(dv_df)
      subset_data <- subset_data[complete_idx, , drop = FALSE]
      dv_matrix <- as.matrix(dv_df[complete_idx, , drop = FALSE])
      grp_sub <- droplevels(subset_data[[group_var]])

      if (nrow(dv_matrix) <= ncol(dv_matrix) || nlevels(grp_sub) < 2) {
        cat("Skipping", g1, "vs", g2, "(insufficient observations or single group after NA removal)\n")
        next
      }

      fit_res <- tryCatch({
        pairwise_manova <- stats::manova(dv_matrix ~ grp_sub)
        summary(pairwise_manova, test = "Pillai")
      }, error = function(e) {
        cat("Skipping", g1, "vs", g2, "due to MANOVA error:", conditionMessage(e), "\n")
        NULL
      })

      if (is.null(fit_res)) next

      pillai <- fit_res$stats[1, "Pillai"]
      f_stat <- fit_res$stats[1, "approx F"]
      p_val <- fit_res$stats[1, "Pr(>F)"]
      sig_flag <- ifelse(!is.na(p_val) && p_val < alpha_adjusted, "Yes*", "No")

      pairwise_results <- rbind(
        pairwise_results,
        data.frame(
          Group_Var = group_var,
          Comparison = paste(g1, "vs", g2),
          n_total = nrow(dv_matrix),
          Pillai = pillai,
          F_stat = f_stat,
          p_value = p_val,
          Alpha_Adjusted = alpha_adjusted,
          Significant = sig_flag,
          stringsAsFactors = FALSE
        )
      )

      cat("========================================\n")
      cat("Comparison:", g1, "vs", g2, "(n =", nrow(dv_matrix), ")\n")
      cat("Pillai's Trace:", round(pillai, 4), "\n")
      cat("F-statistic:", round(f_stat, 4), "\n")
      cat("p-value:", format(p_val, scientific = TRUE), "\n")
      cat("Significant (alpha =", formatC(alpha_adjusted, format = "g", digits = 4), "):",
          ifelse(!is.na(p_val) && p_val < alpha_adjusted, "YES ***", "No"), "\n")
      cat("========================================\n\n")
    }
  }

  print(pairwise_results)

  if (export_results && nrow(pairwise_results) > 0) {
    if (!dir.exists(result_dir)) {
      dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)
    }

    safe_name <- gsub("[^A-Za-z0-9_]+", "_", paste0(output_prefix, "_", group_var))
    pdf_file <- file.path(result_dir, paste0(safe_name, ".pdf"))
    txt_file <- file.path(result_dir, paste0(safe_name, ".txt"))
    csv_file <- file.path(result_dir, paste0(safe_name, ".csv"))

    write.csv(pairwise_results, file = csv_file, row.names = FALSE)

    txt_lines <- c(
      sprintf("Pairwise MANOVA Summary for group_var: %s", group_var),
      sprintf("Comparisons: %d | Bonferroni alpha: %g", n_comparisons, alpha_adjusted),
      "",
      capture.output(print(pairwise_results))
    )
    writeLines(txt_lines, con = txt_file)

    p <- ggplot(pairwise_results, aes(x = reorder(Comparison, Pillai), y = Pillai, fill = Significant)) +
      geom_col(alpha = 0.85) +
      coord_flip() +
      scale_fill_manual(values = c("Yes*" = "#D95F02", "No" = "#7570B3")) +
      theme_minimal(base_size = 11) +
      labs(
        title = paste("Pairwise MANOVA (Pillai's Trace):", group_var),
        subtitle = sprintf("Bonferroni adjusted alpha = %s", formatC(alpha_adjusted, format = "g", digits = 4)),
        x = "Group Comparison",
        y = "Pillai's Trace",
        fill = "Significant"
      )
    ggsave(pdf_file, plot = p, width = 9, height = max(5, nrow(pairwise_results) * 0.4 + 2))
    print(p)
  }

  return(pairwise_results)
}
