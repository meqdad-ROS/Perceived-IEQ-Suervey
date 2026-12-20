library(ggplot2)
library(reshape2)

One_way_Anova <- function(variable, value,
                          var_name = "Variable",
                          val_name = "Value",
                          export_results = TRUE,
                          output_prefix = "S_one_way_anova",
                          result_dir = "result") {
  new.df <- data.frame(
    Variable = as.factor(variable),
    value = suppressWarnings(as.numeric(as.character(value)))
  )
  new.df <- stats::na.omit(new.df)

  if (nrow(new.df) < 2 || nlevels(droplevels(new.df$Variable)) < 2) {
    warning("Insufficient data or fewer than 2 groups for One-Way ANOVA.")
    return(NA_real_)
  }
  new.df$Variable <- droplevels(new.df$Variable)

  one_way_anova <- stats::aov(value ~ Variable, data = new.df)
  anova_results <- summary(one_way_anova)
  p_value_one_way <- anova_results[[1]][["Pr(>F)"]][1]

  print(anova_results)
  if (!is.na(p_value_one_way) && p_value_one_way < 0.05) {
    cat("One-Way ANOVA: Significant differences exist between groups (p =", p_value_one_way, ")\n")
  } else {
    cat("One-Way ANOVA: No significant differences between groups (p =", p_value_one_way, ")\n")
  }

  p <- ggplot(new.df, aes(x = Variable, y = value, fill = Variable)) +
    geom_boxplot(alpha = 0.7, show.legend = FALSE) +
    geom_jitter(width = 0.15, alpha = 0.4, size = 1.5, show.legend = FALSE) +
    theme_minimal(base_size = 12) +
    labs(
      title = paste("One-Way ANOVA:", val_name, "by", var_name),
      subtitle = sprintf("p-value = %s", formatC(p_value_one_way, format = "g", digits = 4)),
      x = var_name,
      y = val_name
    ) +
    theme(axis.text.x = element_text(angle = 30, hjust = 1))

  if (export_results) {
    if (!dir.exists(result_dir)) {
      dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)
    }
    pdf_file <- file.path(result_dir, paste0(output_prefix, ".pdf"))
    txt_file <- file.path(result_dir, paste0(output_prefix, ".txt"))
    csv_file <- file.path(result_dir, paste0(output_prefix, ".csv"))

    ggsave(pdf_file, plot = p, width = 8, height = 6)
    anova_df <- as.data.frame(anova_results[[1]])
    anova_df <- cbind(Term = trimws(rownames(anova_df)), anova_df)
    rownames(anova_df) <- NULL
    write.csv(anova_df, file = csv_file, row.names = FALSE)

    txt_lines <- c(
      sprintf("One-Way ANOVA: %s ~ %s", val_name, var_name),
      capture.output(print(anova_results)),
      sprintf("p-value = %s", formatC(p_value_one_way, format = "g", digits = 6))
    )
    writeLines(txt_lines, con = txt_file)
  }

  print(p)
  return(p_value_one_way)
}

###############################################################################
two_way_anova <- function(variable1, variable2, value,
                          var1_name = "Variable1",
                          var2_name = "Variable2",
                          val_name = "Value",
                          export_results = TRUE,
                          output_prefix = "S_two_way_anova",
                          result_dir = "result") {
  new.df <- data.frame(
    Variable = as.factor(variable1),
    group = as.factor(variable2),
    value = suppressWarnings(as.numeric(as.character(value)))
  )
  new.df <- stats::na.omit(new.df)

  if (nrow(new.df) < 3 ||
      nlevels(droplevels(new.df$Variable)) < 2 ||
      nlevels(droplevels(new.df$group)) < 2) {
    warning("Insufficient data or fewer than 2 levels in a factor for Two-Way ANOVA.")
    return(c(Variable = NA_real_, group = NA_real_, interaction = NA_real_, Residuals = NA_real_))
  }
  new.df$Variable <- droplevels(new.df$Variable)
  new.df$group <- droplevels(new.df$group)

  two_way_fit <- stats::aov(value ~ Variable * group, data = new.df)
  anova_results_two_way <- summary(two_way_fit)
  print(anova_results_two_way)

  anova_tbl <- anova_results_two_way[[1]]
  row_names <- trimws(rownames(anova_tbl))
  p_vals <- anova_tbl[["Pr(>F)"]]
  names(p_vals) <- row_names

  # Extract by term name (fixes swapped index bug)
  p_value_variable <- if ("Variable" %in% row_names) p_vals["Variable"] else NA_real_
  p_value_group <- if ("group" %in% row_names) p_vals["group"] else NA_real_
  p_value_interaction <- if ("Variable:group" %in% row_names) p_vals["Variable:group"] else NA_real_

  if (!is.na(p_value_variable) && p_value_variable < 0.05) {
    cat("Two-Way ANOVA: Significant differences exist between", var1_name, "(p =", p_value_variable, ")\n")
  } else {
    cat("Two-Way ANOVA: No significant differences between", var1_name, "(p =", p_value_variable, ")\n")
  }

  if (!is.na(p_value_group) && p_value_group < 0.05) {
    cat("Two-Way ANOVA: Significant differences exist between", var2_name, "(p =", p_value_group, ")\n")
  } else {
    cat("Two-Way ANOVA: No significant differences between", var2_name, "(p =", p_value_group, ")\n")
  }

  if (!is.na(p_value_interaction) && p_value_interaction < 0.05) {
    cat("Two-Way ANOVA: Significant interaction between", var1_name, "and", var2_name, "(p =", p_value_interaction, ")\n")
  } else {
    cat("Two-Way ANOVA: No significant interaction between", var1_name, "and", var2_name, "(p =", p_value_interaction, ")\n")
  }

  p <- ggplot(new.df, aes(x = Variable, y = value, color = group, group = group)) +
    stat_summary(fun = mean, geom = "point", size = 3) +
    stat_summary(fun = mean, geom = "line", linewidth = 0.8) +
    stat_summary(fun.data = mean_se, geom = "errorbar", width = 0.15) +
    theme_minimal(base_size = 12) +
    labs(
      title = paste("Two-Way ANOVA Interaction:", val_name),
      subtitle = sprintf("%s p=%s | %s p=%s | Interaction p=%s",
                         var1_name, formatC(p_value_variable, format = "g", digits = 3),
                         var2_name, formatC(p_value_group, format = "g", digits = 3),
                         formatC(p_value_interaction, format = "g", digits = 3)),
      x = var1_name,
      y = paste("Mean", val_name),
      color = var2_name
    ) +
    theme(axis.text.x = element_text(angle = 30, hjust = 1))

  if (export_results) {
    if (!dir.exists(result_dir)) {
      dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)
    }
    pdf_file <- file.path(result_dir, paste0(output_prefix, ".pdf"))
    txt_file <- file.path(result_dir, paste0(output_prefix, ".txt"))
    csv_file <- file.path(result_dir, paste0(output_prefix, ".csv"))

    ggsave(pdf_file, plot = p, width = 9, height = 6)
    anova_df <- as.data.frame(anova_tbl)
    anova_df <- cbind(Term = row_names, anova_df)
    rownames(anova_df) <- NULL
    write.csv(anova_df, file = csv_file, row.names = FALSE)

    txt_lines <- c(
      sprintf("Two-Way ANOVA: %s ~ %s * %s", val_name, var1_name, var2_name),
      capture.output(print(anova_results_two_way))
    )
    writeLines(txt_lines, con = txt_file)
  }

  print(p)
  return(p_vals)
}
