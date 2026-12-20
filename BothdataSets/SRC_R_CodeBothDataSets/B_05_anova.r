library(ggplot2)
library(reshape2)

One_way_Anova <- function(variable, value, plot = TRUE, export = TRUE,
                          output_dir = file.path("result", "B_05_anova"), label = NULL) {
  new.df <- na.omit(data.frame(
    Variable = as.factor(variable),
    value = suppressWarnings(as.numeric(value))
  ))
  if (nrow(new.df) < 3 || nlevels(droplevels(new.df$Variable)) < 2) {
    warning("One_way_Anova requires at least 2 non-empty groups and >= 3 complete observations.")
    return(NA_real_)
  }
  new.df$Variable <- droplevels(new.df$Variable)

  one_way_anova <- aov(value ~ Variable, data = new.df)
  anova_results <- summary(one_way_anova)
  anova_table <- as.data.frame(anova_results[[1]])
  anova_table <- cbind(Term = trimws(rownames(anova_table)), anova_table)
  rownames(anova_table) <- NULL

  p_value_one_way <- anova_results[[1]][["Pr(>F)"]][1]
  tag <- if (!is.null(label) && nzchar(label)) gsub("[^A-Za-z0-9_-]", "_", label) else "one_way_anova"

  report_lines <- capture.output({
    cat("=== One-Way ANOVA:", tag, "===\n")
    print(anova_results)
    if (!is.na(p_value_one_way) && p_value_one_way < 0.05) {
      cat("One-Way ANOVA: Significant differences exist between groups (p =", p_value_one_way, ")\n")
    } else if (!is.na(p_value_one_way)) {
      cat("One-Way ANOVA: No significant differences between groups (p =", p_value_one_way, ")\n")
    } else {
      cat("One-Way ANOVA: p-value could not be computed (NA)\n")
    }
  })
  cat(paste(report_lines, collapse = "\n"), "\n")

  p <- ggplot(new.df, aes(x = Variable, y = value, fill = Variable)) +
    geom_boxplot(alpha = 0.65) +
    theme_minimal() +
    theme(legend.position = "none", axis.text.x = element_text(angle = 35, hjust = 1)) +
    labs(
      title = paste("One-Way ANOVA:", tag),
      subtitle = sprintf("p = %s", ifelse(is.na(p_value_one_way), "NA", format.pval(p_value_one_way, digits = 4))),
      x = "Group", y = "Value"
    )

  if (plot) {
    print(p)
  }

  if (export) {
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
    write.csv(anova_table, file.path(output_dir, paste0(tag, "_summary.csv")), row.names = FALSE)
    writeLines(report_lines, file.path(output_dir, paste0(tag, "_results.txt")))

    prev_dev <- dev.cur()
    pdf_path <- file.path(output_dir, paste0(tag, "_plot.pdf"))
    pdf(pdf_path, width = 9, height = 6)
    tmp_dev <- dev.cur()
    tryCatch(print(p), finally = {
      if (tmp_dev %in% dev.list()) {
        dev.set(tmp_dev)
        dev.off()
      }
      if (prev_dev > 1 && prev_dev %in% dev.list()) {
        dev.set(prev_dev)
      }
    })
  }

  return(p_value_one_way)
}

two_way_anova <- function(variable1, variable2, value, plot = TRUE, export = TRUE,
                          output_dir = file.path("result", "B_05_anova"), label = NULL) {
  new.df <- na.omit(data.frame(
    Variable = as.factor(variable1),
    group = as.factor(variable2),
    value = suppressWarnings(as.numeric(value))
  ))
  new.df$Variable <- droplevels(new.df$Variable)
  new.df$group <- droplevels(new.df$group)
  if (nrow(new.df) < 4 || nlevels(new.df$Variable) < 2 || nlevels(new.df$group) < 2) {
    warning("two_way_anova requires at least 2 levels in both factors and >= 4 complete observations.")
    return(c(NA_real_, NA_real_, NA_real_))
  }

  two_way_fit <- aov(value ~ Variable * group, data = new.df)
  anova_results_two_way <- summary(two_way_fit)
  tab <- anova_results_two_way[[1]]
  rn <- trimws(rownames(tab))
  anova_table <- cbind(Term = rn, as.data.frame(tab))
  rownames(anova_table) <- NULL

  # Index by row name so factor labels are never swapped
  p_vec <- tab[["Pr(>F)"]]
  names(p_vec) <- rn
  p_value_variable <- unname(p_vec["Variable"])
  p_value_group <- unname(p_vec["group"])
  p_value_interaction <- unname(p_vec["Variable:group"])

  tag <- if (!is.null(label) && nzchar(label)) gsub("[^A-Za-z0-9_-]", "_", label) else "two_way_anova"

  fmt_msg <- function(label_name, pv) {
    if (is.na(pv)) {
      paste0("Two-Way ANOVA: p-value for ", label_name, " could not be computed (NA)")
    } else if (pv < 0.05) {
      paste0("Two-Way ANOVA: Significant ", label_name, " (p = ", pv, ")")
    } else {
      paste0("Two-Way ANOVA: No significant ", label_name, " (p = ", pv, ")")
    }
  }

  report_lines <- capture.output({
    cat("=== Two-Way ANOVA:", tag, "===\n")
    print(anova_results_two_way)
    cat(fmt_msg("differences between Variable levels", p_value_variable), "\n")
    cat(fmt_msg("differences between group levels", p_value_group), "\n")
    cat(fmt_msg("interaction between Variable and group", p_value_interaction), "\n")
  })
  cat(paste(report_lines, collapse = "\n"), "\n")

  p <- ggplot(new.df, aes(x = interaction(Variable, group), y = value, fill = group)) +
    geom_boxplot(alpha = 0.65) +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
    labs(
      title = paste("Two-Way ANOVA:", tag),
      x = "Variable x Group", y = "Value", fill = "Group"
    )

  if (plot) {
    print(p)
  }

  if (export) {
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
    write.csv(anova_table, file.path(output_dir, paste0(tag, "_summary.csv")), row.names = FALSE)
    writeLines(report_lines, file.path(output_dir, paste0(tag, "_results.txt")))

    prev_dev <- dev.cur()
    pdf_path <- file.path(output_dir, paste0(tag, "_plot.pdf"))
    pdf(pdf_path, width = 10, height = 6)
    tmp_dev <- dev.cur()
    tryCatch(print(p), finally = {
      if (tmp_dev %in% dev.list()) {
        dev.set(tmp_dev)
        dev.off()
      }
      if (prev_dev > 1 && prev_dev %in% dev.list()) {
        dev.set(prev_dev)
      }
    })
  }

  return(tab[["Pr(>F)"]])
}
