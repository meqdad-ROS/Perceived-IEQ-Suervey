library(ggplot2)
library(ggtext)
library(rlang)
library(scales)

# Density plot by group with optional PDF, TXT, and CSV export under result/
plot_density_by_group <- function(data, numeric_var, group_var,
                                  caption_text = NULL, plot_title = NULL,
                                  custom_colors = NULL,
                                  export = TRUE,
                                  output_dir = file.path("result", "B_plotpdf")) {
  if (!numeric_var %in% colnames(data)) {
    stop("Numeric column not found in data: ", numeric_var)
  }
  if (!group_var %in% colnames(data)) {
    stop("Group column not found in data: ", group_var)
  }

  plot_df <- data.frame(
    num_val = suppressWarnings(as.numeric(data[[numeric_var]])),
    grp_val = droplevels(as.factor(data[[group_var]]))
  )
  plot_df <- plot_df[!is.na(plot_df$num_val) & !is.na(plot_df$grp_val), ]
  plot_df$grp_val <- droplevels(plot_df$grp_val)

  if (nrow(plot_df) == 0) {
    stop("No complete observations available for ", numeric_var, " by ", group_var)
  }

  n_groups <- nlevels(plot_df$grp_val)
  if (is.null(custom_colors)) {
    custom_colors <- scales::hue_pal()(n_groups)
  } else if (length(custom_colors) < n_groups) {
    custom_colors <- rep_len(custom_colors, n_groups)
  }

  names(plot_df) <- c(numeric_var, group_var)
  num_var_sym <- rlang::sym(numeric_var)
  group_var_sym <- rlang::sym(group_var)

  p <- ggplot(plot_df, aes(x = !!num_var_sym, fill = !!group_var_sym)) +
    geom_density(alpha = 0.5) +
    theme_minimal(base_size = 14) +
    labs(
      x = numeric_var,
      y = "density",
      title = plot_title,
      caption = caption_text,
      fill = group_var
    ) +
    scale_fill_manual(values = custom_colors) +
    theme(
      plot.title = element_text(face = "bold", size = 14, hjust = 0),
      plot.caption = element_text(hjust = 0.5, size = 8),
      legend.title = element_text(size = 12),
      legend.text = element_text(size = 10),
      axis.title = element_text(size = 12),
      axis.text = element_text(size = 10)
    )

  if (export) {
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
    tag <- gsub("[^A-Za-z0-9_-]", "_", paste0(numeric_var, "_by_", group_var))

    grp_levels <- levels(plot_df[[group_var]])
    summary_df <- do.call(rbind, lapply(grp_levels, function(lv) {
      vals <- plot_df[[numeric_var]][plot_df[[group_var]] == lv]
      data.frame(
        Group = lv,
        N = length(vals),
        Mean = mean(vals, na.rm = TRUE),
        SD = if (length(vals) > 1) sd(vals, na.rm = TRUE) else NA_real_,
        Median = median(vals, na.rm = TRUE),
        IQR = IQR(vals, na.rm = TRUE),
        Min = min(vals, na.rm = TRUE),
        Max = max(vals, na.rm = TRUE),
        stringsAsFactors = FALSE
      )
    }))

    write.csv(summary_df, file.path(output_dir, paste0(tag, "_summary.csv")), row.names = FALSE)
    report_lines <- capture.output({
      cat("=== Density Plot Summary:", numeric_var, "by", group_var, "===\n")
      print(summary_df)
    })
    cat(paste(report_lines, collapse = "\n"), "\n")
    writeLines(report_lines, file.path(output_dir, paste0(tag, "_summary.txt")))

    prev_dev <- dev.cur()
    pdf_path <- file.path(output_dir, paste0(tag, ".pdf"))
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

  return(p)
}
