library(ggplot2)
library(scales)

# Define the density plot function
plot_density_by_group <- function(data, numeric_var, group_var,
                                  caption_text = NULL, plot_title = NULL,
                                  custom_colors = NULL) {

  if (!numeric_var %in% names(data)) {
    stop(sprintf("Numeric variable '%s' not found in data.", numeric_var))
  }
  if (!group_var %in% names(data)) {
    stop(sprintf("Group variable '%s' not found in data.", group_var))
  }

  plot_df <- data[, c(numeric_var, group_var), drop = FALSE]
  plot_df[[numeric_var]] <- suppressWarnings(as.numeric(as.character(plot_df[[numeric_var]])))
  plot_df[[group_var]] <- as.factor(plot_df[[group_var]])
  plot_df <- plot_df[!is.na(plot_df[[numeric_var]]) & !is.na(plot_df[[group_var]]), , drop = FALSE]

  if (nrow(plot_df) < 2) {
    warning(sprintf("Insufficient non-NA data for '%s' grouped by '%s'. Returning empty plot.", numeric_var, group_var))
    return(
      ggplot() +
        theme_void() +
        labs(title = plot_title, subtitle = "Insufficient data for density plot", caption = caption_text)
    )
  }

  # Generate default colors if none provided
  groups <- levels(droplevels(plot_df[[group_var]]))
  n_groups <- length(groups)
  if (is.null(custom_colors)) {
    custom_colors <- scales::hue_pal()(max(1L, n_groups))
  }

  # Create the density plot
  p <- ggplot(plot_df, aes(x = .data[[numeric_var]], fill = .data[[group_var]])) +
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
      plot.title = element_text(face = "bold", size = 14, hjust = 0.5),
      plot.caption = element_text(hjust = 0.5, size = 8),
      legend.title = element_text(size = 12),
      legend.text = element_text(size = 10),
      axis.title = element_text(size = 12),
      axis.text = element_text(size = 10)
    )

  return(p)
}

# Helper to export a list of plots, summary text, and a data frame to result/
save_plot_density_outputs <- function(data, numeric_var, group_var,
                                      output_prefix = "plot_density",
                                      result_dir = "result",
                                      caption_text = NULL,
                                      plot_title = NULL,
                                      custom_colors = NULL) {
  if (!dir.exists(result_dir)) {
    dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)
  }

  p <- plot_density_by_group(
    data = data,
    numeric_var = numeric_var,
    group_var = group_var,
    caption_text = caption_text,
    plot_title = plot_title,
    custom_colors = custom_colors
  )

  pdf_file <- file.path(result_dir, paste0(output_prefix, ".pdf"))
  txt_file <- file.path(result_dir, paste0(output_prefix, ".txt"))
  csv_file <- file.path(result_dir, paste0(output_prefix, ".csv"))

  ggsave(filename = pdf_file, plot = p, width = 8, height = 6)

  tmp_df <- data[, c(numeric_var, group_var), drop = FALSE]
  tmp_df[[numeric_var]] <- suppressWarnings(as.numeric(as.character(tmp_df[[numeric_var]])))
  tmp_df[[group_var]] <- as.factor(tmp_df[[group_var]])
  tmp_df <- tmp_df[!is.na(tmp_df[[numeric_var]]) & !is.na(tmp_df[[group_var]]), , drop = FALSE]

  stats_list <- lapply(split(tmp_df[[numeric_var]], tmp_df[[group_var]]), function(x) {
    data.frame(
      n = length(x),
      mean = mean(x, na.rm = TRUE),
      sd = if (length(x) > 1) stats::sd(x, na.rm = TRUE) else NA_real_,
      median = stats::median(x, na.rm = TRUE),
      min = min(x, na.rm = TRUE),
      max = max(x, na.rm = TRUE)
    )
  })
  stats_df <- do.call(rbind, stats_list)
  stats_df <- cbind(group = rownames(stats_df), stats_df)
  rownames(stats_df) <- NULL

  write.csv(stats_df, file = csv_file, row.names = FALSE)

  capture_lines <- c(
    sprintf("Density Summary: %s by %s", numeric_var, group_var),
    sprintf("Saved PDF: %s", pdf_file),
    sprintf("Saved CSV: %s", csv_file),
    "",
    capture.output(print(stats_df))
  )
  writeLines(capture_lines, con = txt_file)
  print(p)
  print(stats_df)

  invisible(list(plot = p, summary = stats_df, files = c(pdf = pdf_file, txt = txt_file, csv = csv_file)))
}
