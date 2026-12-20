# ============================================================
# S_08 Cluster Analysis — polished, corrected & visualized
# ============================================================
cat("\014")
while (dev.cur() > 1) dev.off()
rm(list = ls())
gc()

# --- Libraries --------------------------------------------------------------
library(readxl)
library(ggplot2)
library(reshape2)
library(plyr)
library(car)
library(multcomp)
library(lavaan)
library(semPlot)
library(psych)
library(splithalf)
library(ltm)
library(dplyr)
library(R6)
library(kSamples)
library(rsm)
library(DescTools)
library(gridExtra)

# --- Source helper classes (flexible location) ------------------------------
base_result_dir <- path.expand(
  "/home/meqdad/Dropbox/Code packages/Research result-Sreejt-Meqdad/Analysis/analysis with sreajeth/SecondDataSet/result"
)

helpers <- c("regrissorClass.r", "ComparativeAnalyzer.r",
             "perform_kw_then_pairwise_mw.r", "cfTestClass.r")
for (h in helpers) {
  cand <- c(h,
            file.path("SecondDataSet", h),
            file.path(base_result_dir, h))
  f <- cand[file.exists(cand)][1]
  if (!is.na(f)) {
    source(f)
    cat("Sourced:", f, "\n")
  } else {
    stop("Helper not found: ", h)
  }
}
cat("\014")

# --- Output directory (as requested) ----------------------------------------
result_dir <- base_result_dir
if (!dir.exists(result_dir)) dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)
if (!dir.exists(result_dir)) stop("Could not create output directory: ", result_dir)

result_output_folder <- file.path(result_dir, "clusterAnalysisSecond")
if (!dir.exists(result_output_folder))
  dir.create(result_output_folder, recursive = TRUE, showWarnings = FALSE)

plot_dir <- file.path(result_output_folder, "plots")
if (!dir.exists(plot_dir))
  dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

# --- Safe ggplot save --------------------------------------------------------
save_plot <- function(p, filename, width = 11, height = 8) {
  if (is.null(p)) return(invisible(NULL))
  tryCatch(
    ggsave(file.path(plot_dir, filename), plot = p,
           width = width, height = height, dpi = 150),
    error = function(e) cat("ggsave failed for", filename, ":", conditionMessage(e), "\n")
  )
  invisible(p)
}

# ============================================================
# STEP 1: LOAD DATA (with safe quoting to avoid scan() EOF warning)
# ============================================================
data_SCFs <- tryCatch(
  read.csv("SecondDataSet/Result of analysis/Grouped_cfa_SECOND_factors_outout_data.csv",
           header = TRUE, quote = "\""),
  error   = function(e) stop("Failed to read SCFA data: ", conditionMessage(e)),
  warning = function(w) {
    cat("WARNING while reading SCFA data:", conditionMessage(w), "\n")
    suppressWarnings(read.csv(
      "SecondDataSet/Result of analysis/Grouped_cfa_SECOND_factors_outout_data.csv",
      header = TRUE, quote = "\""))
  }
)

data_SOrRank <- read_excel("SecondDataSet/Source_DataSets_/SecondDataSet-Cleaned-Final-Analyzed.xlsx")

clean_data <- na.omit(data_SCFs)
cat("SCFA complete cases:", nrow(clean_data), "\n")
cat("SOrRank complete cases:", nrow(na.omit(data_SOrRank)), "\n\n")

# ============================================================
# STEP 2: OBJECT INSTANCES
# ============================================================
analy_SCFA <- regrissorClass$new(clean_data)
scfa_conf_Analyzer <- cfTestClass$new(input = clean_data, file_sep = ",", header = TRUE)

analy_SSOr <- regrissorClass$new(na.omit(data_SOrRank))
analy_SSOr_conf <- cfTestClass$new(input = na.omit(data_SOrRank),
                                   file_sep = ",", header = TRUE)

# ============================================================
# STEP 3: DESCRIPTIVE + CONSOLE CAPTURE
# ============================================================
cluster_txt_file <- file.path(result_output_folder, "ClusterAnalysisResult.txt")
sink(cluster_txt_file, split = TRUE)
on.exit(while (sink.number() > 0) sink(), add = TRUE)

tryCatch(analy_SCFA$calculate_summary()$print_summary(),
         error = function(e) cat("summary failed:", conditionMessage(e), "\n"))

numaric_names <- tryCatch(analy_SCFA$get_numeric_info()$column_names,
                          error = function(e) character(0))
categorical_names <- tryCatch(analy_SCFA$get_categorical_info()$column_names,
                              error = function(e) character(0))

# ============================================================
# STEP 4: CLUSTER ANALYSIS across demographics
# ============================================================
cluster_plots_pdf <- file.path(result_output_folder, "All_ClusterAnalysis_Plots.pdf")
pdf(file = cluster_plots_pdf, width = 11, height = 8.5, onefile = TRUE)

cluster_vars <- c(
  "productivity",
  "Work_effectively",
  "performance_decrease_under_thermal_and_Air",
  "Sensitivity",
  "performance_decrease_under_noise_and_light",
  "Combined_Effect_of_Air_thermal_noise_light"
)
cluster_vars <- cluster_vars[cluster_vars %in% colnames(clean_data)]

demographics <- c(
  "Gender", "profession", "Country", "Age", "height", "Weight",
  "How_long_in_this_role_environment", "Typical_daily_work_schedule",
  "Does_your_work_involve_high_cognitive_load",
  "Actively_adjust_environment_during_IEQ_fluctuations",
  "More_sensitive_to_IEQ_changes_due_to_health_conditions",
  "How_quickly_notice_IEQ_parameter_change",
  "Typical_response_to_IEQ_discomfort",
  "Ever_requested_workplace_modifications",
  "Headache_sleepy_at_work_enough_sleep_due_to_light_air",
  "IEQ_training_receivedWilling_to_join_IEQ_programs",
  "Language"
)

# --- FIX 1: Safe cluster runner with automatic k_max reduction -------------
run_one_cluster <- function(demo) {
  if (!demo %in% colnames(clean_data)) {
    cat("SKIP:", demo, "not in data\n"); return(NULL)
  }
  
  cat("\n===========================\nCLUSTERING:", demo, "\n===========================\n")
  
  # First attempt: original settings
  res <- tryCatch(
    analy_SCFA$perform_cluster_analysis(
      variables          = cluster_vars,
      demographic_column = demo,
      k     = NULL,
      k_max = 10,
      plot  = TRUE
    ),
    error = function(e) e
  )
  
  # Retry with a smaller k_max if kmeans complained about centre count
  if (inherits(res, "error")) {
    msg <- conditionMessage(res)
    if (grepl("cluster centres must lie between", msg, ignore.case = TRUE)) {
      
      sub <- clean_data[, c(demo, cluster_vars), drop = FALSE]
      sub <- sub[!is.na(sub[[demo]]) &
                   nzchar(trimws(as.character(sub[[demo]]))), , drop = FALSE]
      sub <- sub[complete.cases(sub[, cluster_vars, drop = FALSE]), , drop = FALSE]
      n_use <- nrow(sub)
      
      if (n_use < 3) {
        cat("SKIP", demo, ": only", n_use, "usable rows; cannot cluster.\n")
        return(NULL)
      }
      
      new_kmax <- max(2, min(10, n_use - 1))
      cat("Retrying", demo, "with k_max =", new_kmax,
          "(usable rows =", n_use, ")\n")
      
      res <- tryCatch(
        analy_SCFA$perform_cluster_analysis(
          variables          = cluster_vars,
          demographic_column = demo,
          k     = NULL,
          k_max = new_kmax,
          plot  = TRUE
        ),
        error = function(e2) {
          cat("RETRY FAILED for", demo, ":", conditionMessage(e2), "\n")
          NULL
        }
      )
    } else {
      cat("perform_cluster_analysis failed for", demo, ":", msg, "\n")
      return(NULL)
    }
  }
  
  if (is.null(res) || inherits(res, "error")) return(NULL)
  
  # Guard prints: only print things that exist
  if (!is.null(res$clusters$centers)) print(res$clusters$centers)
  if (!is.null(res$differences))       print(res$differences)
  cat("Detected elbow k:", if (!is.null(res$optimal_k)) res$optimal_k else NA,
      "| Final k used:",   if (!is.null(res$final_k))   res$final_k   else NA, "\n")
  res
}

cluster_results_list <- list()
for (demo in demographics) {
  cluster_results_list[[demo]] <- run_one_cluster(demo)
}

dev.off()
cat("All cluster plots saved:", cluster_plots_pdf, "\n")

# ============================================================
# STEP 5: CLUSTER k SUMMARY  (FIX 2: always returns a data frame)
# ============================================================
cat("\n=== Generating cluster summary visualizations ===\n")

build_k_summary <- function(results_list) {
  rows <- list()
  for (nm in names(results_list)) {
    res <- results_list[[nm]]
    if (is.null(res) || inherits(res, "error")) {
      rows[[length(rows) + 1]] <- data.frame(
        demographic_column = nm,
        optimal_k     = NA_integer_,
        final_k       = NA_integer_,
        cluster_sizes = NA_character_,
        status        = "failed",
        stringsAsFactors = FALSE
      )
    } else {
      rows[[length(rows) + 1]] <- data.frame(
        demographic_column = nm,
        optimal_k   = if (!is.null(res$optimal_k)) as.integer(res$optimal_k) else NA_integer_,
        final_k     = if (!is.null(res$final_k))   as.integer(res$final_k)   else NA_integer_,
        cluster_sizes = if (!is.null(res$clusters$size))
          paste(res$clusters$size, collapse = ";") else NA_character_,
        status      = "ok",
        stringsAsFactors = FALSE
      )
    }
  }
  if (length(rows) == 0) {
    return(data.frame(
      demographic_column = character(0),
      optimal_k = integer(0), final_k = integer(0),
      cluster_sizes = character(0), status = character(0),
      stringsAsFactors = FALSE))
  }
  do.call(rbind, rows)
}

cluster_k_summary <- build_k_summary(cluster_results_list)
write.csv(cluster_k_summary,
          file.path(result_output_folder, "Cluster_k_summary.csv"),
          row.names = FALSE)

# --- Only plot when we have at least one successful result ------------------
kdf <- cluster_k_summary[!is.na(cluster_k_summary$final_k), , drop = FALSE]
if (nrow(kdf) > 0) {
  p_k <- ggplot(kdf, aes(x = reorder(demographic_column, final_k),
                         y = final_k)) +
    geom_col(fill = "steelblue") +
    geom_text(aes(label = final_k), hjust = -0.15) +
    coord_flip() +
    labs(title = "Optimal Cluster Count per Demographic",
         x = NULL, y = "k (final)") +
    theme_minimal()
  save_plot(p_k, "cluster_k_summary.png", width = 10, height = 8)
  print(p_k)
} else {
  cat("No successful cluster results to plot.\n")
}

# --- Per-demographic cluster profile bar (centered at 0) -------------------
for (nm in names(cluster_results_list)) {
  res <- cluster_results_list[[nm]]
  if (is.null(res) || is.null(res$clusters$centers)) next
  
  centers_mat <- res$clusters$centers
  sizes       <- res$clusters$size
  k_disc      <- nrow(centers_mat)
  
  df_cent <- as.data.frame(centers_mat)
  df_cent$Cluster <- factor(
    seq_len(k_disc),
    levels = seq_len(k_disc),
    labels = paste0("C", seq_len(k_disc), " (n=", sizes, ")")
  )
  df_long <- melt(df_cent, id.vars = "Cluster",
                  variable.name = "Construct", value.name = "Score")
  
  p <- ggplot(df_long, aes(x = Construct, y = Score, fill = Cluster)) +
    geom_col(position = position_dodge(width = 0.8), width = 0.72) +
    geom_hline(yintercept = 0, linewidth = 0.5) +
    labs(title = paste0("Cluster Profile — ", nm,
                        " (k = ", k_disc, ", N = ", sum(sizes), ")"),
         x = NULL, y = "Standardized cluster-center score (z)") +
    theme_minimal(base_size = 10) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
          legend.position = "bottom")
  save_plot(p, sprintf("cluster_profile_%s.png",
                       gsub("[^A-Za-z0-9]", "_", nm)),
            width = 12, height = 7)
  print(p)
}

# --- Cluster-size stacked bar per demographic ------------------------------
size_rows <- list()
for (nm in names(cluster_results_list)) {
  res <- cluster_results_list[[nm]]
  if (is.null(res) || is.null(res$clusters$size)) next
  sz <- res$clusters$size
  for (k_i in seq_along(sz)) {
    size_rows[[length(size_rows) + 1]] <- data.frame(
      demographic = nm,
      cluster = paste0("C", k_i),
      size = as.integer(sz[k_i]),
      stringsAsFactors = FALSE
    )
  }
}
if (length(size_rows) > 0) {
  size_df <- do.call(rbind, size_rows)
  p_sz <- ggplot(size_df, aes(x = demographic, y = size, fill = cluster)) +
    geom_col(position = "stack") +
    coord_flip() +
    labs(title = "Cluster Sizes per Demographic (stacked)",
         x = NULL, y = "Respondents") +
    theme_minimal()
  save_plot(p_sz, "cluster_sizes_stacked.png", width = 12, height = 10)
  print(p_sz)
}

# --- Two-Way ANOVA significance heatmap -------------------------------------
anova_rows <- list()
for (nm in names(cluster_results_list)) {
  res <- cluster_results_list[[nm]]
  if (is.null(res) || is.null(res$differences)) next
  diff_tbl <- tryCatch(as.data.frame(res$differences), error = function(e) NULL)
  if (is.null(diff_tbl)) next
  p_col <- grep("Pr\\(>F\\)|p.value|p_value|pval", colnames(diff_tbl),
                value = TRUE, ignore.case = TRUE)[1]
  if (is.na(p_col)) next
  for (r in seq_len(nrow(diff_tbl))) {
    anova_rows[[length(anova_rows) + 1]] <- data.frame(
      demographic = nm,
      term        = as.character(diff_tbl[r, 1]),
      p_value     = suppressWarnings(as.numeric(diff_tbl[r, p_col])),
      stringsAsFactors = FALSE
    )
  }
}
if (length(anova_rows) > 0) {
  anova_df <- do.call(rbind, anova_rows)
  write.csv(anova_df,
            file.path(result_output_folder, "Cluster_ANOVA_terms_pvalues.csv"),
            row.names = FALSE)
  
  anova_df$significant <- anova_df$p_value < 0.05
  p_an <- ggplot(anova_df[!is.na(anova_df$p_value), ],
                 aes(x = demographic, y = term, fill = significant)) +
    geom_tile(color = "white") +
    scale_fill_manual(values = c("FALSE" = "lightgray", "TRUE" = "tomato"),
                      name = "p < 0.05") +
    labs(title = "Two-Way ANOVA Significance Heatmap (per Demographic x Term)",
         x = "Demographic", y = "ANOVA Term") +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 7),
          axis.text.y = element_text(size = 7))
  save_plot(p_an, "cluster_anova_heatmap.png", width = 14, height = 10)
  print(p_an)
}

# ============================================================
# STEP 6: SAVE CENTERS / ASSIGNMENTS for primary result (Gender)
# ============================================================
primary_res <- cluster_results_list[["Gender"]]
if (!is.null(primary_res)) {
  centers_export <- as.data.frame(primary_res$clusters$centers)
  centers_export$Cluster <- seq_len(nrow(centers_export))
  centers_export$Size <- primary_res$clusters$size
  write.csv(centers_export,
            file.path(result_output_folder, "Cluster_centers_scaled.csv"),
            row.names = FALSE)
  
  if (!is.null(primary_res$clusters$cluster)) {
    clustered_df <- cbind(clean_data, Cluster = primary_res$clusters$cluster)
    write.csv(clustered_df,
              file.path(result_output_folder, "Cluster_assignments.csv"),
              row.names = FALSE)
  }
}

# ============================================================
# STEP 7: OCCUPANT SEGMENTATION PLOT (dynamic, handles any k)
# ============================================================
if (!is.null(primary_res) && !is.null(primary_res$clusters$centers)) {
  centers_mat   <- primary_res$clusters$centers
  cluster_sizes <- primary_res$clusters$size
  k_discovered  <- nrow(centers_mat)
  total_N       <- sum(cluster_sizes)
  
  df_centers <- as.data.frame(centers_mat)
  cluster_labels <- paste0("Cluster ", seq_len(k_discovered), " (n = ", cluster_sizes, ")")
  df_centers$Cluster <- factor(seq_len(k_discovered),
                               levels = seq_len(k_discovered),
                               labels = cluster_labels)
  
  df_plot <- reshape2::melt(df_centers, id.vars = "Cluster",
                            variable.name = "Construct", value.name = "Score")
  
  display_labels <- c(
    "productivity"                               = "Productivity",
    "Work_effectively"                           = "Work effectively",
    "performance_decrease_under_thermal_and_Air" = "Performance decrease\nunder thermal & air",
    "Sensitivity"                                = "Sensitivity",
    "performance_decrease_under_noise_and_light" = "Performance decrease\nunder noise & light",
    "Combined_Effect_of_Air_thermal_noise_light" = "Combined effect\n(multi-domain & culture)"
  )
  
  matched_idx <- match(as.character(df_plot$Construct), names(display_labels))
  df_plot$Construct_Clean <- as.character(df_plot$Construct)
  df_plot$Construct_Clean[!is.na(matched_idx)] <-
    display_labels[matched_idx[!is.na(matched_idx)]]
  
  preferred_order <- c(
    "Sensitivity", "Work effectively",
    "Performance decrease\nunder thermal & air",
    "Performance decrease\nunder noise & light",
    "Combined effect\n(multi-domain & culture)",
    "Productivity"
  )
  x_levels <- intersect(preferred_order, unique(df_plot$Construct_Clean))
  if (length(x_levels) < length(unique(df_plot$Construct_Clean)))
    x_levels <- unique(df_plot$Construct_Clean)
  df_plot$Construct_Clean <- factor(df_plot$Construct_Clean, levels = x_levels)
  
  palette_colors <- if (k_discovered == 3) {
    c("#B84545", "#ECA352", "#547B56")
  } else if (k_discovered == 4) {
    c("#547B56", "#B84545", "#ECA352", "#3D6B99")
  } else if (k_discovered <= 8 && requireNamespace("RColorBrewer", quietly = TRUE)) {
    RColorBrewer::brewer.pal(max(3, k_discovered), "Dark2")[seq_len(k_discovered)]
  } else {
    scales::hue_pal()(k_discovered)
  }
  names(palette_colors) <- cluster_labels
  
  y_min <- min(-1.5, floor(min(df_plot$Score) * 1.25 * 2) / 2)
  y_max <- max(1.2,  ceiling(max(df_plot$Score) * 1.25 * 2) / 2)
  
  k_words <- c("Two", "Three", "Four", "Five", "Six", "Seven", "Eight", "Nine", "Ten")
  k_word_title <- if (k_discovered >= 2 && k_discovered <= 10)
    k_words[k_discovered - 1] else as.character(k_discovered)
  
  p_cluster <- ggplot(df_plot,
                      aes(x = Construct_Clean, y = Score, fill = Cluster)) +
    geom_bar(stat = "identity", position = position_dodge(width = 0.8), width = 0.72) +
    geom_hline(yintercept = 0, color = "black", linewidth = 0.6) +
    scale_fill_manual(values = palette_colors) +
    scale_y_continuous(limits = c(y_min, y_max), breaks = seq(y_min, y_max, by = 0.5)) +
    labs(
      title = paste0(k_word_title,
                     "-cluster occupant segmentation on standardized\n",
                     "IEQ sensitivity and performance-effect scores ",
                     "(k-means, k = ", k_discovered, ", N = ", total_N, ")"),
      x = NULL, y = "Standardized cluster-center score (z)"
    ) +
    theme_classic(base_size = 11) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 12, margin = margin(b = 12)),
      axis.text.x = element_text(size = 9.5, color = "black"),
      axis.text.y = element_text(size = 9.5, color = "black"),
      axis.title.y = element_text(size = 11, margin = margin(r = 8)),
      legend.position = "bottom",
      legend.title = element_blank(),
      legend.text = element_text(size = 9),
      panel.grid.major.y = element_line(color = "grey85", linewidth = 0.4, linetype = "dashed")
    )
  
  pdf_filename <- sprintf("Occupant_Segmentation_k%d.pdf", k_discovered)
  pdf_output_path <- file.path(result_output_folder, pdf_filename)
  ggsave(pdf_output_path, plot = p_cluster, device = "pdf",
         width = max(10, 1.6 * length(x_levels)), height = 6.2, units = "in")
  save_plot(p_cluster,
            sprintf("Occupant_Segmentation_k%d.png", k_discovered),
            width = max(10, 1.6 * length(x_levels)), height = 6.2)
  print(p_cluster)
  cat("PDF plot saved:", pdf_output_path, "\n")
}

# ============================================================
# STEP 8: FINISH
# ============================================================
cat("\nSaved PDF (all cluster plots):", cluster_plots_pdf, "\n")
cat("Saved PNGs in:", plot_dir, "\n")
cat("Saved TXT:", cluster_txt_file, "\n")
cat("Saved CSVs in:", result_output_folder, "\n")
cat("Files written:\n")
print(list.files(result_output_folder, recursive = TRUE, full.names = FALSE))

while (sink.number() > 0) sink()