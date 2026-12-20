#!/usr/bin/env Rscript
# ==============================================================================
# main_SecondSurvey_Final.r
# Second-survey (IEQ / work-performance) statistical analysis -- consolidated
# rewrite of main_SecondSurvey_Edited_First.r
#
# Written for: Meqdad Hasan
#
# WHAT THIS SCRIPT DOES
# ---------------------
#   * ONE BLOCK PER TEST.  "A test" means a named statistical procedure
#     (Kruskal-Wallis, t-test, chi-square, ...) -- NOT one variable / one
#     variable pair.  Every outcome x grouping combination that belongs to the
#     same procedure is run inside the same block and reported together.
#   * Every test writes into its OWN folder:
#         <OUT_ROOT>/Txx_<Test_Name>/
#             Txx_<table>.csv | .txt | .md      every table / data frame, 3 formats
#             Txx_summary.csv | .txt | .md      headline numbers for that test
#             Txx_<Test_Name>_figures.pdf       ALL figures of that test, one PDF
#             Txx_log.txt                       console output + warnings
#   * <OUT_ROOT>/00_Summary_and_Comparison/ holds
#         - Master_Summary_All_Tests          one row per test (and dataset)
#         - Comparison_1_Test_Level           tests side by side
#         - Comparison_2_*_Concordance        same outcome x factor, every test
#         - Comparison_3_Test_Agreement       test x test decision agreement
#         - All_Figures_Combined.pdf          every test's figures merged
#         - README_Run_Info.md, Session_Info.txt
#
# HOW TO RUN  (from the project root, i.e. the folder containing regrissorClass.r)
#         Rscript main_SecondSurvey_Final.r
#   or    source("main_SecondSurvey_Final.r")   inside R / RStudio
#
#   Optional environment variables (handy while developing):
#         SS_ONLY=T05,T08     run only these tests
#         SS_QUICK=1          small bootstraps / Monte-Carlo (smoke test only)
#         SS_CORES=6          worker processes for the bootstrap-heavy tests
#         SS_OUT=some/folder  write somewhere other than SS_AI_Result_final
#
# TEST INDEX
#   T01 Descriptive statistics        T12 Kendall's tau-b
#   T02 Pearson correlation           T13 Goodman-Kruskal gamma
#   T03 Multiple linear regression    T14 Ordinal logistic regression
#   T04 ANCOVA (demographic covars)   T15 Stratified regression
#   T05 Independent t-test            T16 Response surface methodology
#   T06 Mann-Whitney U                T17 K-means cluster analysis
#   T07 Kolmogorov-Smirnov (2-sample) T18 Mediation (lavaan SEM, demographic X)
#   T08 Kruskal-Wallis + post hoc     T19 Mediation (numeric X, bootstrap)
#   T09 Levene (variance homogeneity) T20 Moderation (interaction)
#   T10 Anderson-Darling k-sample     T21 Sensitivity / robustness
#   T11 Chi-square + Fisher fallback  T22 Thematic analysis (EFA + clustering)
#
# ------------------------------------------------------------------------------
# METHODOLOGICAL CHANGES vs main_SecondSurvey_Edited_First.r  (all reported in
# the README written to the output folder as well)
#   1. Ranked (Likert) sheet: the original called na.omit() on EVERY column of
#      the sheet, which silently cut N from 219 to 112 because one free-text
#      column has 103 blanks.  Free-text / timestamp columns are now dropped
#      and each test uses the complete cases for ITS OWN variables.  Set
#      RANKED_COMPLETE_CASES_ORIGINAL <- TRUE below to reproduce the old N.
#   2. Stratified regression: the outcome was also listed among its own
#      predictors (R^2 = 1 by construction).  Fixed: predictors = the other
#      numeric variables.
#   3. Pairwise Mann-Whitney post hoc after Kruskal-Wallis: the original read a
#      list element that the helper never returned, so the table was always
#      empty.  Now computed directly, Holm- and Bonferroni-adjusted.
#   4. Multiple regression: the column called R_Squared actually held the SSE.
#      Now R2, adjusted R2, F, p, eta2, omega2, AIC/BIC, VIF, residual checks.
#   5. Independent t-test: the original fitted a pooled-variance test while its
#      report text said Welch.  Welch is now primary; Student is shown too.
#      Cohen's d keeps its sign (Group1 - Group2) instead of |d|.
#   6. Sensitivity analysis: 'Sensitivity' was both outcome and predictor, and
#      the report referenced an undefined object.  Both fixed.
#   7. RSM: canonical eigenvalues were read from a non-existent element, so the
#      surface type was always N/A.  Fixed; stationary points outside the
#      observed data range are now flagged (extrapolation).
#   8. Chi-square: standardized residuals now use stats::chisq.test()$stdres;
#      the primary p-value switches to Fisher's exact (Monte-Carlo) whenever
#      any expected count < 5; bias-corrected Cramer's V added.
#   9. Cluster analysis: k-means does not depend on the demographic variable,
#      so it is fitted once (identical seed/algorithm) and every demographic is
#      then compared against the SAME clusters.
#  10. Moderation: the original dropped any model that raised a warning and
#      repeated each interaction model once per mediator.  Now one interaction
#      model per outcome x predictor x moderator with an omnibus F test.
#  11. Every family of tests carries a Holm-adjusted p-value.
# ==============================================================================

# ------------------------------------------------------------------------------
# 0. CONFIGURATION
# ------------------------------------------------------------------------------
ALPHA            <- 0.05
SEED             <- 20260921
PATH_CFA         <- "SecondDataSet/Result of analysis/Grouped_cfa_SECOND_factors_outout_data.csv"
PATH_RANK        <- "SecondDataSet/Source_DataSets_/SecondDataSet-Cleaned-Final-Analyzed.xlsx"

QUICK            <- identical(Sys.getenv("SS_QUICK"), "1")
OUT_ROOT         <- "/home/meqdad/Dropbox/Code packages/Research result-Sreejt-Meqdad/Analysis/analysis with sreajeth/SecondDataSet/result"
ONLY             <- toupper(trimws(strsplit(Sys.getenv("SS_ONLY", ""), ",")[[1]]))
ONLY             <- ONLY[nzchar(ONLY)]
N_CORES          <- suppressWarnings(as.integer(Sys.getenv("SS_CORES", "6")))
if (is.na(N_CORES) || N_CORES < 1) N_CORES <- 1L

N_BOOT_LAVAAN    <- if (QUICK) 50  else 500    # T18 (original used 500)
N_BOOT_MEDIATION <- if (QUICK) 100 else 1000   # T19 (original used 1000)
FISHER_B         <- if (QUICK) 500 else 10000  # Monte-Carlo replicates, T11/T17 (p-value floor = 1/(B+1); 2000 is too coarse for Holm over 136 pairs)
SMALL_GROUP_N    <- 5       # groups smaller than this are flagged in every group test
MAX_LEVELS       <- 15      # grouping variables with more levels are treated as free text
MAX_FIG_SIG      <- 40      # cap on per-result plots (significant results first)
MERGE_FIGURES    <- TRUE    # build All_Figures_Combined.pdf with pdfunite/qpdf
RANKED_COMPLETE_CASES_ORIGINAL <- FALSE   # TRUE = reproduce the old na.omit() on all columns
HARMONISE_CATEGORY_CASE        <- FALSE   # TRUE = merge labels that differ only by capitalisation / spaces
                                          # (e.g. profession "office-work" n=33 vs "Office-work" n=12). Left FALSE
                                          # so results stay comparable with earlier runs; see the README note.

# roles of the six continuous factor scores (kept from the original script)
OUTCOMES_PERF  <- c("productivity", "Work_effectively", "Sensitivity")
PREDICTORS_IEQ <- c("performance_decrease_under_thermal_and_Air", "Sensitivity",
                    "performance_decrease_under_noise_and_light",
                    "Combined_Effect_of_Air_thermal_noise_light")
MEDIATORS_IEQ  <- c("performance_decrease_under_thermal_and_Air",
                    "performance_decrease_under_noise_and_light",
                    "Combined_Effect_of_Air_thermal_noise_light")
MODERATORS_CAT <- c("height", "Actively_adjust_environment_during_IEQ_fluctuations",
                    "More_sensitive_to_IEQ_changes_due_to_health_conditions",
                    "How_quickly_notice_IEQ_parameter_change",
                    "Typical_response_to_IEQ_discomfort",
                    "Ever_requested_workplace_modifications",
                    "Headache_sleepy_at_work_enough_sleep_due_to_light_air",
                    "IEQ_training_receivedWilling_to_join_IEQ_programs")
ANCOVA_BLOCK   <- c("Age", "How_quickly_notice_IEQ_parameter_change")   # fixed block from the original

# ------------------------------------------------------------------------------
# 1. WORKING DIRECTORY, PACKAGES, CLASSES
# ------------------------------------------------------------------------------
.args <- commandArgs(trailingOnly = FALSE)
.file <- sub("^--file=", "", .args[grep("^--file=", .args)])
if (length(.file) == 1 && nzchar(.file) && !file.exists("regrissorClass.r")) {
  try(setwd(dirname(normalizePath(.file))), silent = TRUE)
}
if (!file.exists("regrissorClass.r") || !file.exists("cfTestClass.r")) {
  stop("Run this script from the project root (the folder containing regrissorClass.r).")
}

suppressPackageStartupMessages({
  library(readxl)
  library(ggplot2)
  library(R6)
  library(car)
})
.need <- c("kSamples", "DescTools", "rsm", "lavaan", "MASS", "lmtest", "psych",
           "GPArotation", "factoextra", "cluster", "parallel", "reshape2")
.missing <- .need[!vapply(.need, requireNamespace, logical(1), quietly = TRUE)]
if (length(.missing)) stop("Missing R packages: ", paste(.missing, collapse = ", "),
                           "\n  install.packages(c(", paste(sprintf('"%s"', .missing), collapse = ", "), "))")
HAS_BRANT <- requireNamespace("brant", quietly = TRUE)

invisible(capture.output({
  source("regrissorClass.r")
  source("cfTestClass.r")
  source("thematicAnalysisClass.r")
}))
options(warn = 1, stringsAsFactors = FALSE, scipen = 999)
set.seed(SEED)

# ------------------------------------------------------------------------------
# 2. GENERIC HELPERS  (formatting, table writers, figure helpers, test runner)
# ------------------------------------------------------------------------------
say <- function(...) cat(sprintf("[%s] %s\n", format(Sys.time(), "%H:%M:%S"), paste0(...)))
slugify <- function(x) gsub("^_+|_+$", "", gsub("[^A-Za-z0-9]+", "_", x))
`%||%` <- function(a, b) if (is.null(a) || length(a) == 0 || (length(a) == 1 && is.na(a))) b else a
short_lab <- function(x, n = 34) {
  x <- gsub("_", " ", x)
  ifelse(nchar(x) > n, paste0(substr(x, 1, n - 1), "…"), x)
}
# truncated labels that are guaranteed unique (two long names can share the same first n characters)
short_unique <- function(x, n = 34) { ux <- unique(x); lab <- make.unique(short_lab(ux, n), sep = " #"); lab[match(x, ux)] }
lab_map <- function(x, n = 34) stats::setNames(short_unique(x, n), x)      # named vector: original -> unique short label
holm <- function(p) { out <- rep(NA_real_, length(p)); ok <- !is.na(p); out[ok] <- p.adjust(p[ok], "holm"); out }
bonf <- function(p) { out <- rep(NA_real_, length(p)); ok <- !is.na(p); out[ok] <- p.adjust(p[ok], "bonferroni"); out }
sig_flag <- function(p, a = ALPHA) !is.na(p) & p < a
stars <- function(p) ifelse(is.na(p), "", ifelse(p < .001, "***", ifelse(p < .01, "**", ifelse(p < .05, "*", "ns"))))
safe_round <- function(x, d = 6) if (is.numeric(x)) round(x, d) else x

# ---- effect-size interpretation (conventional rules of thumb) -----------------
interp_d   <- function(d) as.character(cut(abs(d), c(-Inf, .2, .5, .8, 1.2, Inf), c("Negligible", "Small", "Medium", "Large", "Very large"), right = FALSE))
interp_r   <- function(r) as.character(cut(abs(r), c(-Inf, .1, .3, .5, Inf), c("Negligible", "Small", "Medium", "Large"), right = FALSE))
interp_eps <- function(e) as.character(cut(e, c(-Inf, .01, .08, .26, Inf), c("Negligible", "Small", "Medium", "Large"), right = FALSE))
interp_R2  <- function(r2) as.character(cut(r2, c(-Inf, .02, .13, .26, Inf), c("Negligible", "Small", "Medium", "Large"), right = FALSE))
interp_V   <- function(v) as.character(cut(v, c(-Inf, .1, .3, .5, Inf), c("Negligible", "Weak", "Moderate", "Strong"), right = FALSE))
interp_tau <- function(t) as.character(cut(abs(t), c(-Inf, .1, .3, .5, Inf), c("Negligible", "Weak", "Moderate", "Strong"), right = FALSE))

# ---- number / p-value formatting for the .txt and .md versions ----------------
is_p_col <- function(nm) grepl("^P_|_P$|_P_|^p_|^P$|^p$", nm)
fmt_p <- function(p, digits = 4) {
  out <- rep("NA", length(p)); ok <- !is.na(p)
  lim <- 10^-digits
  out[ok] <- ifelse(p[ok] < lim, paste0("<", format(lim, scientific = FALSE)), formatC(p[ok], format = "f", digits = digits))
  out
}
prep_display <- function(df, digits = 4) {
  df <- as.data.frame(df, stringsAsFactors = FALSE, check.names = FALSE)
  for (nm in names(df)) {
    x <- df[[nm]]
    if (is.factor(x)) x <- as.character(x)
    if (is.numeric(x)) {
      df[[nm]] <- if (is_p_col(nm)) fmt_p(x) else formatC(x, digits = digits, format = "fg")
      df[[nm]][is.na(x)] <- "NA"
    } else if (is.logical(x)) {
      df[[nm]] <- ifelse(is.na(x), "NA", as.character(x))
    } else {
      x <- as.character(x); x[is.na(x)] <- "NA"; df[[nm]] <- x
    }
  }
  df
}
df_to_md <- function(df, title = NULL) {
  head_lines <- if (!is.null(title)) c(paste0("### ", title), "") else character()
  if (nrow(df) == 0 || ncol(df) == 0) return(c(head_lines, "_(no rows)_", ""))
  d <- prep_display(df)
  esc <- function(v) gsub("\\|", "\\\\|", gsub("[\r\n]+", " ", v))
  hdr <- paste0("| ", paste(esc(names(d)), collapse = " | "), " |")
  sep <- paste0("|", paste(rep("---", ncol(d)), collapse = "|"), "|")
  rows <- vapply(seq_len(nrow(d)), function(i) paste0("| ", paste(esc(unlist(d[i, ], use.names = FALSE)), collapse = " | "), " |"), "")
  c(head_lines, hdr, sep, rows, "")
}
df_to_txt <- function(df, title = NULL) {
  head_lines <- if (!is.null(title)) c(title, strrep("=", nchar(title))) else character()
  if (nrow(df) == 0 || ncol(df) == 0) return(c(head_lines, "(no rows)"))
  old <- options(width = 5000, max.print = 1e7); on.exit(options(old), add = TRUE)
  c(head_lines, capture.output(print(prep_display(df), row.names = FALSE, right = FALSE)), "")
}
mat_to_df <- function(m, rowname = "Variable") {
  d <- data.frame(rownames(m), as.data.frame(m, check.names = FALSE), check.names = FALSE, stringsAsFactors = FALSE)
  names(d)[1] <- rowname; rownames(d) <- NULL; d
}
kv_table <- function(lst) data.frame(Metric = names(lst),
                                     Value = vapply(lst, function(v) paste(if (is.numeric(v)) signif(v, 5) else v, collapse = "; "), ""),
                                     stringsAsFactors = FALSE, row.names = NULL)

# ---- per-test context: folder, tables, figures ---------------------------------
REG <- new.env()
REG$summary_rows <- list(); REG$group <- list(); REG$res <- list(); REG$status <- list(); REG$fig_files <- character()

new_ctx <- function(id, title) {
  ctx <- new.env()
  ctx$id <- id; ctx$title <- title; ctx$slug <- slugify(title)
  ctx$dir <- file.path(OUT_ROOT, paste0(id, "_", ctx$slug))
  dir.create(ctx$dir, recursive = TRUE, showWarnings = FALSE)
  ctx$log_file <- file.path(ctx$dir, paste0(id, "_log.txt"))
  ctx$tables <- character(); ctx$pdf <- NA_character_; ctx$n_pages <- 0L; ctx$fig_errors <- character()
  ctx
}

# save one data frame as .csv + .txt + .md
save_tbl <- function(ctx, df, name, title = gsub("_", " ", name)) {
  if (is.null(df)) return(invisible(NULL))
  df <- as.data.frame(df, stringsAsFactors = FALSE, check.names = FALSE); rownames(df) <- NULL
  base <- file.path(ctx$dir, paste0(ctx$id, "_", name))
  tryCatch({
    utils::write.csv(df, paste0(base, ".csv"), row.names = FALSE, fileEncoding = "UTF-8")
    writeLines(enc2utf8(df_to_txt(df, paste0(ctx$id, " - ", title))), paste0(base, ".txt"), useBytes = TRUE)
    writeLines(enc2utf8(df_to_md(df, paste0(ctx$id, " - ", title))), paste0(base, ".md"), useBytes = TRUE)
    ctx$tables <- c(ctx$tables, name)
  }, error = function(e) warning("Could not save table '", name, "': ", conditionMessage(e)))
  invisible(df)
}

fig_open <- function(ctx, width = 11, height = 8.5) {
  ctx$pdf <- file.path(ctx$dir, paste0(ctx$id, "_", ctx$slug, "_figures.pdf"))
  if (isTRUE(capabilities("cairo"))) grDevices::cairo_pdf(ctx$pdf, width = width, height = height, onefile = TRUE)
  else grDevices::pdf(ctx$pdf, width = width, height = height, onefile = TRUE)
  ctx$dev <- grDevices::dev.cur()
  invisible(ctx$pdf)
}
fig_close <- function(ctx) {
  if (!is.null(ctx$dev) && ctx$dev %in% grDevices::dev.list()) { grDevices::dev.set(ctx$dev); grDevices::dev.off() }
  ctx$dev <- NULL
  invisible(NULL)
}
# add one page: a ggplot object or a function drawing with base graphics
fig_add <- function(ctx, p) {
  ok <- tryCatch({
    if (!is.null(ctx$dev)) grDevices::dev.set(ctx$dev)
    if (inherits(p, "ggplot") || inherits(p, "gtable") || inherits(p, "grob")) print(p) else if (is.function(p)) p()
    TRUE
  }, error = function(e) { ctx$fig_errors <- c(ctx$fig_errors, conditionMessage(e)); FALSE })
  if (ok) ctx$n_pages <- ctx$n_pages + 1L
  invisible(ok)
}
theme_ss <- function(base = 10) theme_minimal(base_size = base) +
  theme(plot.title = element_text(face = "bold"), plot.subtitle = element_text(colour = "grey35"),
        panel.grid.minor = element_blank(), legend.position = "bottom")

# ggplot heat-map on a long data frame  (x, y, fill, optional label)
gg_heat <- function(df, x, y, fill, label = NULL, title = "", subtitle = NULL, fill_lab = fill,
                    midpoint = NULL, limits = NULL, facet = NULL, text_size = 2.6) {
  p <- ggplot(df, aes(x = .data[[x]], y = .data[[y]], fill = .data[[fill]])) + geom_tile(colour = "white", linewidth = .3)
  if (!is.null(label)) p <- p + geom_text(aes(label = .data[[label]]), size = text_size)
  if (!is.null(midpoint)) p <- p + scale_fill_gradient2(low = "#B2182B", mid = "white", high = "#2166AC", midpoint = midpoint, limits = limits, na.value = "grey92", name = fill_lab)
  else p <- p + scale_fill_viridis_c(option = "C", direction = -1, limits = limits, na.value = "grey92", name = fill_lab)
  if (!is.null(facet)) p <- p + facet_wrap(facet, scales = "free")
  p + labs(title = title, subtitle = subtitle, x = NULL, y = NULL) + theme_ss(9) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid = element_blank())
}

# ---- utilities for group-comparison tests ---------------------------------------
n_levels <- function(v) length(unique(stats::na.omit(v)))
group_vars_of <- function(df, cats, min_lv = 2, max_lv = MAX_LEVELS) cats[vapply(cats, function(g) { k <- n_levels(df[[g]]); k >= min_lv && k <= max_lv }, logical(1))]
two_level_vars <- function(df, cats) cats[vapply(cats, function(g) n_levels(df[[g]]) == 2, logical(1))]
clean_xy <- function(df, y, g) {
  d <- data.frame(y = df[[y]], g = df[[g]], stringsAsFactors = FALSE)
  d <- d[stats::complete.cases(d), , drop = FALSE]
  d$g <- droplevels(factor(d$g)); d
}
group_sizes_str <- function(g) { t <- table(g); paste(sprintf("%s=%d", names(t), as.integer(t)), collapse = "; ") }
boxplot_group <- function(d, y_lab, g_lab, title, subtitle = NULL, ordinal = FALSE) {
  tn <- table(d$g); d$gl <- factor(sprintf("%s\n(n=%d)", short_lab(as.character(d$g), 18), tn[as.character(d$g)]), levels = sprintf("%s\n(n=%d)", short_lab(names(tn), 18), as.integer(tn)))
  ggplot(d, aes(gl, y, fill = gl)) + geom_boxplot(outlier.shape = NA, alpha = .55, width = .6, show.legend = FALSE) +
    geom_jitter(width = .15, height = if (ordinal) .08 else 0, size = 1, alpha = .45, show.legend = FALSE) +
    labs(title = title, subtitle = subtitle, x = short_lab(g_lab, 50), y = short_lab(y_lab, 50)) + theme_ss(9) +
    theme(axis.text.x = element_text(size = 7))
}

# ---- summary-row builder used by every block -------------------------------------
summ_row <- function(dataset, what, n_analyses, n_sig, n_sig_adj = NA_integer_, effect_metric = NA_character_,
                     effects = NULL, effect_label_fun = NULL, strongest = NA_character_, meaning = "p < .05") {
  ef <- if (is.null(effects)) numeric() else effects[is.finite(effects)]
  med <- if (length(ef)) stats::median(abs(ef)) else NA_real_
  data.frame(Dataset = dataset, What_It_Tests = what, N_Analyses = n_analyses,
             N_Significant_Raw = n_sig, N_Significant_Holm = n_sig_adj,
             Pct_Significant_Raw = if (n_analyses > 0) round(100 * n_sig / n_analyses, 1) else NA_real_,
             Pct_Significant_Holm = if (!is.na(n_sig_adj) && n_analyses > 0) round(100 * n_sig_adj / n_analyses, 1) else NA_real_,
             Effect_Size_Metric = effect_metric, Median_Abs_Effect = round(med, 4),
             Max_Abs_Effect = if (length(ef)) round(max(abs(ef)), 4) else NA_real_,
             Median_Effect_Magnitude = if (!is.null(effect_label_fun) && is.finite(med)) effect_label_fun(med) else NA_character_,
             Strongest_Result = strongest, Significant_Means = meaning, stringsAsFactors = FALSE)
}
register_group <- function(test_name, df) {
  need_cols <- c("Dataset", "Outcome", "Grouping", "P_Value")
  if (!all(need_cols %in% names(df)) || nrow(df) == 0) return(invisible(NULL))
  if (!"Effect" %in% names(df)) df$Effect <- NA_real_
  if (!"Effect_Type" %in% names(df)) df$Effect_Type <- NA_character_
  df$Test <- test_name
  REG$group[[length(REG$group) + 1]] <- df[, c("Test", "Dataset", "Outcome", "Grouping", "P_Value", "Effect", "Effect_Type")]
  invisible(NULL)
}

# ---- call a class method without its console chatter ------------------------------
quiet <- function(expr) {
  res <- NULL
  utils::capture.output(res <- suppressMessages(suppressWarnings(expr)))
  res
}
# run an expression, return list(value, warnings, error)
guarded <- function(expr) {
  w <- character()
  v <- tryCatch(withCallingHandlers(expr, warning = function(x) { w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning") }),
                error = function(e) structure(list(msg = conditionMessage(e)), class = "guarded_error"))
  list(value = if (inherits(v, "guarded_error")) NULL else v, warnings = unique(w),
       error = if (inherits(v, "guarded_error")) v$msg else NA_character_)
}

# ---- the test runner ------------------------------------------------------------------
is_selected <- function(id) length(ONLY) == 0 || id %in% ONLY
run_test <- function(id, title, fn) {
  if (!is_selected(id)) return(invisible(NULL))
  ctx <- new_ctx(id, title)
  say("===== ", id, "  ", title, " =====")
  t0 <- Sys.time()
  base_sinks <- sink.number()
  log_con <- file(ctx$log_file, open = "wt", encoding = "UTF-8")
  sink(log_con, split = TRUE)
  warns <- character(); status <- "OK"; err <- NA_character_; out <- NULL
  stack <- character()
  out <- tryCatch(
    withCallingHandlers(fn(ctx),
      warning = function(w) { warns <<- c(warns, conditionMessage(w)); invokeRestart("muffleWarning") },
      error = function(e) { cs <- sys.calls(); stack <<- vapply(utils::tail(cs, 12), function(x) substr(paste(deparse(x, width.cutoff = 100)[1], collapse = ""), 1, 110), "") }),
    error = function(e) { status <<- "FAILED"; err <<- conditionMessage(e); cat("\n*** ERROR in ", id, ": ", err, "\n", sep = ""); if (length(stack)) cat("Call stack (innermost last):\n", paste0("   ", stack, collapse = "\n"), "\n", sep = ""); NULL })
  fig_close(ctx)
  if (status == "OK" && !is.null(out) && !is.null(out$summary)) {
    cat("\n", paste(df_to_txt(out$summary, paste(id, title, "- SUMMARY")), collapse = "\n"), "\n", sep = "")
    if (!is.null(out$headline)) cat(paste(df_to_txt(out$headline, "Headline metrics"), collapse = "\n"), "\n", sep = "")
    cat("Figure pages written:", ctx$n_pages, "\n")
  }
  if (length(warns)) {
    cat("\n---- WARNINGS (", length(warns), " raised; unique messages with counts) ----\n", sep = "")
    tw <- sort(table(substr(warns, 1, 300)), decreasing = TRUE)
    for (i in seq_along(tw)) cat(sprintf("  [%dx] %s\n", tw[[i]], names(tw)[i]))
  }
  if (length(ctx$fig_errors)) cat("\n---- FIGURE ERRORS ----\n", paste0("  ", unique(ctx$fig_errors), collapse = "\n"), "\n", sep = "")
  while (sink.number() > base_sinks) sink()
  close(log_con)
  while (grDevices::dev.cur() > 1) grDevices::dev.off()
  secs <- round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1)

  if (status == "OK" && !is.null(out) && !is.null(out$summary)) {
    s <- out$summary
    s$Dataset <- as.character(s$Dataset)
    save_tbl(ctx, cbind(Test_ID = id, Test_Name = title, s, stringsAsFactors = FALSE), "summary", paste(title, "- summary"))
    if (!is.null(out$headline)) save_tbl(ctx, out$headline, "headline_metrics", paste(title, "- headline metrics"))
    REG$summary_rows[[id]] <- cbind(Test_ID = id, Test_Name = title, s,
                                    Status = "OK", Runtime_sec = secs, N_Tables = length(unique(ctx$tables)),
                                    N_Figure_Pages = ctx$n_pages, N_Warnings = length(warns),
                                    Output_Folder = ctx$dir, stringsAsFactors = FALSE)
  } else {
    REG$summary_rows[[id]] <- data.frame(Test_ID = id, Test_Name = title, Dataset = NA_character_, What_It_Tests = NA_character_,
                                         N_Analyses = NA, N_Significant_Raw = NA, N_Significant_Holm = NA,
                                         Pct_Significant_Raw = NA, Pct_Significant_Holm = NA, Effect_Size_Metric = NA,
                                         Median_Abs_Effect = NA, Max_Abs_Effect = NA, Median_Effect_Magnitude = NA,
                                         Strongest_Result = paste("FAILED:", err), Significant_Means = NA,
                                         Status = "FAILED", Runtime_sec = secs, N_Tables = length(unique(ctx$tables)),
                                         N_Figure_Pages = ctx$n_pages, N_Warnings = length(warns), Output_Folder = ctx$dir,
                                         stringsAsFactors = FALSE)
  }
  if (!is.na(ctx$pdf) && file.exists(ctx$pdf) && ctx$n_pages > 0) REG$fig_files <- c(REG$fig_files, ctx$pdf)
  say(id, " ", status, " in ", secs, " s | tables: ", length(unique(ctx$tables)), " | figure pages: ", ctx$n_pages,
      if (status != "OK") paste0(" | ", err) else "")
  invisible(out)
}

# ------------------------------------------------------------------------------
# 3. LOAD DATA
# ------------------------------------------------------------------------------
say("Loading data")
data_SCFs    <- read.csv(PATH_CFA, header = TRUE, check.names = FALSE, stringsAsFactors = FALSE)
data_SOrRank <- as.data.frame(read_excel(PATH_RANK), stringsAsFactors = FALSE, check.names = FALSE)
names(data_SOrRank) <- trimws(names(data_SOrRank))

# (A) CONTINUOUS: CFA factor scores + demographics (same clean-up as the original)
dat_c  <- na.omit(data_SCFs)
num_c  <- names(dat_c)[vapply(dat_c, is.numeric, logical(1))]
cat_c  <- names(dat_c)[!vapply(dat_c, is.numeric, logical(1))]
# blank strings are missing values (the original R6 classes did this silently inside their constructors)
blank_to_na <- function(x) { x <- as.character(x); x[!is.na(x) & trimws(x) == ""] <- NA_character_; x }
harmonise_case <- function(x) {                      # map spelling variants to the most frequent variant
  key <- tolower(gsub("\\s+", " ", trimws(x))); out <- x
  for (k in unique(key[!is.na(key)])) { v <- x[!is.na(key) & key == k]; out[!is.na(key) & key == k] <- names(which.max(table(v))) }
  out
}
for (v in cat_c) dat_c[[v]] <- blank_to_na(dat_c[[v]])

# (B) ORDINAL: raw Likert items.  Free-text / timestamp columns are not analysis variables.
free_text <- names(data_SOrRank)[vapply(data_SOrRank, function(x) !is.numeric(x) && n_levels(x) > MAX_LEVELS, logical(1))]
dat_r <- if (RANKED_COMPLETE_CASES_ORIGINAL) na.omit(data_SOrRank) else data_SOrRank[, setdiff(names(data_SOrRank), free_text), drop = FALSE]
num_r <- names(dat_r)[vapply(dat_r, is.numeric, logical(1))]
cat_r <- names(dat_r)[!vapply(dat_r, is.numeric, logical(1))]
for (v in cat_r) dat_r[[v]] <- blank_to_na(dat_r[[v]])
if (HARMONISE_CATEGORY_CASE) { for (v in cat_c) dat_c[[v]] <- harmonise_case(dat_c[[v]]); for (v in cat_r) dat_r[[v]] <- harmonise_case(dat_r[[v]]) }

DS_C <- "Continuous"     # CFA factor scores
DS_R <- "Ranked"         # Likert items
DATASETS <- list(
  list(label = DS_C, df = dat_c, num = num_c, cat = cat_c),
  list(label = DS_R, df = dat_r, num = num_r, cat = cat_r)
)
stopifnot(all(OUTCOMES_PERF %in% num_c), all(PREDICTORS_IEQ %in% num_c), all(MEDIATORS_IEQ %in% num_c))

# the user's R6 classes are kept for the methods that have no simple base-R equivalent
analy_SCFA          <- quiet(regrissorClass$new(dat_c))
scfa_conf_Analyzer  <- quiet(cfTestClass$new(input = dat_c, file_sep = ",", header = TRUE))

dir.create(OUT_ROOT, recursive = TRUE, showWarnings = FALSE)
say("Continuous data : N = ", nrow(dat_c), " | ", length(num_c), " numeric | ", length(cat_c), " categorical")
say("Ranked data     : N = ", nrow(dat_r), " | ", length(num_r), " numeric | ", length(cat_r), " categorical",
    " | dropped free-text/ID columns: ", paste(free_text, collapse = ", "))
say("Output folder   : ", normalizePath(OUT_ROOT, mustWork = FALSE))
if (length(ONLY)) say("Running only     : ", paste(ONLY, collapse = ", "))
if (QUICK) say("QUICK mode ON (reduced bootstraps) -- do not use for reporting")

bt <- function(x) sprintf("`%s`", x)   # back-tick variable names inside formulas

# ==============================================================================
# T01  DESCRIPTIVE STATISTICS
#      numeric summaries + normality, categorical frequencies, Likert response
#      distributions, histograms, bar charts, scatter plots by group
# ==============================================================================
test_T01 <- function(ctx) {
  num_desc <- do.call(rbind, lapply(DATASETS, function(ds) do.call(rbind, lapply(ds$num, function(v) {
    x <- ds$df[[v]]; xn <- x[!is.na(x)]
    sw <- tryCatch(stats::shapiro.test(xn), error = function(e) list(statistic = NA_real_, p.value = NA_real_))
    data.frame(Dataset = ds$label, Variable = v, N = length(xn), Missing = sum(is.na(x)),
               Mean = mean(xn), SD = stats::sd(xn), Median = stats::median(xn), IQR = stats::IQR(xn),
               Min = min(xn), Max = max(xn), Skewness = psych::skew(xn), Kurtosis = psych::kurtosi(xn),
               Shapiro_W = unname(sw$statistic), P_Shapiro = sw$p.value, stringsAsFactors = FALSE)
  }))))
  num_desc$P_Shapiro_Holm <- ave(num_desc$P_Shapiro, num_desc$Dataset, FUN = holm)
  num_desc$Non_Normal <- sig_flag(num_desc$P_Shapiro)
  save_tbl(ctx, num_desc, "numeric_descriptives", "Numeric variables: descriptives and Shapiro-Wilk normality test")

  freq <- do.call(rbind, lapply(DATASETS, function(ds) do.call(rbind, lapply(ds$cat, function(v) {
    t <- table(ds$df[[v]], useNA = "ifany")
    data.frame(Dataset = ds$label, Variable = v, Category = ifelse(is.na(names(t)), "(missing)", names(t)),
               N = as.integer(t), Percent = round(100 * as.integer(t) / sum(t), 2), stringsAsFactors = FALSE)
  }))))
  save_tbl(ctx, freq, "categorical_frequencies", "Categorical variables: frequency tables")

  lik <- do.call(rbind, lapply(num_r, function(v) {
    t <- table(dat_r[[v]]); data.frame(Variable = v, Score = names(t), N = as.integer(t), Percent = round(100 * as.integer(t) / sum(t), 2), stringsAsFactors = FALSE)
  }))
  save_tbl(ctx, lik, "likert_response_distribution", "Ranked items: response distribution (1-5)")

  miss <- do.call(rbind, lapply(DATASETS, function(ds) data.frame(Dataset = ds$label, Variable = names(ds$df), Missing = colSums(is.na(ds$df)), Percent_Missing = round(100 * colMeans(is.na(ds$df)), 2), row.names = NULL)))
  save_tbl(ctx, miss[miss$Missing > 0, ], "missing_values", "Variables with missing values")

  # ---- figures --------------------------------------------------------------
  fig_open(ctx)
  h40 <- lab_map(num_c, 40); hd <- data.frame(Variable = factor(rep(unname(h40), each = nrow(dat_c)), levels = unname(h40)), Value = unname(unlist(dat_c[num_c])))
  fig_add(ctx, ggplot(hd, aes(Value)) + geom_histogram(aes(y = after_stat(density)), bins = 20, fill = "#4C78A8", colour = "white") +
            geom_density(colour = "#E45756", linewidth = .7) + facet_wrap(~Variable, scales = "free", ncol = 3) +
            labs(title = "Continuous factor scores: distributions", subtitle = paste0("N = ", nrow(dat_c)), x = NULL, y = "Density") + theme_ss(9))
  for (ch in split(num_r, ceiling(seq_along(num_r) / 12))) {
    ld <- lik[lik$Variable %in% ch, ]; l45 <- lab_map(ch, 45); ld$Variable <- factor(l45[ld$Variable], levels = unname(l45))
    fig_add(ctx, ggplot(ld, aes(Score, N)) + geom_col(fill = "#F58518") + facet_wrap(~Variable, ncol = 4) +
              labs(title = "Ranked (Likert) items: response counts", x = "Score", y = "Count") + theme_ss(8) + theme(strip.text = element_text(size = 6.5)))
  }
  for (ds in DATASETS) {
    fr <- freq[freq$Dataset == ds$label, ]
    for (ch in split(ds$cat, ceiling(seq_along(ds$cat) / 6))) {
      fd <- fr[fr$Variable %in% ch, ]
      fd$key <- reorder(paste(fd$Variable, fd$Category, sep = "___"), fd$N)
      f45 <- lab_map(ch, 45); fd$Variable <- factor(f45[fd$Variable], levels = unname(f45))
      fig_add(ctx, ggplot(fd, aes(N, key)) + geom_col(fill = "#54A24B") + facet_wrap(~Variable, scales = "free_y", ncol = 2) +
                scale_y_discrete(labels = function(x) short_lab(sub("^.*___", "", x), 32)) +
                labs(title = paste0("Categorical variables (", ds$label, " dataset)"), x = "Count", y = NULL) + theme_ss(8) + theme(strip.text = element_text(size = 7)))
    }
  }
  pairs_n <- utils::combn(num_c, 2, simplify = FALSE)
  for (pr in pairs_n) for (g in cat_c) {
    d <- data.frame(x = dat_c[[pr[1]]], y = dat_c[[pr[2]]], g = short_lab(dat_c[[g]], 26))
    big <- names(which(table(d$g) >= 3))
    fig_add(ctx, ggplot(d, aes(x, y, colour = g)) + geom_point(alpha = .65, size = 1.3) +
              geom_smooth(data = d[d$g %in% big, ], method = "lm", formula = y ~ x, se = FALSE, linewidth = .5) +
              labs(title = paste0(short_lab(pr[2], 45), "  vs  ", short_lab(pr[1], 45)), subtitle = paste("coloured by", short_lab(g, 60)),
                   x = short_lab(pr[1], 45), y = short_lab(pr[2], 45), colour = NULL) + theme_ss(9) + guides(colour = guide_legend(nrow = 3)))
  }
  fig_close(ctx)

  # ---- summary ----------------------------------------------------------------
  skew_lab <- function(m) ifelse(m < .5, "Approximately symmetric", ifelse(m < 1, "Moderate skew", "High skew"))
  sm <- do.call(rbind, lapply(split(num_desc, num_desc$Dataset), function(d) {
    top <- d[which.max(abs(d$Skewness)), ]
    summ_row(d$Dataset[1], "Univariate description and Shapiro-Wilk normality test of every numeric variable",
             nrow(d), sum(d$Non_Normal), sum(sig_flag(d$P_Shapiro_Holm)), "|Skewness|", d$Skewness, skew_lab,
             sprintf("%s (skew = %.2f)", top$Variable, top$Skewness), "Shapiro-Wilk p < .05 (departure from normality)")
  }))
  list(summary = sm,
       headline = kv_table(list(`Continuous dataset N` = nrow(dat_c), `Ranked dataset N` = nrow(dat_r),
                                `Numeric variables (continuous / ranked)` = paste(length(num_c), "/", length(num_r)),
                                `Categorical variables (continuous / ranked)` = paste(length(cat_c), "/", length(cat_r)),
                                `Free-text columns dropped from ranked data` = paste(free_text, collapse = "; "),
                                `Figure pages` = ctx$n_pages)))
}

# ==============================================================================
# T02  PEARSON CORRELATION   (continuous factor scores, all pairs)
# ==============================================================================
test_T02 <- function(ctx) {
  prs <- utils::combn(num_c, 2, simplify = FALSE)
  tab <- do.call(rbind, lapply(prs, function(p) {
    ct <- stats::cor.test(dat_c[[p[1]]], dat_c[[p[2]]], method = "pearson")
    data.frame(Var1 = p[1], Var2 = p[2], N = sum(stats::complete.cases(dat_c[p])), r = unname(ct$estimate),
               R2 = unname(ct$estimate)^2, t = unname(ct$statistic), df = unname(ct$parameter),
               CI_Low = ct$conf.int[1], CI_High = ct$conf.int[2], P_Value = ct$p.value, stringsAsFactors = FALSE)
  }))
  tab$P_Holm <- holm(tab$P_Value); tab$Significant <- sig_flag(tab$P_Value); tab$Significant_Holm <- sig_flag(tab$P_Holm)
  tab$Strength <- interp_r(tab$r); tab$Collinearity_Flag <- abs(tab$r) >= .80
  save_tbl(ctx, tab, "pairwise_correlations", "Pearson correlations for every variable pair")

  mk <- function(col) { m <- matrix(NA_real_, length(num_c), length(num_c), dimnames = list(num_c, num_c)); diag(m) <- if (col == "r") 1 else NA
    for (i in seq_len(nrow(tab))) { m[tab$Var1[i], tab$Var2[i]] <- m[tab$Var2[i], tab$Var1[i]] <- tab[[col]][i] }; m }
  save_tbl(ctx, mat_to_df(mk("r")), "matrix_r", "Correlation matrix (r)")
  save_tbl(ctx, mat_to_df(mk("P_Value")), "matrix_p", "Correlation matrix: raw p-values")
  save_tbl(ctx, mat_to_df(mk("P_Holm")), "matrix_p_holm", "Correlation matrix: Holm-adjusted p-values")

  fig_open(ctx)
  rm_ <- mk("r"); ph <- mk("P_Holm")
  long <- expand.grid(V1 = num_c, V2 = num_c, stringsAsFactors = FALSE)
  long$r <- mapply(function(a, b) rm_[a, b], long$V1, long$V2)
  long$lab <- mapply(function(a, b) if (a == b) "1" else sprintf("%.2f%s", rm_[a, b], ifelse(is.na(ph[a, b]), "", ifelse(ph[a, b] < .05, "*", ""))), long$V1, long$V2)
  lm44 <- lab_map(num_c, 44); long$V1 <- factor(lm44[long$V1], levels = unname(lm44)); long$V2 <- factor(lm44[long$V2], levels = rev(unname(lm44)))
  fig_add(ctx, gg_heat(long, "V1", "V2", "r", "lab", "Pearson correlation matrix", "* = Holm-adjusted p < .05", "r", midpoint = 0, limits = c(-1, 1), text_size = 4))
  fig_add(ctx, function() {
    panel.cor <- function(x, y, ...) { usr <- par("usr"); on.exit(par(usr = usr)); par(usr = c(0, 1, 0, 1)); r <- cor(x, y)
      text(.5, .5, sprintf("r = %.2f", r), cex = 1.4 * max(.6, abs(r)), col = if (r < 0) "#B2182B" else "#2166AC") }
    panel.hist <- function(x, ...) { usr <- par("usr"); on.exit(par(usr = usr)); par(usr = c(usr[1:2], 0, 1.5)); h <- hist(x, plot = FALSE); rect(h$breaks[-length(h$breaks)], 0, h$breaks[-1], h$counts / max(h$counts), col = "#4C78A8", border = "white") }
    d <- dat_c[num_c]; names(d) <- short_lab(num_c, 22)
    pairs(d, upper.panel = panel.cor, lower.panel = function(x, y, ...) { points(x, y, pch = 16, cex = .5, col = "#00000055"); abline(lm(y ~ x), col = "#E45756", lwd = 1.5) },
          diag.panel = panel.hist, main = "Scatter-plot matrix of the continuous factor scores", cex.labels = .8)
  })
  fig_close(ctx)

  top <- tab[which.max(abs(tab$r)), ]
  list(summary = summ_row(DS_C, "Linear association between every pair of continuous factor scores", nrow(tab), sum(tab$Significant),
                          sum(tab$Significant_Holm), "r (Pearson)", tab$r, interp_r,
                          sprintf("%s ~ %s (r = %.2f)", short_lab(top$Var1, 30), short_lab(top$Var2, 30), top$r), "Pearson correlation different from zero"),
       headline = kv_table(list(`Variable pairs` = nrow(tab), `Pairs with |r| >= .80 (collinearity flag)` = sum(tab$Collinearity_Flag),
                                `Range of r` = paste(round(range(tab$r), 3), collapse = " to "))))
}

# ==============================================================================
# T03  MULTIPLE LINEAR REGRESSION (OLS)
#      every continuous score as outcome; predictor sets of size 1, 2, 3 and
#      the full model (all other 5 scores).  Effect sizes: R2 (= eta2), omega2.
# ==============================================================================
test_T03 <- function(ctx) {
  mods <- list(); cfs <- list(); full_fits <- list(); id <- 0
  for (y in num_c) {
    others <- setdiff(num_c, y)
    sets <- c(lapply(others, identity), utils::combn(others, 2, simplify = FALSE), utils::combn(others, 3, simplify = FALSE), list(others))
    for (xs in sets) {
      id <- id + 1; k <- length(xs)
      fit <- stats::lm(stats::reformulate(bt(xs), bt(y)), data = dat_c)
      s <- summary(fit); a <- stats::anova(fit)
      ss_res <- a["Residuals", "Sum Sq"]; ss_tot <- sum(a[, "Sum Sq"]); ss_reg <- ss_tot - ss_res; ms_res <- a["Residuals", "Mean Sq"]
      fs <- s$fstatistic
      mods[[id]] <- data.frame(Model_ID = sprintf("M%03d", id), Model_Type = if (k == 5) "Full (5 predictors)" else c("Simple", "Multiple-2", "Multiple-3")[k],
                               Outcome = y, Predictors = paste(xs, collapse = " + "), K = k, N = stats::nobs(fit),
                               R2 = s$r.squared, Adj_R2 = s$adj.r.squared, F = unname(fs[1]), df1 = unname(fs[2]), df2 = unname(fs[3]),
                               P_Value = stats::pf(fs[1], fs[2], fs[3], lower.tail = FALSE),
                               Eta2 = ss_reg / ss_tot, Omega2 = max(0, (ss_reg - k * ms_res) / (ss_tot + ms_res)),
                               RMSE = s$sigma, AIC = stats::AIC(fit), BIC = stats::BIC(fit),
                               Max_VIF = if (k > 1) max(car::vif(fit)) else NA_real_,
                               P_Shapiro_Residuals = tryCatch(stats::shapiro.test(stats::resid(fit))$p.value, error = function(e) NA_real_),
                               P_Breusch_Pagan = tryCatch(lmtest::bptest(fit)$p.value, error = function(e) NA_real_), stringsAsFactors = FALSE)
      cm <- s$coefficients; ci <- stats::confint(fit); tn <- rownames(cm)
      sd_ratio <- ifelse(tn %in% names(dat_c), vapply(tn, function(t) if (t %in% names(dat_c)) stats::sd(dat_c[[t]]) else NA_real_, 0) / stats::sd(dat_c[[y]]), NA_real_)
      cfs[[id]] <- data.frame(Model_ID = sprintf("M%03d", id), Outcome = y, Term = tn, B = cm[, 1], SE = cm[, 2], t = cm[, 3], P_Value = cm[, 4],
                              CI_Low = ci[, 1], CI_High = ci[, 2], Beta_Std = cm[, 1] * sd_ratio, Beta_CI_Low = ci[, 1] * sd_ratio, Beta_CI_High = ci[, 2] * sd_ratio, row.names = NULL, stringsAsFactors = FALSE)
      if (k == 5) full_fits[[y]] <- fit
    }
  }
  m <- do.call(rbind, mods); cf <- do.call(rbind, cfs)
  m$P_Holm <- holm(m$P_Value); m$Significant <- sig_flag(m$P_Value); m$Significant_Holm <- sig_flag(m$P_Holm)
  m$R2_Magnitude <- interp_R2(m$R2)
  cf$P_Holm <- ave(cf$P_Value, cf$Model_ID, FUN = holm)
  save_tbl(ctx, m, "model_fit", "OLS models: fit statistics and effect sizes")
  save_tbl(ctx, cf, "coefficients", "OLS models: coefficients (B, standardized beta, 95% CI)")
  best <- do.call(rbind, lapply(split(m, m$Outcome), function(d) rbind(
    cbind(Criterion = "Lowest AIC", d[which.min(d$AIC), c("Outcome", "Model_ID", "Model_Type", "Predictors", "R2", "Adj_R2", "AIC", "BIC")]),
    cbind(Criterion = "Highest adjusted R2", d[which.max(d$Adj_R2), c("Outcome", "Model_ID", "Model_Type", "Predictors", "R2", "Adj_R2", "AIC", "BIC")]))))
  save_tbl(ctx, best, "best_models_by_outcome", "Best model per outcome (AIC and adjusted R2)")
  by_type <- do.call(rbind, lapply(split(m, list(m$Outcome, m$Model_Type), drop = TRUE), function(d)
    data.frame(Outcome = d$Outcome[1], Model_Type = d$Model_Type[1], N_Models = nrow(d), Max_R2 = max(d$R2), Median_R2 = stats::median(d$R2), Max_Adj_R2 = max(d$Adj_R2), row.names = NULL)))
  save_tbl(ctx, by_type, "r2_by_model_size", "R2 by outcome and number of predictors")

  fig_open(ctx)
  for (pr in utils::combn(num_c, 2, simplify = FALSE)) {
    f <- stats::lm(stats::reformulate(bt(pr[2]), bt(pr[1])), data = dat_c); s <- summary(f)
    fig_add(ctx, ggplot(dat_c, aes(.data[[pr[2]]], .data[[pr[1]]])) + geom_point(alpha = .55, colour = "#4C78A8") + geom_smooth(method = "lm", formula = y ~ x, colour = "#E45756", fill = "#E4575633") +
              labs(title = "Simple linear regression", subtitle = sprintf("R² = %.3f | slope = %.3f | p = %s", s$r.squared, s$coefficients[2, 1], fmt_p(s$coefficients[2, 4])),
                   x = short_lab(pr[2], 55), y = short_lab(pr[1], 55)) + theme_ss(10))
  }
  for (y in names(full_fits)) fig_add(ctx, local({ f <- full_fits[[y]]; yy <- y
    function() { op <- par(mfrow = c(2, 2), oma = c(0, 0, 3, 0)); on.exit(par(op)); plot(f, which = c(1, 2, 3, 5), pch = 16, col = "#4C78A8AA")
      mtext(paste("Full OLS model diagnostics -", short_lab(yy, 60)), outer = TRUE, font = 2) } }))
  fb <- cf[cf$Model_ID %in% m$Model_ID[m$K == 5] & cf$Term != "(Intercept)", ]
  fb$Term <- short_lab(fb$Term, 38); fb$Outcome <- short_lab(fb$Outcome, 38)
  fig_add(ctx, ggplot(fb, aes(Beta_Std, Term)) + geom_vline(xintercept = 0, linetype = 2, colour = "grey50") +
            geom_linerange(aes(xmin = Beta_CI_Low, xmax = Beta_CI_High), orientation = "y") + geom_point(aes(colour = P_Value < .05), size = 2) +
            scale_colour_manual(values = c(`TRUE` = "#E45756", `FALSE` = "grey40"), name = "p < .05") + facet_wrap(~Outcome, ncol = 2, scales = "free_y") +
            labs(title = "Full models: standardized coefficients with 95% CI", x = "Standardized beta", y = NULL) + theme_ss(8))
  fig_add(ctx, ggplot(m, aes(Model_Type, R2)) + geom_boxplot(outlier.shape = NA, fill = "#4C78A833") + geom_jitter(aes(colour = Outcome), width = .15, size = 1.6) +
            labs(title = "Explained variance by model size", x = NULL, y = "R²") + theme_ss(9) + guides(colour = guide_legend(nrow = 3)))
  fig_close(ctx)

  bm <- m[which.max(m$Adj_R2), ]
  list(summary = summ_row(DS_C, "Overall F-test of every OLS model (simple, 2-, 3-predictor and full)", nrow(m), sum(m$Significant), sum(m$Significant_Holm),
                          "R2 (= eta2)", m$R2, interp_R2, sprintf("%s ~ %s (adj. R2 = %.3f)", bm$Outcome, short_lab(bm$Predictors, 60), bm$Adj_R2), "Model explains more variance than an intercept-only model"),
       headline = kv_table(list(`Models fitted` = nrow(m), `Outcomes` = length(num_c), `Max VIF over all models` = round(max(m$Max_VIF, na.rm = TRUE), 2),
                                `Models with non-normal residuals (Shapiro p<.05)` = sum(sig_flag(m$P_Shapiro_Residuals)),
                                `Models with heteroscedasticity (Breusch-Pagan p<.05)` = sum(sig_flag(m$P_Breusch_Pagan)),
                                Note = "Model p-values overlap (nested, same data) -- counts describe the model set, they are not independent tests")))
}

# ==============================================================================
# T04  ANCOVA / REGRESSION WITH DEMOGRAPHIC COVARIATES AND INTERACTIONS
#      outcome ~ all other scores  (+ demographic)  [ + predictor x demographic ]
# ==============================================================================
test_T04 <- function(ctx) {
  cov_sets <- c(as.list(cat_c), list(ANCOVA_BLOCK[ANCOVA_BLOCK %in% cat_c]))
  rows <- list(); cfs <- list()
  for (y in num_c) {
    xs <- setdiff(num_c, y)
    for (cv in cov_sets) {
      d <- dat_c[, c(y, xs, cv), drop = FALSE]; d <- d[stats::complete.cases(d), , drop = FALSE]; d[cv] <- lapply(d[cv], factor)   # nested models must share rows
      base <- stats::lm(stats::reformulate(bt(xs), bt(y)), data = d)
      add  <- stats::lm(stats::reformulate(c(bt(xs), bt(cv)), bt(y)), data = d)
      ia   <- unlist(lapply(xs, function(x) paste0(bt(x), ":", bt(cv))))
      int  <- stats::lm(stats::reformulate(c(bt(xs), bt(cv), ia), bt(y)), data = d)
      a1 <- stats::anova(base, add); a2 <- stats::anova(add, int)
      ss_c <- a1$`Sum of Sq`[2]; rss_a <- a1$RSS[2]
      ok2 <- !is.na(a2$Df[2]) && a2$Df[2] > 0
      rows[[length(rows) + 1]] <- data.frame(
        Outcome = y, Covariate = paste(cv, collapse = " + "), N_Levels = paste(vapply(cv, function(c) nlevels(d[[c]]), 1L), collapse = "+"),
        N = nrow(d), Min_Group_N = min(unlist(lapply(cv, function(c) min(table(d[[c]]))))),
        R2_Base = summary(base)$r.squared, R2_ANCOVA = summary(add)$r.squared, Adj_R2_ANCOVA = summary(add)$adj.r.squared,
        Delta_R2 = summary(add)$r.squared - summary(base)$r.squared,
        F_Covariate = a1$F[2], df1_Covariate = a1$Df[2], df2_Covariate = a1$Res.Df[2], P_Covariate = a1$`Pr(>F)`[2],
        Partial_Eta2 = ss_c / (ss_c + rss_a),
        R2_Interaction_Model = summary(int)$r.squared, Delta_R2_Interaction = summary(int)$r.squared - summary(add)$r.squared,
        F_Interaction = if (ok2) a2$F[2] else NA_real_, df1_Interaction = if (ok2) a2$Df[2] else NA_real_,
        df2_Interaction = if (ok2) a2$Res.Df[2] else NA_real_, P_Interaction = if (ok2) a2$`Pr(>F)`[2] else NA_real_,
        Aliased_Terms_Interaction = sum(is.na(stats::coef(int))), stringsAsFactors = FALSE)
      cm <- summary(add)$coefficients
      cfs[[length(cfs) + 1]] <- data.frame(Outcome = y, Covariate = paste(cv, collapse = " + "), Term = rownames(cm),
        Term_Type = ifelse(rownames(cm) == "(Intercept)", "Intercept", ifelse(rownames(cm) %in% xs, "Predictor", "Covariate contrast")),
        B = cm[, 1], SE = cm[, 2], t = cm[, 3], P_Value = cm[, 4], row.names = NULL, stringsAsFactors = FALSE)
    }
  }
  r <- do.call(rbind, rows); cf <- do.call(rbind, cfs)
  r$P_Covariate_Holm <- holm(r$P_Covariate); r$P_Interaction_Holm <- holm(r$P_Interaction)
  r$Sig_Covariate <- sig_flag(r$P_Covariate); r$Sig_Covariate_Holm <- sig_flag(r$P_Covariate_Holm)
  r$Sig_Interaction <- sig_flag(r$P_Interaction); r$Sig_Interaction_Holm <- sig_flag(r$P_Interaction_Holm)
  r$Small_Group_Flag <- r$Min_Group_N < SMALL_GROUP_N
  r$Effect_Magnitude <- interp_R2(r$Partial_Eta2)
  save_tbl(ctx, r, "covariate_models", "ANCOVA: covariate main effect and predictor x covariate interaction (nested F-tests)")
  save_tbl(ctx, cf, "coefficients", "ANCOVA: coefficients of the additive models")
  REG$res$T04 <- r

  single <- r[r$Covariate %in% cat_c, ]
  register_group("ANCOVA (adjusted covariate effect)", data.frame(Dataset = DS_C, Outcome = single$Outcome, Grouping = single$Covariate,
                                                                P_Value = single$P_Covariate, Effect = single$Partial_Eta2, Effect_Type = "partial eta2"))
  fig_open(ctx)
  for (y in num_c) {
    d <- r[r$Outcome == y & r$Covariate %in% cat_c, ]
    lg <- rbind(data.frame(Covariate = d$Covariate, Effect = "Covariate main effect (partial eta²)", Value = d$Partial_Eta2, Sig = d$Sig_Covariate_Holm, Raw = d$Sig_Covariate),
                data.frame(Covariate = d$Covariate, Effect = "Predictor x covariate interaction (ΔR²)", Value = d$Delta_R2_Interaction, Sig = d$Sig_Interaction_Holm, Raw = d$Sig_Interaction))
    lg$Covariate <- short_lab(lg$Covariate, 40); lg$Status <- ifelse(lg$Sig, "Holm p < .05", ifelse(lg$Raw, "raw p < .05 only", "n.s."))
    fig_add(ctx, ggplot(lg, aes(reorder(Covariate, Value), Value, fill = Status)) + geom_col() + coord_flip() + facet_wrap(~Effect, scales = "free_x") +
              scale_fill_manual(values = c(`Holm p < .05` = "#E45756", `raw p < .05 only` = "#F2A65A", `n.s.` = "grey70")) +
              labs(title = paste("ANCOVA covariate effects on", short_lab(y, 60)), subtitle = "Adjusted for the other five factor scores", x = NULL, y = NULL, fill = NULL) + theme_ss(8))
  }
  fig_close(ctx)

  tp <- single[which.max(single$Partial_Eta2), ]
  sm <- rbind(summ_row(DS_C, "Adjusted main effect of each demographic covariate (nested F-test)", nrow(single), sum(single$Sig_Covariate), sum(single$Sig_Covariate_Holm),
                       "partial eta2", single$Partial_Eta2, interp_R2, sprintf("%s ~ %s (partial eta2 = %.3f)", tp$Outcome, short_lab(tp$Covariate, 35), tp$Partial_Eta2), "Demographic explains outcome variance beyond the other five scores"),
              summ_row(DS_C, "Predictor x demographic interaction (nested F-test)", sum(!is.na(single$P_Interaction)), sum(single$Sig_Interaction, na.rm = TRUE), sum(single$Sig_Interaction_Holm, na.rm = TRUE),
                       "Delta R2 (interaction)", single$Delta_R2_Interaction, interp_R2, NA_character_, "Slopes differ across demographic groups"))
  list(summary = sm, headline = kv_table(list(`Outcomes x covariates` = nrow(single), `Covariates with a group of n < 5` = sum(single$Small_Group_Flag),
                                             `Interaction models with aliased (rank-deficient) terms` = sum(single$Aliased_Terms_Interaction > 0),
                                             Note = "Groups with very small n make dummy-variable tests fragile; see Small_Group_Flag")))
}

# ------------------------------------------------------------------------------
# helpers shared by the group-comparison tests T05 - T10
# ------------------------------------------------------------------------------
holm_by <- function(p, by) ave(p, by, FUN = holm)
heat_group <- function(df, fill, title, fill_lab, praw = "P_Value", padj = "P_Holm", subtitle = NULL, midpoint = NULL) {
  df$lab <- ifelse(sig_flag(df[[padj]]), "**", ifelse(sig_flag(df[[praw]]), "*", ""))
  ol <- lab_map(unique(df$Outcome), 34); gl <- lab_map(unique(df$Grouping), 30)
  df$Outcome_s  <- factor(ol[df$Outcome], levels = rev(unname(ol)))
  df$Grouping_s <- factor(gl[df$Grouping], levels = unname(gl))
  gg_heat(df, "Grouping_s", "Outcome_s", fill, "lab", title, subtitle %||% "*  raw p < .05     **  Holm-adjusted p < .05", fill_lab, midpoint = midpoint, text_size = 4)
}
stack_group <- function(d, title, subtitle, xlab) {
  tn <- table(d$g); d$gl <- factor(sprintf("%s\n(n=%d)", short_lab(as.character(d$g), 18), tn[as.character(d$g)]), levels = sprintf("%s\n(n=%d)", short_lab(names(tn), 18), as.integer(tn)))
  ggplot(d, aes(gl, fill = factor(y))) + geom_bar(position = "fill", colour = "white", linewidth = .2) +
    scale_fill_brewer(palette = "RdYlBu", direction = -1, name = "Score") + scale_y_continuous(labels = scales::percent) +
    labs(title = title, subtitle = subtitle, x = short_lab(xlab, 50), y = "Share of responses") + theme_ss(9) + theme(axis.text.x = element_text(size = 7))
}
ecdf_group <- function(d, title, subtitle, xlab) {
  ggplot(d, aes(y, colour = g)) + stat_ecdf(geom = "step", linewidth = .8) +
    labs(title = title, subtitle = subtitle, x = short_lab(xlab, 60), y = "Empirical CDF", colour = NULL) + theme_ss(9) + guides(colour = guide_legend(nrow = 3))
}
forest_effect <- function(df, effect, lo = NULL, hi = NULL, title, xlab) {
  df$lab <- make.unique(paste(short_lab(df$Outcome, 30), "|", short_lab(df$Grouping, 22)), sep = " #")
  df$lab <- factor(df$lab, levels = df$lab[order(df[[effect]])])
  p <- ggplot(df, aes(.data[[effect]], lab)) + geom_vline(xintercept = 0, linetype = 2, colour = "grey50")
  if (!is.null(lo)) p <- p + geom_linerange(aes(xmin = .data[[lo]], xmax = .data[[hi]]), orientation = "y", colour = "grey40")
  p + geom_point(aes(colour = sig_flag(P_Holm)), size = 2) + scale_colour_manual(values = c(`TRUE` = "#E45756", `FALSE` = "grey40"), name = "Holm p < .05") +
    labs(title = title, x = xlab, y = NULL) + theme_ss(7)
}

# ==============================================================================
# T05  INDEPENDENT-SAMPLES t-TEST  (Welch primary, Student shown)
#      continuous factor scores  x  two-level demographic variables
# ==============================================================================
test_T05 <- function(ctx) {
  rows <- list(); dl <- list()
  for (g in two_level_vars(dat_c, cat_c)) for (y in num_c) {
    d <- clean_xy(dat_c, y, g); lv <- levels(d$g)
    x1 <- d$y[d$g == lv[1]]; x2 <- d$y[d$g == lv[2]]; n1 <- length(x1); n2 <- length(x2)
    w <- stats::t.test(x1, x2, var.equal = FALSE); s <- stats::t.test(x1, x2, var.equal = TRUE)
    lev <- car::leveneTest(y ~ g, data = d)
    sp <- sqrt(((n1 - 1) * stats::var(x1) + (n2 - 1) * stats::var(x2)) / (n1 + n2 - 2)); dv <- (mean(x1) - mean(x2)) / sp
    J <- 1 - 3 / (4 * (n1 + n2 - 2) - 1); gv <- dv * J; se_g <- sqrt((n1 + n2) / (n1 * n2) + gv^2 / (2 * (n1 + n2)))
    shp <- function(x) tryCatch(stats::shapiro.test(x)$p.value, error = function(e) NA_real_)
    rows[[length(rows) + 1]] <- data.frame(Dataset = DS_C, Outcome = y, Grouping = g, Group1 = lv[1], Group2 = lv[2], N1 = n1, N2 = n2,
      Mean1 = mean(x1), Mean2 = mean(x2), SD1 = stats::sd(x1), SD2 = stats::sd(x2), Mean_Diff = mean(x1) - mean(x2),
      Welch_t = unname(w$statistic), Welch_df = unname(w$parameter), P_Value = w$p.value, CI_Low = w$conf.int[1], CI_High = w$conf.int[2],
      Student_t = unname(s$statistic), Student_df = unname(s$parameter), P_Student = s$p.value, P_Levene = lev$`Pr(>F)`[1],
      Cohen_d = dv, Hedges_g = gv, g_CI_Low = gv - 1.96 * se_g, g_CI_High = gv + 1.96 * se_g, Effect_Magnitude = interp_d(gv),
      Unequal_Variances = sig_flag(lev$`Pr(>F)`[1]), Non_Normal_Any_Group = sig_flag(shp(x1)) | sig_flag(shp(x2)),
      Small_Group_Flag = min(n1, n2) < SMALL_GROUP_N, stringsAsFactors = FALSE)
    dl[[length(dl) + 1]] <- d
  }
  r <- do.call(rbind, rows)
  r$P_Holm <- holm(r$P_Value); r$Significant <- sig_flag(r$P_Value); r$Significant_Holm <- sig_flag(r$P_Holm)
  save_tbl(ctx, r, "ttest_results", "Independent t-tests (Group1 - Group2; Welch primary)")
  register_group("Independent t-test (Welch)", data.frame(r[, c("Dataset", "Outcome", "Grouping", "P_Value")], Effect = r$Hedges_g, Effect_Type = "Hedges g"))
  fig_open(ctx)
  fig_add(ctx, forest_effect(r, "Hedges_g", "g_CI_Low", "g_CI_High", "Standardized mean difference (Hedges g, Group1 - Group2) with 95% CI", "Hedges g"))
  ord <- order(r$P_Value)
  for (i in ord) fig_add(ctx, boxplot_group(dl[[i]], r$Outcome[i], r$Grouping[i], paste0(short_lab(r$Outcome[i], 55), " by ", short_lab(r$Grouping[i], 40)),
                                           sprintf("Welch t(%.1f) = %.2f, p = %s | Hedges g = %.2f (%s) | Levene p = %s", r$Welch_df[i], r$Welch_t[i], fmt_p(r$P_Value[i]), r$Hedges_g[i], r$Effect_Magnitude[i], fmt_p(r$P_Levene[i]))))
  fig_close(ctx)
  top <- r[which.max(abs(r$Hedges_g)), ]
  list(summary = summ_row(DS_C, "Difference in group means (Welch) for every score x two-level demographic", nrow(r), sum(r$Significant), sum(r$Significant_Holm),
                          "Hedges g (signed; abs. value summarised)", r$Hedges_g, interp_d, sprintf("%s by %s (g = %.2f, p = %s)", short_lab(top$Outcome, 30), top$Grouping, top$Hedges_g, fmt_p(top$P_Value)), "Group means differ"),
       headline = kv_table(list(`Tests` = nrow(r), `Two-level grouping variables` = paste(unique(r$Grouping), collapse = "; "),
                                `Tests with unequal variances (Levene p<.05)` = sum(r$Unequal_Variances), `Tests with a non-normal group (Shapiro p<.05)` = sum(r$Non_Normal_Any_Group),
                                `Welch and Student disagree at alpha=.05` = sum(sig_flag(r$P_Value) != sig_flag(r$P_Student)))))
}

# ==============================================================================
# T06  MANN-WHITNEY U TEST   (two-level demographics; both datasets)
# ==============================================================================
test_T06 <- function(ctx) {
  rows <- list(); dl <- list()
  for (ds in DATASETS) for (g in two_level_vars(ds$df, ds$cat)) for (y in ds$num) {
    d <- clean_xy(ds$df, y, g); lv <- levels(d$g)
    if (nlevels(d$g) != 2) next
    x1 <- d$y[d$g == lv[1]]; x2 <- d$y[d$g == lv[2]]; n1 <- length(x1); n2 <- length(x2)
    w <- stats::wilcox.test(x1, x2, exact = FALSE, correct = TRUE); U <- unname(w$statistic)
    z <- stats::qnorm(pmax(w$p.value, 1e-300) / 2, lower.tail = FALSE) * sign(U - n1 * n2 / 2)
    rows[[length(rows) + 1]] <- data.frame(Dataset = ds$label, Outcome = y, Grouping = g, Group1 = lv[1], Group2 = lv[2], N1 = n1, N2 = n2,
      Median1 = stats::median(x1), Median2 = stats::median(x2), IQR1 = stats::IQR(x1), IQR2 = stats::IQR(x2),
      U = U, Z = z, P_Value = w$p.value, Rank_Biserial_r = 2 * U / (n1 * n2) - 1, Prob_Superiority = U / (n1 * n2), r_Z = z / sqrt(n1 + n2),
      Effect_Magnitude = interp_r(2 * U / (n1 * n2) - 1), Small_Group_Flag = min(n1, n2) < SMALL_GROUP_N, stringsAsFactors = FALSE)
    d$ds <- ds$label; dl[[length(dl) + 1]] <- d
  }
  r <- do.call(rbind, rows)
  r$P_Holm <- holm_by(r$P_Value, r$Dataset); r$Significant <- sig_flag(r$P_Value); r$Significant_Holm <- sig_flag(r$P_Holm)
  save_tbl(ctx, r, "mann_whitney_results", "Mann-Whitney U tests (Group1 vs Group2; r > 0 = Group1 tends higher)")
  register_group("Mann-Whitney U", data.frame(r[, c("Dataset", "Outcome", "Grouping", "P_Value")], Effect = r$Rank_Biserial_r, Effect_Type = "rank-biserial r"))
  fig_open(ctx)
  for (ds in DATASETS) { k <- r$Dataset == ds$label
    if (any(k)) fig_add(ctx, forest_effect(r[k, ], "Rank_Biserial_r", NULL, NULL, paste0("Rank-biserial correlation (", ds$label, " dataset; Group1 vs Group2)"), "Rank-biserial r")) }
  for (i in order(r$P_Value)) {
    ord <- r$Dataset[i] == DS_R
    ttl <- paste0(short_lab(r$Outcome[i], 55), " by ", short_lab(r$Grouping[i], 40)); sub <- sprintf("[%s] U = %.0f, z = %.2f, p = %s | rank-biserial r = %.2f (%s)", r$Dataset[i], r$U[i], r$Z[i], fmt_p(r$P_Value[i]), r$Rank_Biserial_r[i], r$Effect_Magnitude[i])
    fig_add(ctx, if (ord) stack_group(dl[[i]], ttl, sub, r$Grouping[i]) else boxplot_group(dl[[i]], r$Outcome[i], r$Grouping[i], ttl, sub))
  }
  fig_close(ctx)
  sm <- do.call(rbind, lapply(split(r, r$Dataset), function(d) { top <- d[which.max(abs(d$Rank_Biserial_r)), ]
    summ_row(d$Dataset[1], "Distribution shift between two groups (rank-based) for every variable x two-level demographic", nrow(d), sum(d$Significant), sum(d$Significant_Holm),
             "Rank-biserial r (signed; abs. value summarised)", d$Rank_Biserial_r, interp_r, sprintf("%s by %s (r = %.2f, p = %s)", short_lab(top$Outcome, 30), top$Grouping, top$Rank_Biserial_r, fmt_p(top$P_Value)), "Group distributions differ in location") }))
  list(summary = sm, headline = kv_table(list(`Tests` = nrow(r), `Grouping variables` = paste(unique(r$Grouping), collapse = "; "),
                                             Note = "Normal approximation with continuity correction (ties present in Likert data)")))
}

# ==============================================================================
# T07  KOLMOGOROV-SMIRNOV TWO-SAMPLE TEST   (two-level demographics; both datasets)
# ==============================================================================
test_T07 <- function(ctx) {
  rows <- list(); dl <- list()
  for (ds in DATASETS) for (g in two_level_vars(ds$df, ds$cat)) for (y in ds$num) {
    d <- clean_xy(ds$df, y, g); lv <- levels(d$g)
    if (nlevels(d$g) != 2) next
    x1 <- d$y[d$g == lv[1]]; x2 <- d$y[d$g == lv[2]]
    k <- suppressWarnings(stats::ks.test(x1, x2))
    rows[[length(rows) + 1]] <- data.frame(Dataset = ds$label, Outcome = y, Grouping = g, Group1 = lv[1], Group2 = lv[2], N1 = length(x1), N2 = length(x2),
      D = unname(k$statistic), P_Value = k$p.value, Method = k$method, Small_Group_Flag = min(length(x1), length(x2)) < SMALL_GROUP_N, stringsAsFactors = FALSE)
    dl[[length(dl) + 1]] <- d
  }
  r <- do.call(rbind, rows)
  r$P_Holm <- holm_by(r$P_Value, r$Dataset); r$Significant <- sig_flag(r$P_Value); r$Significant_Holm <- sig_flag(r$P_Holm)
  save_tbl(ctx, r, "ks_results", "Two-sample Kolmogorov-Smirnov tests")
  register_group("Kolmogorov-Smirnov", data.frame(r[, c("Dataset", "Outcome", "Grouping", "P_Value")], Effect = r$D, Effect_Type = "KS D"))
  fig_open(ctx)
  fig_add(ctx, heat_group(transform(r, Grouping = paste(Dataset, "|", Grouping)), "D", "Two-sample KS statistic D", "D"))
  for (i in order(r$P_Value)[seq_len(min(nrow(r), 3 * MAX_FIG_SIG))])
    fig_add(ctx, ecdf_group(dl[[i]], paste0(short_lab(r$Outcome[i], 55), " by ", short_lab(r$Grouping[i], 40)), sprintf("[%s] D = %.3f, p = %s", r$Dataset[i], r$D[i], fmt_p(r$P_Value[i])), r$Outcome[i]))
  fig_close(ctx)
  sm <- do.call(rbind, lapply(split(r, r$Dataset), function(d) { top <- d[which.max(d$D), ]
    summ_row(d$Dataset[1], "Whole-distribution difference between two groups for every variable x two-level demographic", nrow(d), sum(d$Significant), sum(d$Significant_Holm),
             "KS D (0-1)", d$D, NULL, sprintf("%s by %s (D = %.2f, p = %s)", short_lab(top$Outcome, 30), top$Grouping, top$D, fmt_p(top$P_Value)), "Group distributions differ in any respect") }))
  list(summary = sm, headline = kv_table(list(`Tests` = nrow(r), Note = "With tied (Likert) data the KS p-value is conservative; interpret alongside Mann-Whitney (T06)")))
}

# ==============================================================================
# T08  KRUSKAL-WALLIS H TEST  (>= 3 groups)  + PAIRWISE MANN-WHITNEY POST HOC
#      every numeric variable x every demographic with >= 3 levels; both datasets
# ==============================================================================
test_T08 <- function(ctx) {
  kw_rows <- list(); pw_rows <- list(); dl <- list()
  for (ds in DATASETS) for (g in group_vars_of(ds$df, ds$cat, 3)) for (y in ds$num) {
    d <- clean_xy(ds$df, y, g); k <- nlevels(d$g); N <- nrow(d)
    if (k < 3) next
    kw <- stats::kruskal.test(y ~ g, data = d); tn <- table(d$g)
    kw_rows[[length(kw_rows) + 1]] <- data.frame(Dataset = ds$label, Outcome = y, Grouping = g, K_Groups = k, N = N, H = unname(kw$statistic), df = unname(kw$parameter),
      P_Value = kw$p.value, Epsilon2 = unname(kw$statistic) / (N - 1), Min_Group_N = min(tn), Small_Group_Flag = min(tn) < SMALL_GROUP_N,
      Group_Sizes = group_sizes_str(d$g), stringsAsFactors = FALSE)
    d$ds <- ds$label; dl[[length(dl) + 1]] <- d
    if (kw$p.value < ALPHA) {                      # post hoc only after a significant omnibus test (as in the original)
      pr <- lapply(utils::combn(levels(d$g), 2, simplify = FALSE), function(p) {
        x1 <- d$y[d$g == p[1]]; x2 <- d$y[d$g == p[2]]
        if (length(x1) < 2 || length(x2) < 2) return(NULL)
        w <- stats::wilcox.test(x1, x2, exact = FALSE); U <- unname(w$statistic)
        data.frame(Dataset = ds$label, Outcome = y, Grouping = g, Group1 = p[1], Group2 = p[2], N1 = length(x1), N2 = length(x2),
                   Median1 = stats::median(x1), Median2 = stats::median(x2), U = U, P_Value = w$p.value,
                   Rank_Biserial_r = 2 * U / (length(x1) * length(x2)) - 1, Small_Group_Flag = min(length(x1), length(x2)) < SMALL_GROUP_N, stringsAsFactors = FALSE)
      })
      pr <- do.call(rbind, pr)
      if (!is.null(pr) && nrow(pr)) { pr$P_Holm <- holm(pr$P_Value); pr$P_Bonferroni <- bonf(pr$P_Value); pw_rows[[length(pw_rows) + 1]] <- pr }
    }
  }
  kw <- do.call(rbind, kw_rows)
  kw$P_Holm <- holm_by(kw$P_Value, kw$Dataset); kw$P_Bonferroni <- ave(kw$P_Value, kw$Dataset, FUN = bonf)
  kw$Significant <- sig_flag(kw$P_Value); kw$Significant_Holm <- sig_flag(kw$P_Holm); kw$Effect_Magnitude <- interp_eps(kw$Epsilon2); kw$Post_Hoc_Run <- kw$Significant
  save_tbl(ctx, kw, "kruskal_wallis_results", "Kruskal-Wallis omnibus tests (epsilon-squared effect size)")
  pw <- if (length(pw_rows)) do.call(rbind, pw_rows) else NULL
  if (!is.null(pw)) {
    pw$Significant_Raw <- sig_flag(pw$P_Value); pw$Significant_Holm <- sig_flag(pw$P_Holm); pw$Significant_Bonferroni <- sig_flag(pw$P_Bonferroni)
    pw$Effect_Magnitude <- interp_r(pw$Rank_Biserial_r)
    save_tbl(ctx, pw, "pairwise_mann_whitney_posthoc", "Pairwise Mann-Whitney post hoc (adjusted within each omnibus test)")
    save_tbl(ctx, pw[pw$Significant_Holm, ], "pairwise_posthoc_significant_holm", "Pairwise post hoc: Holm-significant comparisons only")
  }
  register_group("Kruskal-Wallis", data.frame(kw[, c("Dataset", "Outcome", "Grouping", "P_Value")], Effect = kw$Epsilon2, Effect_Type = "epsilon2"))
  REG$res$T08 <- kw

  fig_open(ctx)
  for (ds in DATASETS) { k <- kw[kw$Dataset == ds$label, ]
    if (nrow(k)) fig_add(ctx, heat_group(k, "Epsilon2", paste0("Kruskal-Wallis effect size (epsilon²) - ", ds$label, " dataset"), "ε²")) }
  key <- vapply(seq_len(nrow(kw)), function(i) paste(kw$Dataset[i], kw$Outcome[i], kw$Grouping[i]), "")
  lk <- setNames(dl, key)
  sig_idx <- order(kw$P_Value); sig_idx <- sig_idx[kw$Significant[sig_idx]]          # most significant first
  for (i in utils::head(sig_idx, 2 * MAX_FIG_SIG))
    fig_add(ctx, boxplot_group(lk[[key[i]]], kw$Outcome[i], kw$Grouping[i], paste0(short_lab(kw$Outcome[i], 55), " by ", short_lab(kw$Grouping[i], 40)),
                               sprintf("[%s] H(%d) = %.2f, p = %s, epsilon\u00b2 = %.3f (%s)%s", kw$Dataset[i], kw$df[i], kw$H[i], fmt_p(kw$P_Value[i]), kw$Epsilon2[i], kw$Effect_Magnitude[i], if (kw$Small_Group_Flag[i]) " | small group(s)" else ""),
                               ordinal = kw$Dataset[i] == DS_R))
  fig_close(ctx)

  sm <- do.call(rbind, lapply(split(kw, kw$Dataset), function(d) { top <- d[which.max(d$Epsilon2), ]
    summ_row(d$Dataset[1], "Omnibus difference across >= 3 groups for every variable x demographic", nrow(d), sum(d$Significant), sum(d$Significant_Holm),
             "epsilon-squared", d$Epsilon2, interp_eps, sprintf("%s by %s (eps2 = %.3f, p = %s)", short_lab(top$Outcome, 30), top$Grouping, top$Epsilon2, fmt_p(top$P_Value)), "At least one group differs") }))
  if (!is.null(pw)) sm <- rbind(sm, do.call(rbind, lapply(split(pw, pw$Dataset), function(d) { top <- d[which.max(abs(d$Rank_Biserial_r)), ]
    summ_row(d$Dataset[1], "Pairwise Mann-Whitney post hoc (only after a significant omnibus test; adjusted within omnibus)", nrow(d), sum(d$Significant_Raw), sum(d$Significant_Holm),
             "Rank-biserial r (abs.)", d$Rank_Biserial_r, interp_r, sprintf("%s: %s vs %s (r = %.2f, Holm p = %s)", short_lab(top$Outcome, 22), short_lab(top$Group1, 16), short_lab(top$Group2, 16), top$Rank_Biserial_r, fmt_p(top$P_Holm)), "Pair of groups differs") })))
  list(summary = sm, headline = kv_table(list(`Omnibus tests` = nrow(kw), `Omnibus tests with a group of n < 5` = sum(kw$Small_Group_Flag),
                                             `Significant omnibus tests that involve a small group` = sum(kw$Significant & kw$Small_Group_Flag),
                                             `Pairwise comparisons computed` = if (is.null(pw)) 0 else nrow(pw),
                                             Note = "Post hoc runs only when the raw omnibus p < .05 (as in the original). Holm/Bonferroni are applied within each omnibus test's pairs.")))
}

# ==============================================================================
# T09  LEVENE (BROWN-FORSYTHE) TEST OF HOMOGENEITY OF VARIANCE   (both datasets)
# ==============================================================================
test_T09 <- function(ctx) {
  rows <- list(); dl <- list()
  for (ds in DATASETS) for (g in group_vars_of(ds$df, ds$cat, 2)) for (y in ds$num) {
    d <- clean_xy(ds$df, y, g); k <- nlevels(d$g)
    if (k < 2) next
    lev <- car::leveneTest(y ~ g, data = d, center = stats::median); tn <- table(d$g)
    sds <- tapply(d$y, d$g, stats::sd); sds5 <- sds[tn >= SMALL_GROUP_N]
    rows[[length(rows) + 1]] <- data.frame(Dataset = ds$label, Outcome = y, Grouping = g, K_Groups = k, N = nrow(d), F = lev$`F value`[1], df1 = lev$Df[1], df2 = lev$Df[2],
      P_Value = lev$`Pr(>F)`[1], SD_Ratio_Max_Min = if (length(sds5) >= 2 && min(sds5) > 0) max(sds5) / min(sds5) else NA_real_,
      Min_Group_N = min(tn), Small_Group_Flag = min(tn) < SMALL_GROUP_N, Group_SDs = paste(sprintf("%s=%.2f", names(sds), sds), collapse = "; "), stringsAsFactors = FALSE)
    dl[[length(dl) + 1]] <- d
  }
  r <- do.call(rbind, rows)
  r$P_Holm <- holm_by(r$P_Value, r$Dataset); r$Significant <- sig_flag(r$P_Value); r$Significant_Holm <- sig_flag(r$P_Holm)
  save_tbl(ctx, r, "levene_results", "Levene / Brown-Forsythe tests (median-centred)")
  register_group("Levene (variance)", data.frame(r[, c("Dataset", "Outcome", "Grouping", "P_Value")], Effect = r$SD_Ratio_Max_Min, Effect_Type = "max/min SD"))
  fig_open(ctx)
  for (ds in DATASETS) { k <- r[r$Dataset == ds$label, ]; k$lp <- -log10(pmax(k$P_Value, 1e-12))
    fig_add(ctx, heat_group(k, "lp", paste0("Levene test: -log10(p) - ", ds$label, " dataset"), "-log10 p")) }
  key <- paste(r$Dataset, r$Outcome, r$Grouping); lk <- setNames(dl, key)
  shown <- 0
  for (i in order(r$P_Value)) { if (!r$Significant[i] || shown >= 2 * MAX_FIG_SIG) break; shown <- shown + 1
    fig_add(ctx, boxplot_group(lk[[key[i]]], r$Outcome[i], r$Grouping[i], paste0(short_lab(r$Outcome[i], 55), " by ", short_lab(r$Grouping[i], 40)),
                               sprintf("[%s] Levene F(%d, %d) = %.2f, p = %s | SD ratio = %s", r$Dataset[i], r$df1[i], r$df2[i], r$F[i], fmt_p(r$P_Value[i]), formatC(r$SD_Ratio_Max_Min[i], digits = 3, format = "fg")), ordinal = r$Dataset[i] == DS_R)) }
  fig_close(ctx)
  sm <- do.call(rbind, lapply(split(r, r$Dataset), function(d) { top <- d[which.min(d$P_Value), ]
    summ_row(d$Dataset[1], "Equality of variances across groups for every variable x demographic", nrow(d), sum(d$Significant), sum(d$Significant_Holm),
             "Max/min group SD ratio", d$SD_Ratio_Max_Min, NULL, sprintf("%s by %s (F = %.2f, p = %s)", short_lab(top$Outcome, 30), top$Grouping, top$F, fmt_p(top$P_Value)), "Variances differ across groups (heteroscedasticity)") }))
  list(summary = sm, headline = kv_table(list(`Tests` = nrow(r), Note = "car::leveneTest with median centring (Brown-Forsythe variant). Likert items are ordinal: read as a spread check, not a strict assumption test.")))
}

# ==============================================================================
# T10  ANDERSON-DARLING K-SAMPLE TEST   (both datasets)
#      primary p: version 1 (continuous) for factor scores, version 2 (tie-adjusted) for Likert items
# ==============================================================================
test_T10 <- function(ctx) {
  rows <- list(); dl <- list()
  for (ds in DATASETS) for (g in group_vars_of(ds$df, ds$cat, 2)) for (y in ds$num) {
    d <- clean_xy(ds$df, y, g); grp <- split(d$y, d$g); dropped <- sum(lengths(grp) < 2); grp <- grp[lengths(grp) >= 2]
    if (length(grp) < 2) next
    ad <- tryCatch(suppressWarnings(kSamples::ad.test(grp)), error = function(e) NULL)
    if (is.null(ad)) next
    prim <- if (ds$label == DS_C) 1 else 2; tn <- lengths(grp)
    rows[[length(rows) + 1]] <- data.frame(Dataset = ds$label, Outcome = y, Grouping = g, K_Groups = length(grp), N = sum(tn), Groups_Dropped_n_lt_2 = dropped,
      AD_v1 = ad$ad[1, 1], T_AD_v1 = ad$ad[1, 2], P_Version1 = ad$ad[1, 3], AD_v2 = ad$ad[2, 1], T_AD_v2 = ad$ad[2, 2], P_Version2 = ad$ad[2, 3],
      Primary_Version = prim, P_Value = ad$ad[prim, 3], T_AD_Primary = ad$ad[prim, 2], Min_Group_N = min(tn), Small_Group_Flag = min(tn) < SMALL_GROUP_N, stringsAsFactors = FALSE)
    dl[[length(dl) + 1]] <- d
  }
  r <- do.call(rbind, rows)
  r$P_Holm <- holm_by(r$P_Value, r$Dataset); r$Significant <- sig_flag(r$P_Value); r$Significant_Holm <- sig_flag(r$P_Holm)
  save_tbl(ctx, r, "anderson_darling_results", "Anderson-Darling k-sample tests")
  register_group("Anderson-Darling k-sample", data.frame(r[, c("Dataset", "Outcome", "Grouping", "P_Value")], Effect = r$T_AD_Primary, Effect_Type = "standardized AD"))
  fig_open(ctx)
  for (ds in DATASETS) { k <- r[r$Dataset == ds$label, ]
    fig_add(ctx, heat_group(k, "T_AD_Primary", paste0("Anderson-Darling standardized statistic - ", ds$label, " dataset"), "T.AD")) }
  key <- paste(r$Dataset, r$Outcome, r$Grouping); lk <- setNames(dl, key); shown <- 0
  for (i in order(r$P_Value)) { if (!r$Significant[i] || shown >= 2 * MAX_FIG_SIG) break; shown <- shown + 1
    fig_add(ctx, ecdf_group(lk[[key[i]]], paste0(short_lab(r$Outcome[i], 55), " by ", short_lab(r$Grouping[i], 40)), sprintf("[%s] T.AD = %.2f, p = %s", r$Dataset[i], r$T_AD_Primary[i], fmt_p(r$P_Value[i])), r$Outcome[i])) }
  fig_close(ctx)
  sm <- do.call(rbind, lapply(split(r, r$Dataset), function(d) { top <- d[which.max(d$T_AD_Primary), ]
    summ_row(d$Dataset[1], "Equality of whole distributions across groups for every variable x demographic", nrow(d), sum(d$Significant), sum(d$Significant_Holm),
             "Standardized AD statistic (T.AD)", d$T_AD_Primary, NULL, sprintf("%s by %s (T.AD = %.2f, p = %s)", short_lab(top$Outcome, 30), top$Grouping, top$T_AD_Primary, fmt_p(top$P_Value)), "Distributions differ across groups") }))
  list(summary = sm, headline = kv_table(list(`Tests` = nrow(r), `Groups with n < 2 dropped in some tests` = sum(r$Groups_Dropped_n_lt_2 > 0),
                                             Note = "Continuous scores: version 1 (no ties). Likert items: version 2 (tie-adjusted). Both versions are in the table.")))
}

# ==============================================================================
# T11  CHI-SQUARE TEST OF INDEPENDENCE  (+ Fisher's exact test, Monte-Carlo, as fallback)
#      every pair of categorical (demographic) variables; effect size Cramer's V
# ==============================================================================
chi_pair <- function(x, y, B = FISHER_B) {
  tab <- table(x, y); tab <- tab[rowSums(tab) > 0, colSums(tab) > 0, drop = FALSE]
  n <- sum(tab); r <- nrow(tab); k <- ncol(tab)
  ch <- suppressWarnings(stats::chisq.test(tab)); ex <- ch$expected; X2 <- unname(ch$statistic)
  v  <- sqrt(X2 / (n * (min(r, k) - 1)))
  phi2c <- max(0, X2 / n - (r - 1) * (k - 1) / (n - 1)); rc <- r - (r - 1)^2 / (n - 1); kc <- k - (k - 1)^2 / (n - 1)   # Bergsma (2013) bias correction
  vc <- sqrt(phi2c / min(rc - 1, kc - 1))
  low <- any(ex < 5)
  fp <- if (low) tryCatch(if (r == 2 && k == 2) stats::fisher.test(tab)$p.value else stats::fisher.test(tab, simulate.p.value = TRUE, B = B)$p.value, error = function(e) NA_real_) else NA_real_
  list(tab = tab, ch = ch, row = data.frame(N = n, N_Rows = r, N_Cols = k, Chi_Sq = X2, df = unname(ch$parameter), P_ChiSq = ch$p.value, P_Fisher = fp,
       P_Primary = if (low && !is.na(fp)) fp else ch$p.value, Test_Used = if (low && !is.na(fp)) "Fisher exact (Monte-Carlo)" else "Chi-square",
       Min_Expected = min(ex), Pct_Cells_Expected_lt5 = 100 * mean(ex < 5), Assumption_OK = !low, Cramers_V = v, Cramers_V_Corrected = vc, stringsAsFactors = FALSE))
}
test_T11 <- function(ctx) {
  prs <- utils::combn(cat_c, 2, simplify = FALSE); rows <- list(); cells <- list(); tabs <- list()
  for (i in seq_along(prs)) {
    set.seed(SEED + i); p <- prs[[i]]
    res <- chi_pair(dat_c[[p[1]]], dat_c[[p[2]]])
    rows[[i]] <- cbind(Var1 = p[1], Var2 = p[2], res$row, stringsAsFactors = FALSE)
    o <- as.data.frame(res$tab, stringsAsFactors = FALSE); names(o) <- c("Level1", "Level2", "Observed")
    o$Expected <- as.vector(res$ch$expected); o$Std_Residual <- as.vector(res$ch$stdres)
    o$Row_Pct <- as.vector(100 * sweep(res$tab, 1, rowSums(res$tab), "/")); o$Col_Pct <- as.vector(100 * sweep(res$tab, 2, colSums(res$tab), "/"))
    cells[[i]] <- cbind(Var1 = p[1], Var2 = p[2], o, stringsAsFactors = FALSE); tabs[[i]] <- res$tab
  }
  r <- do.call(rbind, rows); cl <- do.call(rbind, cells)
  r$P_Holm <- holm(r$P_Primary); r$Significant <- sig_flag(r$P_Primary); r$Significant_Holm <- sig_flag(r$P_Holm)
  r$Effect_Magnitude <- interp_V(r$Cramers_V); r$Magnitude_Corrected_V <- interp_V(r$Cramers_V_Corrected)
  save_tbl(ctx, r, "chisquare_results", "Chi-square / Fisher tests for every pair of categorical variables")
  save_tbl(ctx, cl, "contingency_cells_long", "Observed, expected, standardized residual and row/column % for every cell")
  save_tbl(ctx, r[r$Significant_Holm, ], "significant_after_holm", "Associations significant after Holm adjustment")

  fig_open(ctx)
  lg <- rbind(data.frame(V1 = r$Var1, V2 = r$Var2, V = r$Cramers_V, P = r$P_Primary, H = r$P_Holm), data.frame(V1 = r$Var2, V2 = r$Var1, V = r$Cramers_V, P = r$P_Primary, H = r$P_Holm))
  lg$lab <- ifelse(sig_flag(lg$H), sprintf("%.2f**", lg$V), ifelse(sig_flag(lg$P), sprintf("%.2f*", lg$V), sprintf("%.2f", lg$V)))
  lm30 <- lab_map(cat_c, 30); lg$V1 <- factor(lm30[lg$V1], levels = unname(lm30)); lg$V2 <- factor(lm30[lg$V2], levels = rev(unname(lm30)))
  fig_add(ctx, gg_heat(lg, "V1", "V2", "V", "lab", "Cramer's V between categorical variables", "*  p < .05     **  Holm-adjusted p < .05  (primary p: chi-square, or Fisher when expected counts < 5)", "V", limits = c(0, 1), text_size = 2.1))
  tp <- r[order(-r$Cramers_V), ][seq_len(min(25, nrow(r))), ]; tl <- make.unique(paste(short_lab(tp$Var1, 26), "x", short_lab(tp$Var2, 26)), sep = " #"); tp$lab <- factor(tl, levels = rev(tl))
  tp$Status <- ifelse(tp$Significant_Holm, "Holm p < .05", ifelse(tp$Significant, "raw p < .05 only", "n.s."))
  fig_add(ctx, ggplot(tp, aes(Cramers_V, lab, fill = Status)) + geom_col() + geom_point(aes(x = Cramers_V_Corrected), shape = 23, fill = "white", size = 2) +
            scale_fill_manual(values = c(`Holm p < .05` = "#E45756", `raw p < .05 only` = "#F2A65A", `n.s.` = "grey70")) +
            labs(title = "25 strongest associations (bars = Cramer's V, diamonds = bias-corrected V)", x = "Cramer's V", y = NULL, fill = NULL) + theme_ss(8))
  ord <- r[order(r$P_Primary), ]; ord <- ord[ord$Significant, ]
  for (i in utils::head(seq_len(nrow(ord)), 2 * MAX_FIG_SIG)) {
    c1 <- cl[cl$Var1 == ord$Var1[i] & cl$Var2 == ord$Var2[i], ]
    fig_add(ctx, ggplot(c1, aes(short_lab(Level2, 22), short_lab(Level1, 26), fill = Std_Residual)) + geom_tile(colour = "white") + geom_text(aes(label = Observed), size = 3) +
              scale_fill_gradient2(low = "#B2182B", mid = "white", high = "#2166AC", midpoint = 0, name = "Std. residual") +
              labs(title = paste(short_lab(ord$Var1[i], 50), "x", short_lab(ord$Var2[i], 50)),
                   subtitle = sprintf("%s: p = %s | V = %.2f (corrected %.2f) | numbers = observed counts, colour = adjusted standardized residual", ord$Test_Used[i], fmt_p(ord$P_Primary[i]), ord$Cramers_V[i], ord$Cramers_V_Corrected[i]),
                   x = NULL, y = NULL) + theme_ss(8) + theme(axis.text.x = element_text(angle = 40, hjust = 1)))
  }
  fig_close(ctx)
  top <- r[which.max(r$Cramers_V), ]
  list(summary = summ_row(DS_C, "Association between every pair of categorical variables", nrow(r), sum(r$Significant), sum(r$Significant_Holm), "Cramer's V", r$Cramers_V, interp_V,
                          sprintf("%s x %s (V = %.2f, p = %s)", short_lab(top$Var1, 28), short_lab(top$Var2, 28), top$Cramers_V, fmt_p(top$P_Primary)), "Variables are not independent"),
       headline = kv_table(list(`Variable pairs` = nrow(r), `Pairs violating the chi-square expected-count rule (any expected < 5)` = sum(!r$Assumption_OK),
                                `Pairs decided by Fisher (Monte-Carlo)` = sum(r$Test_Used != "Chi-square"), `Fisher Monte-Carlo replicates` = FISHER_B,
                                `Smallest attainable Monte-Carlo p` = signif(1 / (FISHER_B + 1), 3),
                                Note = "Most pairs have sparse cells (small groups). Prefer Cramer's V (corrected) and the Holm column; treat sparse-cell associations cautiously.")))
}

# ==============================================================================
# T12 / T13   ORDINAL ASSOCIATION  (ranked Likert items, every pair)
#             T12 Kendall's tau-b      T13 Goodman-Kruskal gamma (with 95% CI)
# ==============================================================================
ord_pair_stats <- function() {
  prs <- utils::combn(num_r, 2, simplify = FALSE)
  lapply(prs, function(p) { ok <- stats::complete.cases(dat_r[p]); x <- dat_r[[p[1]]][ok]; y <- dat_r[[p[2]]][ok]; list(p = p, x = x, y = y) })
}
test_T12 <- function(ctx) {
  r <- do.call(rbind, lapply(ord_pair_stats(), function(o) {
    ct <- suppressWarnings(stats::cor.test(o$x, o$y, method = "kendall", exact = FALSE))
    data.frame(Var1 = o$p[1], Var2 = o$p[2], N = length(o$x), Tau_b = unname(ct$estimate), z = unname(ct$statistic), P_Value = ct$p.value, stringsAsFactors = FALSE)
  }))
  r$P_Holm <- holm(r$P_Value); r$Significant <- sig_flag(r$P_Value); r$Significant_Holm <- sig_flag(r$P_Holm); r$Strength <- interp_tau(r$Tau_b)
  save_tbl(ctx, r, "kendall_tau_b_pairs", "Kendall's tau-b for every pair of ranked items")
  m <- matrix(NA_real_, length(num_r), length(num_r), dimnames = list(num_r, num_r)); diag(m) <- 1
  for (i in seq_len(nrow(r))) m[r$Var1[i], r$Var2[i]] <- m[r$Var2[i], r$Var1[i]] <- r$Tau_b[i]
  save_tbl(ctx, mat_to_df(m), "kendall_tau_b_matrix", "Kendall's tau-b matrix")
  fig_open(ctx)
  lg <- rbind(data.frame(V1 = r$Var1, V2 = r$Var2, v = r$Tau_b, h = r$P_Holm), data.frame(V1 = r$Var2, V2 = r$Var1, v = r$Tau_b, h = r$P_Holm), data.frame(V1 = num_r, V2 = num_r, v = 1, h = NA))
  lg$lab <- ifelse(is.na(lg$h), "", sprintf("%.2f", lg$v)); lg$lab[!is.na(lg$h) & lg$h >= .05] <- ""
  lm36 <- lab_map(num_r, 36); lg$V1 <- factor(lm36[lg$V1], levels = unname(lm36)); lg$V2 <- factor(lm36[lg$V2], levels = rev(unname(lm36)))
  fig_add(ctx, gg_heat(lg, "V1", "V2", "v", "lab", "Kendall's tau-b between ranked items", "numbers shown only where Holm-adjusted p < .05", "tau-b", midpoint = 0, limits = c(-1, 1), text_size = 1.9))
  fig_add(ctx, ggplot(r, aes(Tau_b, fill = Significant_Holm)) + geom_histogram(bins = 30, colour = "white") + scale_fill_manual(values = c(`TRUE` = "#E45756", `FALSE` = "grey70"), name = "Holm p < .05") +
            labs(title = "Distribution of Kendall's tau-b over all item pairs", x = "tau-b", y = "Number of pairs") + theme_ss(10))
  fig_close(ctx)
  top <- r[which.max(abs(r$Tau_b)), ]
  list(summary = summ_row(DS_R, "Monotone association between every pair of ranked items", nrow(r), sum(r$Significant), sum(r$Significant_Holm), "Kendall tau-b", r$Tau_b, interp_tau,
                          sprintf("%s ~ %s (tau-b = %.2f)", short_lab(top$Var1, 26), short_lab(top$Var2, 26), top$Tau_b), "Association different from zero"),
       headline = kv_table(list(`Item pairs` = nrow(r), `Range of tau-b` = paste(round(range(r$Tau_b), 3), collapse = " to "), `Median N per pair` = stats::median(r$N))))
}
test_T13 <- function(ctx) {
  r <- do.call(rbind, lapply(ord_pair_stats(), function(o) {
    g <- tryCatch(DescTools::GoodmanKruskalGamma(o$x, o$y, conf.level = 0.95), error = function(e) c(NA_real_, NA_real_, NA_real_))
    se <- (g[3] - g[2]) / (2 * stats::qnorm(.975)); z <- if (is.finite(se) && se > 0) g[1] / se else NA_real_
    data.frame(Var1 = o$p[1], Var2 = o$p[2], N = length(o$x), Gamma = unname(g[1]), CI_Low = unname(g[2]), CI_High = unname(g[3]), SE_From_CI = se, z = z,
               P_Value = if (is.na(z)) NA_real_ else 2 * stats::pnorm(-abs(z)), stringsAsFactors = FALSE)
  }))
  r$P_Holm <- holm(r$P_Value); r$Significant <- sig_flag(r$P_Value); r$Significant_Holm <- sig_flag(r$P_Holm)
  r$Strength <- as.character(cut(abs(r$Gamma), c(-Inf, .1, .3, .5, .7, Inf), c("Negligible", "Low", "Moderate", "Substantial", "Very strong"), right = FALSE))
  r$Gamma_Above_0.7 <- abs(r$Gamma) > 0.7        # screening rule used by T14
  save_tbl(ctx, r, "goodman_kruskal_gamma_pairs", "Goodman-Kruskal gamma (95% CI) for every pair of ranked items")
  m <- matrix(NA_real_, length(num_r), length(num_r), dimnames = list(num_r, num_r)); diag(m) <- 1
  for (i in seq_len(nrow(r))) m[r$Var1[i], r$Var2[i]] <- m[r$Var2[i], r$Var1[i]] <- r$Gamma[i]
  save_tbl(ctx, mat_to_df(m), "goodman_kruskal_gamma_matrix", "Goodman-Kruskal gamma matrix")
  REG$res$T13 <- r
  fig_open(ctx)
  lg <- rbind(data.frame(V1 = r$Var1, V2 = r$Var2, v = r$Gamma, h = r$P_Holm), data.frame(V1 = r$Var2, V2 = r$Var1, v = r$Gamma, h = r$P_Holm), data.frame(V1 = num_r, V2 = num_r, v = 1, h = NA))
  lg$lab <- ifelse(is.na(lg$h), "", sprintf("%.2f", lg$v)); lg$lab[!is.na(lg$h) & !(lg$h < .05)] <- ""
  lm36 <- lab_map(num_r, 36); lg$V1 <- factor(lm36[lg$V1], levels = unname(lm36)); lg$V2 <- factor(lm36[lg$V2], levels = rev(unname(lm36)))
  fig_add(ctx, gg_heat(lg, "V1", "V2", "v", "lab", "Goodman-Kruskal gamma between ranked items", "numbers shown only where Holm-adjusted p < .05", "gamma", midpoint = 0, limits = c(-1, 1), text_size = 1.9))
  tp <- r[order(-abs(r$Gamma)), ][1:min(30, nrow(r)), ]; tl <- make.unique(paste(short_lab(tp$Var1, 24), "x", short_lab(tp$Var2, 24)), sep = " #"); tp$lab <- factor(tl, levels = rev(tl))
  fig_add(ctx, ggplot(tp, aes(Gamma, lab)) + geom_vline(xintercept = 0, linetype = 2, colour = "grey50") + geom_linerange(aes(xmin = CI_Low, xmax = CI_High), orientation = "y", colour = "grey40") +
            geom_point(aes(colour = Significant_Holm), size = 2) + scale_colour_manual(values = c(`TRUE` = "#E45756", `FALSE` = "grey40"), name = "Holm p < .05") +
            labs(title = "30 strongest gamma associations with 95% CI", x = "gamma", y = NULL) + theme_ss(7))
  fig_close(ctx)
  top <- r[which.max(abs(r$Gamma)), ]
  list(summary = summ_row(DS_R, "Ordinal association (gamma) between every pair of ranked items", sum(!is.na(r$P_Value)), sum(r$Significant, na.rm = TRUE), sum(r$Significant_Holm, na.rm = TRUE), "Goodman-Kruskal gamma", r$Gamma, function(m) as.character(cut(m, c(-Inf, .1, .3, .5, .7, Inf), c("Negligible", "Low", "Moderate", "Substantial", "Very strong"), right = FALSE)),
                          sprintf("%s ~ %s (gamma = %.2f)", short_lab(top$Var1, 26), short_lab(top$Var2, 26), top$Gamma), "Association different from zero (asymptotic z from the CI-based SE)"),
       headline = kv_table(list(`Item pairs` = nrow(r), `Pairs with |gamma| > 0.7` = sum(r$Gamma_Above_0.7, na.rm = TRUE), `Pairs where the CI collapsed (|gamma| = 1, p not defined)` = sum(is.na(r$P_Value)),
                                Note = "The original script reported Kendall's p-value under the name 'Gamma_P_Value'. Here the gamma p-value comes from gamma / SE (SE recovered from the DescTools CI).")))
}

# ==============================================================================
# T14  ORDINAL LOGISTIC REGRESSION (proportional-odds, MASS::polr)   -- ranked items
#      three model families for every ranked item used as outcome:
#        (a) univariate       : outcome ~ one predictor            (max. N per model)
#        (b) multivariable    : outcome ~ all screened numeric items
#        (c) multivariable    : outcome ~ screened items + demographics (as in the original)
#      screening rule kept from the original: a numeric item is dropped as predictor when it is the
#      second member of any item pair with |gamma| > 0.7 (T13).
# ==============================================================================
test_T14 <- function(ctx) {
  usable_cat <- cat_r[vapply(cat_r, function(cn) { k <- n_levels(dat_r[[cn]]); k >= 2 && k <= 8 }, logical(1))]
  gam <- REG$res$T13
  if (is.null(gam)) gam <- do.call(rbind, lapply(ord_pair_stats(), function(o) data.frame(Var1 = o$p[1], Var2 = o$p[2],
                              Gamma = tryCatch(unname(DescTools::GoodmanKruskalGamma(o$x, o$y)), error = function(e) NA_real_))))
  drop_num <- unique(gam$Var2[!is.na(gam$Gamma) & abs(gam$Gamma) > 0.7]); use_num <- setdiff(num_r, drop_num)
  cat("Numeric predictors dropped for collinearity (|gamma| > 0.7):", paste(drop_num, collapse = ", "), "\n")
  cat("Categorical predictors retained (2-8 levels):", paste(usable_cat, collapse = ", "), "\n")

  prep <- function(y, xs) {
    d <- dat_r[, c(y, xs), drop = FALSE]; d <- d[stats::complete.cases(d), , drop = FALSE]
    d$.y <- ordered(d[[y]])
    for (x in xs) if (!is.numeric(d[[x]])) { f <- factor(d[[x]]); d[[x]] <- stats::relevel(f, ref = names(which.max(table(f)))) }   # reference = largest group
    droplevels(d)
  }
  fit_ord <- function(y, xs, label, brant = FALSE) {
    d <- prep(y, xs); n <- nrow(d)
    if (n < 30 || nlevels(d$.y) < 3) return(list(error = sprintf("too few complete cases / outcome levels (N = %d)", n)))
    g <- guarded({ m <- MASS::polr(stats::reformulate(bt(xs), ".y"), data = d, Hess = TRUE, method = "logistic")
                   list(m = m, m0 = MASS::polr(.y ~ 1, data = d, method = "logistic")) })
    if (!is.na(g$error)) return(list(error = g$error))
    m <- g$value$m; m0 <- g$value$m0; K <- length(stats::coef(m))
    cs <- stats::coef(summary(m))[seq_len(K), , drop = FALSE]; nmz <- rownames(cs)     # keep names even when K = 1
    est <- stats::setNames(cs[, "Value"], nmz); se <- stats::setNames(cs[, "Std. Error"], nmz); z <- stats::setNames(cs[, "t value"], nmz)
    ll <- as.numeric(stats::logLik(m)); ll0 <- as.numeric(stats::logLik(m0)); lr <- 2 * (ll - ll0)
    bp <- NA_real_; bv <- NA_integer_
    if (brant && HAS_BRANT) { b <- tryCatch(quiet(brant::brant(m)), error = function(e) NULL)
      if (!is.null(b) && "Omnibus" %in% rownames(b)) { bp <- b["Omnibus", "probability"]; bv <- sum(b[rownames(b) != "Omnibus", "probability"] < ALPHA, na.rm = TRUE) } }
    list(model = data.frame(Outcome = y, Model = label, Predictors = paste(xs, collapse = " + "), N = n, K_Slopes = K, N_per_Slope = n / K,
                            AIC = stats::AIC(m), BIC = stats::BIC(m), LogLik = ll, LR_Chisq = lr, LR_df = K, LR_P = stats::pchisq(lr, K, lower.tail = FALSE),
                            McFadden_R2 = 1 - ll / ll0, Brant_Omnibus_P = bp, Brant_Violations = bv, Warnings = paste(g$warnings, collapse = " | "), stringsAsFactors = FALSE),
         coefs = data.frame(Outcome = y, Model = label, Term = names(est), Estimate = unname(est), SE = unname(se), z = unname(z), P_Value = 2 * stats::pnorm(-abs(z)),
                            Odds_Ratio = exp(est), OR_CI_Low = exp(est - 1.96 * se), OR_CI_High = exp(est + 1.96 * se), row.names = NULL, stringsAsFactors = FALSE))
  }
  mods <- list(); cfs <- list(); fails <- list()
  add <- function(f, y, label, xs) if (!is.null(f$error)) fails[[length(fails) + 1]] <<- data.frame(Outcome = y, Model = label, Predictors = paste(xs, collapse = " + "), Error = f$error) else {
    mods[[length(mods) + 1]] <<- f$model; cfs[[length(cfs) + 1]] <<- f$coefs }
  for (y in num_r) {
    cat("Outcome:", y, "\n")
    xs_num <- setdiff(use_num, y)
    for (x in c(xs_num, usable_cat)) add(fit_ord(y, x, "Univariate"), y, "Univariate", x)
    add(fit_ord(y, xs_num, "Multivariable: numeric items", brant = TRUE), y, "Multivariable: numeric items", xs_num)
    add(fit_ord(y, c(xs_num, usable_cat), "Multivariable: items + demographics", brant = TRUE), y, "Multivariable: items + demographics", c(xs_num, usable_cat))
  }
  m <- do.call(rbind, mods); cf <- do.call(rbind, cfs); fl <- if (length(fails)) do.call(rbind, fails) else data.frame(Outcome = character(), Model = character(), Predictors = character(), Error = character())
  m$LR_P_Holm <- ave(m$LR_P, m$Model, FUN = holm); m$Significant <- sig_flag(m$LR_P); m$Significant_Holm <- sig_flag(m$LR_P_Holm)
  m$Overparameterised <- m$N_per_Slope < 10; m$Fit_Magnitude <- interp_R2(m$McFadden_R2)
  cf$Significant_Wald <- sig_flag(cf$P_Value)
  save_tbl(ctx, m, "model_fit", "Ordinal logistic models: likelihood-ratio test, McFadden R2, Brant test")
  save_tbl(ctx, cf, "coefficients", "Ordinal logistic models: log-odds, odds ratios (Wald 95% CI)")
  save_tbl(ctx, fl, "failed_models", "Models that could not be fitted")
  save_tbl(ctx, cf[cf$Model == "Univariate" & cf$Significant_Wald, ], "univariate_significant_terms", "Univariate terms with Wald p < .05")

  fig_open(ctx)
  u <- m[m$Model == "Univariate", ]; u$lp <- -log10(pmax(u$LR_P, 1e-12)); u$Grouping <- u$Predictors; u$P_Value <- u$LR_P; u$P_Holm <- u$LR_P_Holm
  fig_add(ctx, heat_group(u, "lp", "Univariate ordinal logistic models: -log10(likelihood-ratio p)", "-log10 p", subtitle = "rows = outcome item, columns = predictor.  *  raw p < .05    **  Holm p < .05"))
  mm <- m[m$Model != "Univariate", ]; mm$O <- short_unique(mm$Outcome, 40)
  fig_add(ctx, ggplot(mm, aes(McFadden_R2, O, fill = Model)) + geom_col(position = "dodge") + labs(title = "Explained variation (McFadden R²) of the multivariable models", subtitle = "the second model has many parameters relative to N: see N_per_Slope", x = "McFadden R²", y = NULL) + theme_ss(8))
  for (y in num_r) { d <- cf[cf$Outcome == y & cf$Model == "Multivariable: numeric items", ]; if (!nrow(d)) next
    d$Term <- short_lab(d$Term, 44)
    fig_add(ctx, ggplot(d, aes(Odds_Ratio, reorder(Term, Odds_Ratio))) + geom_vline(xintercept = 1, linetype = 2, colour = "grey50") + geom_linerange(aes(xmin = OR_CI_Low, xmax = OR_CI_High), orientation = "y", colour = "grey40") +
              geom_point(aes(colour = Significant_Wald), size = 2) + scale_colour_manual(values = c(`TRUE` = "#E45756", `FALSE` = "grey40"), name = "Wald p < .05") + scale_x_log10() +
              labs(title = paste("Ordinal logistic regression:", short_lab(y, 70)), subtitle = "Multivariable model, screened numeric items - odds ratio (log scale) with 95% CI", x = "Odds ratio", y = NULL) + theme_ss(8)) }
  fig_close(ctx)

  fam <- function(lbl, what, mean_txt) { d <- m[m$Model == lbl, ]; if (!nrow(d)) return(NULL); top <- d[which.max(d$McFadden_R2), ]
    summ_row(DS_R, what, nrow(d), sum(d$Significant), sum(d$Significant_Holm), "McFadden R2", d$McFadden_R2, interp_R2, sprintf("%s (R2 = %.3f)", short_lab(top$Outcome, 40), top$McFadden_R2), mean_txt) }
  sm <- rbind(fam("Univariate", "Likelihood-ratio test of each single predictor on each ranked item (proportional-odds model)", "Predictor is associated with the ordinal outcome"),
              fam("Multivariable: numeric items", "Global likelihood-ratio test of the multivariable model (screened numeric items)", "Model fits better than thresholds only"),
              fam("Multivariable: items + demographics", "Global likelihood-ratio test of the multivariable model (items + demographics)", "Model fits better than thresholds only"))
  list(summary = sm, headline = kv_table(list(`Models fitted` = nrow(m), `Models that failed` = nrow(fl), `Numeric predictors dropped (|gamma| > .7)` = paste(drop_num, collapse = "; "),
                                             `Multivariable models with < 10 observations per slope` = sum(m$Overparameterised & m$Model != "Univariate"),
                                             `Brant test available` = HAS_BRANT, `Multivariable models violating proportional odds (Brant omnibus p<.05)` = sum(sig_flag(m$Brant_Omnibus_P)),
                                             Note = "Reference level of every categorical predictor is its largest group. The items + demographics model is heavily over-parameterised; treat it as exploratory.")))
}

# ==============================================================================
# T15  STRATIFIED REGRESSION   (cfTestClass$perform_stratified_analysis)
#      outcome ~ the other five factor scores, fitted separately inside every level
#      of every demographic variable (strata with n < 10 are skipped by the class)
#      FIX: the original listed the outcome among its own predictors (R2 = 1).
# ==============================================================================
test_T15 <- function(ctx) {
  K <- length(num_c) - 1; rows <- list(); cfs <- list()
  for (g in cat_c) for (y in num_c) {
    xs <- setdiff(num_c, y)
    res <- quiet(scfa_conf_Analyzer$perform_stratified_analysis(data = dat_c, outcome = y, predictors = xs, stratify_by_var = g))
    tb <- table(dat_c[[g]]); sizes <- stats::setNames(as.integer(tb), names(tb))     # plain named vector: [[ by name fails on a 1-D table
    for (lvl in names(sizes)) {
      nm <- paste0(g, "_", lvl); ent <- res[[nm]]
      if (is.null(ent)) { rows[[length(rows) + 1]] <- data.frame(Outcome = y, Stratifier = g, Stratum = lvl, Fitted = FALSE, N = sizes[[lvl]], K_Predictors = K, R2 = NA_real_, Adj_R2 = NA_real_, F = NA_real_, df1 = NA_real_, df2 = NA_real_, P_Value = NA_real_, stringsAsFactors = FALSE); next }
      s <- summary(ent$model); fs <- s$fstatistic
      rows[[length(rows) + 1]] <- data.frame(Outcome = y, Stratifier = g, Stratum = lvl, Fitted = TRUE, N = ent$n_obs, K_Predictors = K, R2 = s$r.squared, Adj_R2 = s$adj.r.squared,
        F = unname(fs[1]), df1 = unname(fs[2]), df2 = unname(fs[3]), P_Value = stats::pf(fs[1], fs[2], fs[3], lower.tail = FALSE), stringsAsFactors = FALSE)
      cm <- s$coefficients
      cfs[[length(cfs) + 1]] <- data.frame(Outcome = y, Stratifier = g, Stratum = lvl, Term = rownames(cm), B = cm[, 1], SE = cm[, 2], t = cm[, 3], P_Value = cm[, 4], row.names = NULL, stringsAsFactors = FALSE)
    }
  }
  r <- do.call(rbind, rows); cf <- do.call(rbind, cfs)
  r$N_per_Predictor <- r$N / r$K_Predictors; r$Low_N_Flag <- r$N_per_Predictor < 10
  r$P_Holm <- holm(r$P_Value); r$Significant <- sig_flag(r$P_Value); r$Significant_Holm <- sig_flag(r$P_Holm); r$R2_Magnitude <- interp_R2(r$R2)
  save_tbl(ctx, r, "stratum_models", "Regression within every stratum (Fitted = FALSE: stratum too small)")
  save_tbl(ctx, cf, "stratum_coefficients", "Coefficients within every stratum")
  het <- do.call(rbind, lapply(split(r[r$Fitted, ], list(r$Outcome[r$Fitted], r$Stratifier[r$Fitted]), drop = TRUE), function(d)
    data.frame(Outcome = d$Outcome[1], Stratifier = d$Stratifier[1], N_Strata_Fitted = nrow(d), Min_R2 = min(d$R2), Max_R2 = max(d$R2), R2_Range = max(d$R2) - min(d$R2), Min_Adj_R2 = min(d$Adj_R2), Max_Adj_R2 = max(d$Adj_R2), row.names = NULL)))
  skipped <- aggregate(Fitted ~ Outcome + Stratifier, r, function(v) sum(!v)); names(skipped)[3] <- "N_Strata_Skipped"
  het <- merge(het, skipped, by = c("Outcome", "Stratifier"), all.x = TRUE)
  t4 <- REG$res$T04
  if (!is.null(t4)) { t4 <- t4[t4$Covariate %in% cat_c, c("Outcome", "Covariate", "P_Interaction", "P_Interaction_Holm")]; names(t4)[2] <- "Stratifier"; names(t4)[3:4] <- c("P_Interaction_T04", "P_Interaction_Holm_T04"); het <- merge(het, t4, by = c("Outcome", "Stratifier"), all.x = TRUE) }
  save_tbl(ctx, het[order(het$Outcome, het$Stratifier), ], "heterogeneity_across_strata", "How much does R2 vary across the strata of each demographic? (with the formal interaction test from T04)")

  fig_open(ctx)
  for (y in num_c) { d <- r[r$Outcome == y & r$Fitted, ]
    for (ch in split(unique(d$Stratifier), ceiling(seq_along(unique(d$Stratifier)) / 9))) { dd <- d[d$Stratifier %in% ch, ]
      dd$Stratifier <- short_lab(dd$Stratifier, 34); dd$Stratum <- short_lab(dd$Stratum, 22)
      fig_add(ctx, ggplot(dd, aes(Adj_R2, Stratum)) + geom_vline(xintercept = 0, colour = "grey70") + geom_point(aes(size = N, colour = Significant), alpha = .85) +
                scale_colour_manual(values = c(`TRUE` = "#E45756", `FALSE` = "grey45"), name = "stratum F-test p < .05") + facet_wrap(~Stratifier, scales = "free_y", ncol = 3) +
                labs(title = paste("Stratified regression -", short_lab(y, 60)), subtitle = "adjusted R² of the model fitted inside each stratum (point size = stratum N)", x = "Adjusted R²", y = NULL) + theme_ss(7)) } }
  fig_close(ctx)
  f <- r[r$Fitted, ]; top <- f[which.max(f$Adj_R2), ]
  list(summary = summ_row(DS_C, "Overall F-test of the 5-predictor regression inside every demographic stratum", nrow(f), sum(f$Significant), sum(f$Significant_Holm), "R2 (stratum)", f$R2, interp_R2,
                          sprintf("%s in %s = %s (R2 = %.2f, N = %d)", short_lab(top$Outcome, 26), top$Stratifier, short_lab(top$Stratum, 20), top$R2, top$N), "Stratum-specific model explains variance"),
       headline = kv_table(list(`Strata fitted` = nrow(f), `Strata skipped (n < 10)` = sum(!r$Fitted), `Fitted strata with < 10 observations per predictor` = sum(f$Low_N_Flag),
                                Note = "Small strata inflate R2; prefer adjusted R2 and the formal predictor x demographic interaction tests (T04).")))
}

# ==============================================================================
# T16  RESPONSE SURFACE METHODOLOGY  (rsm; first- and second-order models)
#      every response x every pair of the remaining scores as factors
# ==============================================================================
test_T16 <- function(ctx) {
  elig <- Filter(function(v) { x <- stats::na.omit(dat_c[[v]]); length(x) >= 10 && stats::sd(x) > 1e-9 }, num_c)
  resp <- elig[vapply(elig, function(v) n_levels(dat_c[[v]]) > 5, logical(1))]
  prs <- utils::combn(elig, 2, simplify = FALSE)
  cfg <- do.call(rbind, lapply(seq_along(resp), function(ri) do.call(rbind, lapply(seq_along(prs), function(pi) if (!resp[ri] %in% prs[[pi]]) data.frame(ri = ri, pi = pi)))))
  cat("Configurations:", nrow(cfg), "(each fitted first- and second-order)\n")
  rows <- list(); coefs <- list(); sps <- list(); steeps <- list(); keep <- list()
  for (i in seq_len(nrow(cfg))) {
    y <- resp[cfg$ri[i]]; pp <- prs[[cfg$pi[i]]]; d <- stats::na.omit(dat_c[, c(y, pp)])
    an <- quiet(regrissorClass$new(d)); fit <- list()
    for (mt in c("first_order", "second_order")) {
      form <- stats::as.formula(paste0(y, " ~ ", if (mt == "first_order") "FO(" else "SO(", paste(pp, collapse = ", "), ")"))
      g <- guarded(quiet(an$perform_response_surface_analysis_two(formula = form, data = d, model_type = mt, plot = FALSE, coded = TRUE,
                                                                  steepest_ascent = (mt == "first_order"), canonical = (mt == "second_order"), contour = FALSE)))
      if (!is.na(g$error) || is.null(g$value)) { cat("  [skip]", y, "~", paste(pp, collapse = ","), mt, ":", g$error, "\n"); next }
      fit[[mt]] <- g$value
    }
    for (mt in names(fit)) {
      res <- fit[[mt]]; mdl <- res$model; ms <- summary(mdl); fs <- ms$fstatistic; mid <- sprintf("R%03d_%s", i, if (mt == "first_order") "FO" else "SO")
      cmp <- if (mt == "second_order" && !is.null(fit$first_order)) tryCatch(stats::anova(fit$first_order$model, mdl), error = function(e) NULL) else NULL
      surface <- NA_character_; ev <- NULL; inside <- NA; spx <- NULL; ysp <- NA_real_
      if (mt == "second_order") {
        ev <- res$canonical_analysis$eigen$values; spx <- res$stationary_point
        if (!is.null(ev)) surface <- if (all(ev < 0)) "Maximum" else if (all(ev > 0)) "Minimum" else "Saddle point"
        if (!is.null(spx) && all(pp %in% names(spx))) {
          inside <- all(vapply(pp, function(v) spx[[v]] >= min(d[[v]]) && spx[[v]] <= max(d[[v]]), logical(1)))
          ysp <- tryCatch(as.numeric(stats::predict(mdl, newdata = as.data.frame(as.list(spx[pp])))), error = function(e) NA_real_)
          sps[[length(sps) + 1]] <- data.frame(Model_ID = mid, Response = y, Predictor_1 = pp[1], Predictor_2 = pp[2], Surface_Type = surface, SP_Predictor_1 = unname(spx[pp[1]]), SP_Predictor_2 = unname(spx[pp[2]]),
            Predicted_Response_At_SP = ysp, Eigenvalue_1 = ev[1], Eigenvalue_2 = ev[2], SP_Inside_Observed_Range = inside, stringsAsFactors = FALSE)
        }
      } else if (!is.null(res$steepest_ascent)) {
        st <- as.data.frame(res$steepest_ascent); if (nrow(st)) steeps[[length(steeps) + 1]] <- cbind(Model_ID = mid, Response = y, st)
      }
      rows[[length(rows) + 1]] <- data.frame(Model_ID = mid, Response = y, Predictor_1 = pp[1], Predictor_2 = pp[2], Model_Type = mt, N = nrow(d),
        R2 = ms$r.squared, Adj_R2 = ms$adj.r.squared, F = unname(fs[1]), df1 = unname(fs[2]), df2 = unname(fs[3]), P_Value = stats::pf(fs[1], fs[2], fs[3], lower.tail = FALSE),
        Surface_Type = surface, SP_Inside_Observed_Range = inside,
        SO_vs_FO_F = if (!is.null(cmp)) cmp$F[2] else NA_real_, SO_vs_FO_P = if (!is.null(cmp)) cmp$`Pr(>F)`[2] else NA_real_,
        Delta_R2_vs_FO = if (mt == "second_order" && !is.null(fit$first_order)) ms$r.squared - summary(fit$first_order$model)$r.squared else NA_real_, stringsAsFactors = FALSE)
      cm <- stats::coef(ms); coefs[[length(coefs) + 1]] <- data.frame(Model_ID = mid, Response = y, Model_Type = mt, Term = rownames(cm), Estimate = cm[, 1], SE = cm[, 2], t = cm[, 3], P_Value = cm[, 4], row.names = NULL, stringsAsFactors = FALSE)
      keep[[mid]] <- list(mdl = mdl, d = d, y = y, pp = pp, mt = mt, spx = spx, surface = surface, inside = inside, r2 = ms$r.squared)
    }
  }
  r <- do.call(rbind, rows); r$P_Holm <- holm(r$P_Value); r$Significant <- sig_flag(r$P_Value); r$Significant_Holm <- sig_flag(r$P_Holm); r$R2_Magnitude <- interp_R2(r$R2)
  r$SO_vs_FO_P_Holm <- holm(r$SO_vs_FO_P); r$SO_Improves_Significantly <- sig_flag(r$SO_vs_FO_P)
  save_tbl(ctx, r, "rsm_models", "RSM models: overall fit, surface type, second- vs first-order comparison")
  save_tbl(ctx, do.call(rbind, coefs), "rsm_coefficients", "RSM coefficients")
  if (length(sps)) { sp <- do.call(rbind, sps); save_tbl(ctx, sp, "stationary_points", "Second-order stationary points and canonical eigenvalues") }
  if (length(steeps)) save_tbl(ctx, bind_fill(steeps), "steepest_ascent_paths", "First-order paths of steepest ascent")
  best <- do.call(rbind, lapply(split(r, list(r$Response, r$Model_Type), drop = TRUE), function(d) d[which.max(d$R2), ])); best <- best[order(-best$R2), ]
  save_tbl(ctx, best, "best_model_per_response_and_order", "Best RSM model (highest R2) for every response and model order")

  fig_open(ctx)
  for (mid in names(keep)) fig_add(ctx, local({ k <- keep[[mid]]; kk <- mid
    function() { fv <- stats::fitted(k$mdl); rs <- stats::residuals(k$mdl); op <- par(mfrow = c(2, 2), mar = c(4.5, 4.5, 3, 1.5), oma = c(0, 0, 3, 0)); on.exit(par(op))
      plot(fv, rs, main = "Residuals vs fitted", xlab = "Fitted", ylab = "Residuals", col = "#4C78A8", pch = 19, cex = .7); abline(h = 0, col = "#E45756", lty = 2); lines(stats::lowess(fv, rs), col = "#F2A65A", lwd = 2)
      qqnorm(rs, main = "Normal Q-Q", col = "#4C78A8", pch = 19, cex = .7); qqline(rs, col = "#E45756")
      plot(fv, sqrt(abs(rs)), main = "Scale-location", xlab = "Fitted", ylab = "sqrt|resid|", col = "#4C78A8", pch = 19, cex = .7); lines(stats::lowess(fv, sqrt(abs(rs))), col = "#F2A65A", lwd = 2)
      hist(rs, main = "Residual distribution", xlab = "Residuals", col = "#4C78A8", border = "white", breaks = 15)
      mtext(sprintf("%s | %s ~ %s(%s, %s) | R² = %.3f%s", kk, short_lab(k$y, 40), if (k$mt == "first_order") "FO" else "SO", short_lab(k$pp[1], 28), short_lab(k$pp[2], 28), k$r2,
                    if (!is.na(k$surface)) paste0(" | ", k$surface, if (isFALSE(k$inside)) " (SP outside data)" else "") else ""), outer = TRUE, font = 2, cex = .8) } }))
  for (mid in names(keep)) { k <- keep[[mid]]; if (k$mt != "second_order") next
    gx <- seq(min(k$d[[k$pp[1]]]), max(k$d[[k$pp[1]]]), length.out = 60); gy <- seq(min(k$d[[k$pp[2]]]), max(k$d[[k$pp[2]]]), length.out = 60)
    gr <- expand.grid(gx, gy); names(gr) <- k$pp; gr$z <- tryCatch(as.numeric(stats::predict(k$mdl, newdata = gr)), error = function(e) NA_real_)
    if (all(is.na(gr$z))) next
    p <- ggplot(gr, aes(.data[[k$pp[1]]], .data[[k$pp[2]]])) + geom_contour_filled(aes(z = z), bins = 12) +
      geom_point(data = k$d, aes(.data[[k$pp[1]]], .data[[k$pp[2]]]), inherit.aes = FALSE, shape = 21, fill = "white", colour = "grey20", size = 1.1, alpha = .8) +
      labs(title = sprintf("Response surface: %s", short_lab(k$y, 60)), subtitle = sprintf("%s | second-order model, R² = %.3f | %s", mid, k$r2, if (!is.na(k$surface)) paste0("stationary point = ", k$surface, if (isFALSE(k$inside)) " (outside observed range)" else "") else ""),
           x = short_lab(k$pp[1], 55), y = short_lab(k$pp[2], 55), fill = "Predicted") + theme_ss(9) + theme(legend.position = "right")
    if (!is.null(k$spx) && isTRUE(k$inside)) p <- p + annotate("point", x = k$spx[[k$pp[1]]], y = k$spx[[k$pp[2]]], shape = 23, fill = "#FFD700", size = 4)
    fig_add(ctx, p) }
  fig_close(ctx)

  fo <- r[r$Model_Type == "first_order", ]; so <- r[r$Model_Type == "second_order", ]
  tf <- fo[which.max(fo$R2), ]; ts <- so[which.max(so$R2), ]
  sm <- rbind(summ_row(DS_C, "First-order response surface: overall F-test for every response x predictor pair", nrow(fo), sum(fo$Significant), sum(fo$Significant_Holm), "R2", fo$R2, interp_R2,
                       sprintf("%s ~ FO(%s, %s) R2 = %.3f", short_lab(tf$Response, 22), short_lab(tf$Predictor_1, 20), short_lab(tf$Predictor_2, 20), tf$R2), "Linear surface explains variance"),
              summ_row(DS_C, "Second-order response surface: overall F-test for every response x predictor pair", nrow(so), sum(so$Significant), sum(so$Significant_Holm), "R2", so$R2, interp_R2,
                       sprintf("%s ~ SO(%s, %s) R2 = %.3f", short_lab(ts$Response, 22), short_lab(ts$Predictor_1, 20), short_lab(ts$Predictor_2, 20), ts$R2), "Quadratic surface explains variance"))
  list(summary = sm, headline = kv_table(list(`Models fitted (first + second order)` = nrow(r),
      `Second-order models significantly better than first-order (F-test, raw p<.05)` = sum(so$SO_Improves_Significantly, na.rm = TRUE),
      `Surface types (SO)` = paste(names(table(so$Surface_Type)), table(so$Surface_Type), collapse = "; "),
      `Stationary points outside the observed data range` = sum(so$SP_Inside_Observed_Range == FALSE, na.rm = TRUE),
      Note = "A stationary point outside the observed range is an extrapolation and should not be interpreted as an optimum.")))
}
# bind data frames with different columns (steepest-ascent paths differ by predictor names)
bind_fill <- function(lst) { cols <- unique(unlist(lapply(lst, names))); do.call(rbind, lapply(lst, function(d) { for (m in setdiff(cols, names(d))) d[[m]] <- NA; d[cols] })) }

# ==============================================================================
# T17  K-MEANS CLUSTER ANALYSIS  (6 scaled factor scores) + comparison with demographics
#      k chosen by the elbow (perpendicular-distance rule, minimum 3) exactly as in the original;
#      the clustering does not depend on the demographic, so it is fitted once.
# ==============================================================================
test_T17 <- function(ctx) {
  X <- scale(dat_c[num_c]); k_max <- 10
  set.seed(123); wss <- vapply(seq_len(k_max), function(ki) stats::kmeans(X, centers = ki, nstart = 25, iter.max = 50)$tot.withinss, numeric(1))
  x <- (seq_along(wss) - 1) / (length(wss) - 1); yv <- (wss - min(wss)) / (max(wss) - min(wss))
  optimal_k <- which.max(abs((yv[length(yv)] - yv[1]) * x - (x[length(x)] - x[1]) * yv + x[length(x)] * yv[1] - yv[length(yv)] * x[1]) / sqrt((yv[length(yv)] - yv[1])^2 + (x[length(x)] - x[1])^2))
  final_k <- max(optimal_k, 3)
  set.seed(123); km <- stats::kmeans(X, centers = final_k, nstart = 25)
  dm <- stats::dist(X); tss <- km$totss
  val <- do.call(rbind, lapply(2:k_max, function(ki) { set.seed(123); kk <- stats::kmeans(X, centers = ki, nstart = 25, iter.max = 50)
    data.frame(K = ki, Total_Within_SS = kk$tot.withinss, Pct_Variance_Explained = 100 * kk$betweenss / kk$totss, Avg_Silhouette = mean(cluster::silhouette(kk$cluster, dm)[, 3]),
               Calinski_Harabasz = (kk$betweenss / (ki - 1)) / (kk$tot.withinss / (nrow(X) - ki))) }))
  val <- rbind(data.frame(K = 1, Total_Within_SS = wss[1], Pct_Variance_Explained = 0, Avg_Silhouette = NA_real_, Calinski_Harabasz = NA_real_), val)
  val$Elbow_Choice <- val$K == optimal_k; val$Final_K_Used <- val$K == final_k
  save_tbl(ctx, val, "elbow_and_validity", "Choice of k: WSS, variance explained, silhouette, Calinski-Harabasz")
  cl <- factor(km$cluster, labels = paste0("Cluster ", seq_len(final_k)))
  save_tbl(ctx, data.frame(Cluster = levels(cl), N = as.integer(table(cl)), Percent = round(100 * as.numeric(table(cl)) / length(cl), 1), Within_SS = km$withinss,
                           Total_SS = tss, Between_SS = km$betweenss, Pct_Variance_Explained_Overall = 100 * km$betweenss / tss, Final_K = final_k, Optimal_K_By_Elbow = optimal_k, stringsAsFactors = FALSE), "cluster_sizes_and_fit", "Final clustering: sizes and variance decomposition")
  ctr <- as.data.frame(km$centers); ctr <- cbind(Cluster = levels(cl), ctr); save_tbl(ctx, ctr, "cluster_centres_z_scores", "Cluster centres (z-scores)")
  prof <- aggregate(dat_c[num_c], list(Cluster = cl), mean); save_tbl(ctx, prof, "cluster_profiles_raw_means", "Cluster means on the original scale")
  save_tbl(ctx, data.frame(Row_In_Analysis_Data = seq_len(nrow(dat_c)), Cluster = as.character(cl)), "cluster_membership", "Cluster assigned to every respondent")
  vd <- do.call(rbind, lapply(num_c, function(v) { a <- summary(stats::aov(dat_c[[v]] ~ cl))[[1]]; kw <- stats::kruskal.test(dat_c[[v]] ~ cl)
    data.frame(Variable = v, F = a$`F value`[1], df1 = a$Df[1], df2 = a$Df[2], P_ANOVA = a$`Pr(>F)`[1], Eta2 = a$`Sum Sq`[1] / sum(a$`Sum Sq`), P_Kruskal = kw$p.value, stringsAsFactors = FALSE) }))
  save_tbl(ctx, vd, "variable_differences_across_clusters", "Descriptive: do the clustering variables differ across clusters? (circular by construction)")

  assoc <- list(); anv <- list()
  for (i in seq_along(cat_c)) { g <- cat_c[i]; set.seed(SEED + i)
    a <- chi_pair(cl, dat_c[[g]]); assoc[[i]] <- cbind(Demographic = g, a$row, stringsAsFactors = FALSE)
    for (v in num_c) { tb <- summary(stats::aov(stats::reformulate(c(bt(g), "cl", paste0(bt(g), ":cl")), bt(v)), data = cbind(dat_c, cl = cl)))[[1]]
      rn <- trimws(rownames(tb)); ssr <- tb["Residuals", "Sum Sq"]
      for (j in which(rn != "Residuals")) anv[[length(anv) + 1]] <- data.frame(Demographic = g, Variable = v, Term = ifelse(rn[j] == "cl", "Cluster", ifelse(grepl(":", rn[j]), "Demographic x Cluster", "Demographic")),
        df = tb$Df[j], F = tb$`F value`[j], P_Value = tb$`Pr(>F)`[j], Partial_Eta2 = tb$`Sum Sq`[j] / (tb$`Sum Sq`[j] + ssr), stringsAsFactors = FALSE) } }
  assoc <- do.call(rbind, assoc); anv <- do.call(rbind, anv)
  assoc$P_Holm <- holm(assoc$P_Primary); assoc$Significant <- sig_flag(assoc$P_Primary); assoc$Significant_Holm <- sig_flag(assoc$P_Holm); assoc$Effect_Magnitude <- interp_V(assoc$Cramers_V)
  anv$P_Holm <- ave(anv$P_Value, anv$Term, FUN = holm); anv$Significant <- sig_flag(anv$P_Value); anv$Significant_Holm <- sig_flag(anv$P_Holm)
  save_tbl(ctx, assoc, "cluster_by_demographic_association", "Are cluster memberships associated with each demographic? (chi-square / Fisher)")
  save_tbl(ctx, anv, "two_way_anova_demographic_x_cluster", "Two-way ANOVA (variable ~ demographic * cluster) as in the original perform_cluster_analysis")

  fig_open(ctx)
  fig_add(ctx, ggplot(reshape2::melt(val[, c("K", "Total_Within_SS", "Avg_Silhouette", "Calinski_Harabasz")], id.vars = "K"), aes(K, value)) + geom_line() + geom_point() + geom_vline(xintercept = final_k, linetype = 2, colour = "#E45756") +
            facet_wrap(~variable, scales = "free_y", ncol = 1, labeller = as_labeller(c(Total_Within_SS = "Total within-cluster SS (elbow)", Avg_Silhouette = "Average silhouette width", Calinski_Harabasz = "Calinski-Harabasz index"))) +
            scale_x_continuous(breaks = 1:k_max) + labs(title = "Choosing the number of clusters", subtitle = sprintf("elbow k = %d; final k used = %d (minimum of 3 enforced); dashed line = k used", optimal_k, final_k), x = "k", y = NULL) + theme_ss(9))
  fig_add(ctx, factoextra::fviz_cluster(km, data = X, geom = "point", ellipse.type = "convex", main = "K-means clusters on the first two principal components", ggtheme = theme_ss(10)))
  fig_add(ctx, function() { hc <- stats::hclust(stats::dist(X), method = "ward.D2"); plot(hc, labels = FALSE, hang = -1, main = "Ward hierarchical dendrogram of respondents (context for the k-means solution)", xlab = "", sub = ""); stats::rect.hclust(hc, k = final_k, border = 2:(final_k + 1)) })
  pl <- reshape2::melt(cbind(Cluster = levels(cl), as.data.frame(km$centers)), id.vars = "Cluster"); pl$variable <- factor(short_lab(as.character(pl$variable), 34), levels = short_lab(num_c, 34))
  fig_add(ctx, ggplot(pl, aes(variable, value, colour = Cluster, group = Cluster)) + geom_hline(yintercept = 0, colour = "grey70") + geom_line(linewidth = 1) + geom_point(size = 2.5) +
            labs(title = "Cluster profiles (centres in z-scores)", x = NULL, y = "Mean z-score") + theme_ss(9) + theme(axis.text.x = element_text(angle = 30, hjust = 1)))
  bx <- cbind(dat_c[num_c], Cluster = cl); bl <- reshape2::melt(bx, id.vars = "Cluster"); bl$variable <- factor(short_lab(as.character(bl$variable), 40), levels = short_lab(num_c, 40))
  fig_add(ctx, ggplot(bl, aes(Cluster, value, fill = Cluster)) + geom_boxplot(outlier.shape = NA, alpha = .6, show.legend = FALSE) + geom_jitter(width = .15, size = .6, alpha = .4, show.legend = FALSE) + facet_wrap(~variable, scales = "free_y", ncol = 3) +
            labs(title = "Factor scores by cluster", x = NULL, y = NULL) + theme_ss(8))
  for (g in cat_c) { d <- data.frame(Cluster = cl, Group = short_lab(dat_c[[g]], 24)); a <- assoc[assoc$Demographic == g, ]
    fig_add(ctx, ggplot(d, aes(Group, fill = Cluster)) + geom_bar(position = "fill") + scale_y_continuous(labels = scales::percent) +
              labs(title = paste("Cluster composition by", short_lab(g, 60)), subtitle = sprintf("%s p = %s | Cramer's V = %.2f (corrected %.2f)", a$Test_Used, fmt_p(a$P_Primary), a$Cramers_V, a$Cramers_V_Corrected), x = NULL, y = "Share of group", fill = NULL) + theme_ss(9) + theme(axis.text.x = element_text(angle = 30, hjust = 1))) }
  fig_close(ctx)

  dm_main <- anv[anv$Term == "Demographic", ]; ta <- assoc[which.max(assoc$Cramers_V), ]; tm <- dm_main[which.max(dm_main$Partial_Eta2), ]
  sm <- rbind(summ_row(DS_C, "Association between cluster membership and each demographic (chi-square / Fisher)", nrow(assoc), sum(assoc$Significant), sum(assoc$Significant_Holm), "Cramer's V", assoc$Cramers_V, interp_V,
                       sprintf("%s (V = %.2f, p = %s)", short_lab(ta$Demographic, 40), ta$Cramers_V, fmt_p(ta$P_Primary)), "Cluster composition differs across demographic groups"),
              summ_row(DS_C, "Two-way ANOVA: demographic main effect on each factor score (adjusting for cluster)", nrow(dm_main), sum(dm_main$Significant), sum(dm_main$Significant_Holm), "partial eta2", dm_main$Partial_Eta2, interp_R2,
                       sprintf("%s ~ %s (partial eta2 = %.3f)", short_lab(tm$Variable, 24), short_lab(tm$Demographic, 24), tm$Partial_Eta2), "Demographic explains variance within clusters"))
  list(summary = sm, headline = kv_table(list(`Final k` = final_k, `Elbow k` = optimal_k, `Cluster sizes` = paste(as.integer(table(cl)), collapse = " | "),
                                             `Variance explained by clustering (%)` = round(100 * km$betweenss / tss, 1), `Average silhouette at final k` = round(val$Avg_Silhouette[val$K == final_k], 3),
                                             Note = "Clusters are defined on the same six scores, so the cluster main effects in the ANOVA are circular; only the demographic and interaction terms are informative.")))
}

# ------------------------------------------------------------------------------
# helper: run jobs in parallel (fork) with a deterministic seed per job
# ------------------------------------------------------------------------------
run_jobs <- function(n, worker) {
  out <- if (N_CORES > 1 && .Platform$OS.type == "unix") parallel::mclapply(seq_len(n), worker, mc.cores = N_CORES, mc.preschedule = FALSE) else lapply(seq_len(n), worker)
  bad <- vapply(out, function(x) inherits(x, "try-error") || is.null(x), logical(1))
  if (any(bad)) cat("  ", sum(bad), "job(s) died and are reported as errors\n")
  out[!bad]
}

# ==============================================================================
# T18  MEDIATION ANALYSIS - lavaan SEM with a categorical (demographic) predictor
#      M ~ a*dummy(X);  Y ~ c'*dummy(X) + b*M;  indirect = a*b (bootstrap CI)
#      every outcome x mediator x demographic; each level is contrasted with the first (reference) level
#      (cfTestClass$perform_lavaan_mediation, run in parallel)
# ==============================================================================
test_T18 <- function(ctx) {
  jobs <- expand.grid(Outcome = OUTCOMES_PERF, Mediator = MEDIATORS_IEQ, Demographic = cat_c, stringsAsFactors = FALSE)
  jobs <- jobs[jobs$Outcome != jobs$Mediator, ]; rownames(jobs) <- NULL
  cat("Mediation models:", nrow(jobs), "| bootstrap draws each:", N_BOOT_LAVAAN, "| worker processes:", N_CORES, "\n")
  worker <- function(i) {
    j <- jobs[i, ]; set.seed(SEED + i)
    g <- guarded(quiet(scfa_conf_Analyzer$perform_lavaan_mediation(data = dat_c, demographic_var = j$Demographic, outcome_var = j$Outcome, mediator_var = j$Mediator, reference_group = NULL, n_boot = N_BOOT_LAVAAN)))
    if (!is.na(g$error) || is.null(g$value)) return(data.frame(Model_ID = i, Outcome = j$Outcome, Mediator = j$Mediator, Demographic = j$Demographic, Contrast = NA, Status = "ERROR", Message = g$error %||% "no result", stringsAsFactors = FALSE))
    r <- g$value; e <- r$estimates
    ad <- dat_c[stats::complete.cases(dat_c[, c(j$Demographic, j$Outcome, j$Mediator)]), ]
    lv <- levels(as.factor(ad[[j$Demographic]])); ref <- lv[1]; non <- lv[-1]; dn <- make.names(paste0(j$Demographic, "_", non))
    se_type <- tryCatch(lavaan::lavInspect(r$fit, "options")$se, error = function(err) NA_character_)
    row1 <- function(cond) { z <- e[cond, , drop = FALSE]; if (nrow(z)) z[1, ] else z[NA_integer_, ][1, ] }
    eb <- row1(e$op == "~" & e$lhs == j$Outcome & e$rhs == j$Mediator)
    do.call(rbind, lapply(seq_along(non), function(k) {
      ea <- row1(e$op == "~" & e$lhs == j$Mediator & e$rhs == dn[k]); ec <- row1(e$op == "~" & e$lhs == j$Outcome & e$rhs == dn[k]); ei <- row1(e$op == ":=" & e$lhs == paste0("ind_", dn[k]))
      data.frame(Model_ID = i, Outcome = j$Outcome, Mediator = j$Mediator, Demographic = j$Demographic, Reference_Level = ref, Contrast = non[k], N = nrow(ad),
        N_Reference = sum(ad[[j$Demographic]] == ref), N_Contrast = sum(ad[[j$Demographic]] == non[k]),
        A_Path = ea$est, A_SE = ea$se, A_P = ea$pvalue, B_Path = eb$est, B_SE = eb$se, B_P = eb$pvalue, C_Prime_Direct = ec$est, C_Prime_P = ec$pvalue,
        Indirect_Effect = ei$est, Indirect_SE = ei$se, Indirect_CI_Low = ei$ci.lower, Indirect_CI_High = ei$ci.upper, P_Indirect = ei$pvalue,
        Total_Effect = ec$est + ei$est, SE_Type = se_type %||% NA_character_, Status = "OK", Message = paste(substr(g$warnings, 1, 120), collapse = " | "), stringsAsFactors = FALSE)
    }))
  }
  res <- run_jobs(nrow(jobs), worker); allr <- do.call(rbind, res)
  errs <- allr[allr$Status == "ERROR", c("Model_ID", "Outcome", "Mediator", "Demographic", "Message")]; r <- allr[allr$Status == "OK", ]
  r$Small_Group_Flag <- pmin(r$N_Reference, r$N_Contrast) < SMALL_GROUP_N
  r$CI_Excludes_Zero <- !is.na(r$Indirect_CI_Low) & (r$Indirect_CI_Low > 0 | r$Indirect_CI_High < 0)
  r$P_Indirect_Holm <- holm(r$P_Indirect); r$Significant_Holm <- sig_flag(r$P_Indirect_Holm)
  r$Proportion_Mediated <- ifelse(abs(r$Total_Effect) > 1e-6, r$Indirect_Effect / r$Total_Effect, NA_real_)
  r$Pattern <- ifelse(r$CI_Excludes_Zero & !sig_flag(r$C_Prime_P), "Full mediation", ifelse(r$CI_Excludes_Zero & sig_flag(r$C_Prime_P), "Partial mediation", ifelse(sig_flag(r$C_Prime_P), "Direct effect only", "No effect")))
  r$Bootstrap_Fell_Back_To_ML <- !is.na(r$SE_Type) & r$SE_Type != "bootstrap"
  save_tbl(ctx, r, "mediation_paths", "Lavaan mediation: a, b, c' and indirect effects for every demographic contrast")
  save_tbl(ctx, errs, "failed_models", "Mediation models that failed")
  by_demo <- aggregate(cbind(Contrasts = 1, Sig_Indirect_CI = r$CI_Excludes_Zero, Sig_Holm = r$Significant_Holm) ~ Demographic + Outcome, r, sum)
  save_tbl(ctx, by_demo, "significant_indirect_by_demographic_and_outcome", "Number of contrasts with a significant indirect effect")

  fig_open(ctx)
  for (y in OUTCOMES_PERF) {                      # one readable page per outcome: the 30 strongest significant indirect effects
    s <- r[r$Outcome == y & r$CI_Excludes_Zero, ]; s <- utils::head(s[order(-abs(s$Indirect_Effect)), ], 30); if (!nrow(s)) next
    s$lab <- make.unique(paste0(short_lab(s$Demographic, 26), ": ", short_lab(s$Contrast, 18), "  |  M = ", short_lab(s$Mediator, 24)), sep = " #"); s$lab <- factor(s$lab, levels = s$lab[order(s$Indirect_Effect)])
    fig_add(ctx, ggplot(s, aes(Indirect_Effect, lab)) + geom_vline(xintercept = 0, linetype = 2, colour = "grey50") + geom_linerange(aes(xmin = Indirect_CI_Low, xmax = Indirect_CI_High), orientation = "y", colour = "grey40") +
              geom_point(aes(colour = Small_Group_Flag), size = 2.2) + scale_colour_manual(values = c(`FALSE` = "#E45756", `TRUE` = "#4C78A8"), labels = c(`FALSE` = "adequate groups", `TRUE` = "a group has n < 5"), name = NULL) +
              labs(title = paste("Indirect effects with bootstrap 95% CI excluding zero -", short_lab(y, 50)), subtitle = "30 strongest (demographic level vs reference level, via the mediator)", x = "Indirect effect (a*b)", y = NULL) + theme_ss(7.5)) }
  fig_add(ctx, ggplot(by_demo, aes(short_lab(Demographic, 36), short_lab(Outcome, 30), fill = Sig_Indirect_CI)) + geom_tile(colour = "white") + geom_text(aes(label = paste0(Sig_Indirect_CI, "/", Contrasts)), size = 3) + scale_fill_viridis_c(direction = -1, name = "significant") +
            labs(title = "Significant indirect effects per demographic and outcome", subtitle = "labels = significant contrasts / contrasts tested (summed over the 3 mediators)", x = NULL, y = NULL) + theme_ss(8) + theme(axis.text.x = element_text(angle = 45, hjust = 1)))
  fig_close(ctx)
  top <- r[which.max(abs(r$Indirect_Effect)), ]
  list(summary = summ_row(DS_C, "Indirect effect (demographic -> mediator -> outcome), bootstrap CI (raw) / z-test with Holm", nrow(r), sum(r$CI_Excludes_Zero), sum(r$Significant_Holm), "Indirect effect a*b (z-score units)", r$Indirect_Effect, NULL,
                          sprintf("%s -> %s -> %s (%s: %s, ind = %.2f)", top$Demographic, short_lab(top$Mediator, 18), short_lab(top$Outcome, 18), top$Demographic, top$Contrast, top$Indirect_Effect), "Bootstrap 95% CI of a*b excludes 0 (raw); Holm column uses the lavaan z-test p-value"),
       headline = kv_table(list(`Mediation models` = length(unique(r$Model_ID)), `Contrast-level indirect effects` = nrow(r), `Models that failed` = nrow(errs), `Contrasts involving a group with n < 5` = sum(r$Small_Group_Flag),
                                `Significant indirect effects that involve a small group` = sum(r$CI_Excludes_Zero & r$Small_Group_Flag), `Fits that fell back to ML standard errors` = sum(r$Bootstrap_Fell_Back_To_ML),
                                Note = "Mediation with a demographic X is statistical, not causal. Sparse categories make bootstrap intervals unstable; check Small_Group_Flag.")))
}

# ==============================================================================
# T19  MEDIATION ANALYSIS - numeric IEQ predictor, regression-based, bootstrap CI of a*b
#      (cfTestClass$perform_mediation_moderation_analysis with no moderator)
# ==============================================================================
test_T19 <- function(ctx) {
  jobs <- expand.grid(Outcome = OUTCOMES_PERF, Predictor = PREDICTORS_IEQ, Mediator = MEDIATORS_IEQ, stringsAsFactors = FALSE)
  jobs <- jobs[jobs$Predictor != jobs$Outcome & jobs$Predictor != jobs$Mediator & jobs$Mediator != jobs$Outcome, ]; rownames(jobs) <- NULL
  cat("Mediation models:", nrow(jobs), "| bootstrap draws each:", N_BOOT_MEDIATION, "\n")
  worker <- function(i) {
    j <- jobs[i, ]; set.seed(SEED + i)
    g <- guarded(quiet(scfa_conf_Analyzer$perform_mediation_moderation_analysis(data = dat_c, demographic_var = j$Predictor, outcome_var = j$Outcome, mediator_var = j$Mediator, moderator_var = NULL, n_boot = N_BOOT_MEDIATION, alpha = ALPHA)))
    if (!is.na(g$error) || is.null(g$value$mediation)) return(data.frame(Model_ID = i, Outcome = j$Outcome, Predictor = j$Predictor, Mediator = j$Mediator, Status = "ERROR", Message = g$error %||% "no result", stringsAsFactors = FALSE))
    m <- g$value$mediation; ci <- m$indirect_cis
    data.frame(Model_ID = i, Outcome = j$Outcome, Predictor = j$Predictor, Mediator = j$Mediator, N = sum(stats::complete.cases(dat_c[, c(j$Outcome, j$Predictor, j$Mediator)])),
      Total_Effect_c = unname(m$total_effects), Total_P = unname(m$total_ps), A_Path = unname(m$a_effects), A_P = unname(m$a_ps), B_Path = unname(m$b_effect), B_P = unname(m$b_p),
      Direct_Effect_c_prime = unname(m$direct_effects), Direct_P = unname(m$direct_ps), Indirect_Effect = unname(m$indirect_effects), Indirect_CI_Low = unname(ci[1, 1]), Indirect_CI_High = unname(ci[2, 1]),
      Proportion_Mediated = unname(m$proportion_mediated), Status = "OK", Message = paste(substr(g$warnings, 1, 120), collapse = " | "), stringsAsFactors = FALSE)
  }
  allr <- do.call(rbind, run_jobs(nrow(jobs), worker)); errs <- allr[allr$Status == "ERROR", ]; r <- allr[allr$Status == "OK", ]
  r$CI_Excludes_Zero <- r$Indirect_CI_Low > 0 | r$Indirect_CI_High < 0
  r$P_Joint_Significance <- pmax(r$A_P, r$B_P); r$P_Joint_Holm <- holm(r$P_Joint_Significance); r$Significant_Holm <- sig_flag(r$P_Joint_Holm)
  r$Pattern <- ifelse(r$CI_Excludes_Zero & !sig_flag(r$Direct_P), "Full mediation", ifelse(r$CI_Excludes_Zero & sig_flag(r$Direct_P), "Partial mediation", ifelse(sig_flag(r$Direct_P), "Direct effect only", "No effect")))
  save_tbl(ctx, r, "mediation_results", "Numeric-predictor mediation: total, a, b, direct and indirect effects")
  save_tbl(ctx, errs, "failed_models", "Mediation models that failed")
  fig_open(ctx)
  f <- r; f$lab <- make.unique(paste0(short_lab(f$Predictor, 22), " -> ", short_lab(f$Mediator, 22), " -> ", short_lab(f$Outcome, 16)), sep = " #"); f$lab <- factor(f$lab, levels = f$lab[order(f$Indirect_Effect)])
  fig_add(ctx, ggplot(f, aes(Indirect_Effect, lab)) + geom_vline(xintercept = 0, linetype = 2, colour = "grey50") + geom_linerange(aes(xmin = Indirect_CI_Low, xmax = Indirect_CI_High), orientation = "y", colour = "grey40") +
            geom_point(aes(colour = CI_Excludes_Zero), size = 2) + scale_colour_manual(values = c(`TRUE` = "#E45756", `FALSE` = "grey40"), name = "CI excludes 0") +
            labs(title = "Indirect effects (a*b) with bootstrap 95% CI", x = "Indirect effect", y = NULL) + theme_ss(7))
  pd <- rbind(data.frame(Model = f$lab, Path = "Total (c)", Effect = f$Total_Effect_c), data.frame(Model = f$lab, Path = "Direct (c')", Effect = f$Direct_Effect_c_prime), data.frame(Model = f$lab, Path = "Indirect (a*b)", Effect = f$Indirect_Effect))
  fig_add(ctx, ggplot(pd, aes(Effect, Model, colour = Path)) + geom_vline(xintercept = 0, linetype = 2, colour = "grey60") + geom_point(size = 1.8) +
            labs(title = "Total, direct and indirect effects for every mediation model", x = "Effect (z-score units)", y = NULL, colour = NULL) + theme_ss(7))
  fig_close(ctx)
  top <- r[which.max(abs(r$Indirect_Effect)), ]
  list(summary = summ_row(DS_C, "Indirect effect (IEQ predictor -> mediator -> outcome), bootstrap CI (raw) / joint-significance test with Holm", nrow(r), sum(r$CI_Excludes_Zero), sum(r$Significant_Holm), "Indirect effect a*b (z-score units)", r$Indirect_Effect, NULL,
                          sprintf("%s -> %s -> %s (ind = %.2f)", short_lab(top$Predictor, 20), short_lab(top$Mediator, 20), short_lab(top$Outcome, 16), top$Indirect_Effect), "Bootstrap 95% CI of a*b excludes 0 (raw); Holm is applied to max(p_a, p_b)"),
       headline = kv_table(list(`Models` = nrow(r), `Models that failed` = nrow(errs), `Patterns` = paste(names(table(r$Pattern)), table(r$Pattern), collapse = "; "),
                                Note = "The class returns only the bootstrap CI for a*b (no bootstrap p-value); Holm therefore uses the joint-significance p = max(p_a, p_b). Cross-sectional data: mediation is statistical, not causal.")))
}

# ==============================================================================
# T20  MODERATION ANALYSIS - does a categorical variable change the slope of an IEQ predictor?
#      outcome ~ predictor * moderator  vs  outcome ~ predictor + moderator   (omnibus nested F-test)
#      one model per outcome x predictor x moderator (the original repeated each once per mediator)
# ==============================================================================
test_T20 <- function(ctx) {
  mods <- intersect(MODERATORS_CAT, cat_c); rows <- list(); slopes <- list(); dl <- list()
  for (y in OUTCOMES_PERF) for (x in PREDICTORS_IEQ) { if (x == y) next
    for (m in mods) {
      d <- data.frame(yy = dat_c[[y]], xx = dat_c[[x]], mm = dat_c[[m]]); d <- d[stats::complete.cases(d), ]; d$mm <- droplevels(factor(d$mm))
      if (nlevels(d$mm) < 2) next
      add <- stats::lm(yy ~ xx + mm, d); int <- stats::lm(yy ~ xx * mm, d); a <- stats::anova(add, int); ok <- !is.na(a$Df[2]) && a$Df[2] > 0; tn <- table(d$mm)
      sl <- tryCatch(suppressWarnings(suppressMessages(as.data.frame(summary(emmeans::emtrends(int, "mm", var = "xx"), infer = c(TRUE, TRUE))))), error = function(e) NULL)
      key <- paste(y, x, m, sep = "|")
      rows[[length(rows) + 1]] <- data.frame(Outcome = y, Predictor = x, Moderator = m, N = nrow(d), N_Levels = nlevels(d$mm), Min_Group_N = min(tn), R2_Additive = summary(add)$r.squared, R2_Interaction = summary(int)$r.squared,
        Delta_R2 = summary(int)$r.squared - summary(add)$r.squared, F_Interaction = if (ok) a$F[2] else NA_real_, df1 = if (ok) a$Df[2] else NA_real_, df2 = if (ok) a$Res.Df[2] else NA_real_, P_Interaction = if (ok) a$`Pr(>F)`[2] else NA_real_,
        Slope_Min = if (!is.null(sl)) min(sl$xx.trend, na.rm = TRUE) else NA_real_, Slope_Max = if (!is.null(sl)) max(sl$xx.trend, na.rm = TRUE) else NA_real_, Aliased_Terms = sum(is.na(stats::coef(int))), stringsAsFactors = FALSE)
      if (!is.null(sl)) slopes[[length(slopes) + 1]] <- data.frame(Outcome = y, Predictor = x, Moderator = m, Level = as.character(sl$mm), N_Level = as.integer(tn[as.character(sl$mm)]), Slope = sl$xx.trend, SE = sl$SE, df = sl$df, CI_Low = sl$lower.CL, CI_High = sl$upper.CL, t = sl$t.ratio, P_Value = sl$p.value, stringsAsFactors = FALSE)
      dl[[key]] <- d
    } }
  r <- do.call(rbind, rows); sl <- do.call(rbind, slopes)
  r$P_Holm <- holm(r$P_Interaction); r$Significant <- sig_flag(r$P_Interaction); r$Significant_Holm <- sig_flag(r$P_Holm); r$Small_Group_Flag <- r$Min_Group_N < SMALL_GROUP_N; r$Effect_Magnitude <- interp_R2(r$Delta_R2)
  save_tbl(ctx, r, "moderation_models", "Moderation: omnibus F-test of predictor x moderator interaction")
  save_tbl(ctx, sl, "simple_slopes", "Slope of the predictor within each moderator level (from the interaction model)")
  fig_open(ctx)
  hm <- r; hm$Grouping <- hm$Moderator; hm$Outcome <- paste(short_lab(hm$Outcome, 22), "|", short_lab(hm$Predictor, 26)); hm$lp <- -log10(pmax(hm$P_Interaction, 1e-12)); hm$P_Value <- hm$P_Interaction
  fig_add(ctx, heat_group(hm, "lp", "Moderation: -log10(p) of the predictor x moderator interaction", "-log10 p", subtitle = "rows = outcome | predictor, columns = moderator.  *  raw p < .05    **  Holm p < .05"))
  ss <- r[r$Significant, ]; ss <- ss[order(ss$P_Interaction), ]
  for (i in utils::head(seq_len(nrow(ss)), MAX_FIG_SIG)) { d <- dl[[paste(ss$Outcome[i], ss$Predictor[i], ss$Moderator[i], sep = "|")]]; big <- names(which(table(d$mm) >= 3)); d$mm <- short_lab(as.character(d$mm), 26)
    fig_add(ctx, ggplot(d, aes(xx, yy, colour = mm)) + geom_point(alpha = .6, size = 1.3) + geom_smooth(data = d[d$mm %in% short_lab(big, 26), ], method = "lm", formula = y ~ x, se = FALSE, linewidth = .7) +
              labs(title = sprintf("%s ~ %s x %s", short_lab(ss$Outcome[i], 30), short_lab(ss$Predictor[i], 30), short_lab(ss$Moderator[i], 30)), subtitle = sprintf("interaction F(%d, %d) = %.2f, p = %s, ΔR² = %.3f%s", ss$df1[i], ss$df2[i], ss$F_Interaction[i], fmt_p(ss$P_Interaction[i]), ss$Delta_R2[i], if (ss$Small_Group_Flag[i]) " | small group(s)" else ""),
                   x = short_lab(ss$Predictor[i], 55), y = short_lab(ss$Outcome[i], 55), colour = NULL) + theme_ss(9) + guides(colour = guide_legend(nrow = 3))) }
  fig_close(ctx)
  top <- r[which.max(r$Delta_R2), ]
  list(summary = summ_row(DS_C, "Predictor x moderator interaction (nested F-test) for every outcome x IEQ predictor x moderator", nrow(r), sum(r$Significant, na.rm = TRUE), sum(r$Significant_Holm, na.rm = TRUE), "Delta R2 (interaction)", r$Delta_R2, interp_R2,
                          sprintf("%s ~ %s x %s (dR2 = %.3f)", short_lab(top$Outcome, 18), short_lab(top$Predictor, 22), short_lab(top$Moderator, 22), top$Delta_R2), "Slope of the predictor differs across moderator levels"),
       headline = kv_table(list(`Interaction models` = nrow(r), `Models with a moderator group of n < 5` = sum(r$Small_Group_Flag), `Significant (raw) models with a small group` = sum(r$Significant & r$Small_Group_Flag, na.rm = TRUE),
                                Note = "Omnibus F replaces the original per-dummy p-values (one test per model instead of one per dummy).")))
}

# ==============================================================================
# T21  SENSITIVITY / ROBUSTNESS ANALYSIS  (cfTestClass$perform_sensitivity_analysis)
#      outlier influence (IQR rule), missing-data handling, assumption checks, subgroup stability
#      outcome ~ the IEQ predictors (the outcome itself is excluded from its own predictors)
# ==============================================================================
test_T21 <- function(ctx) {
  outl <- list(); scen <- list(); cfs <- list(); asm <- list(); subg <- list(); diag <- list()
  for (y in OUTCOMES_PERF) {
    xs <- setdiff(PREDICTORS_IEQ, y)
    res <- quiet(scfa_conf_Analyzer$perform_sensitivity_analysis(data = dat_c, model_type = "linear", dependent_var = y, independent_vars = xs, outlier_method = "iqr", missing_data_methods = c("listwise", "mean_imputation"), alpha = ALPHA))
    n0 <- sum(stats::complete.cases(dat_c[, c(y, xs)]))
    for (v in names(res$outlier_analysis$outlier_info)) { o <- res$outlier_analysis$outlier_info[[v]]; outl[[length(outl) + 1]] <- data.frame(Outcome = y, Predictor = v, N_Outliers = o$n_outliers, Pct_Outliers = o$outlier_percentage, stringsAsFactors = FALSE) }
    imp <- res$outlier_analysis$impact_on_models
    add_scen <- function(nm, n, obj) { scen[[length(scen) + 1]] <<- data.frame(Outcome = y, Scenario = nm, N = n, R2 = obj$r_squared, Adj_R2 = obj$adj_r_squared, stringsAsFactors = FALSE)
      cm <- obj$coefficients; cfs[[length(cfs) + 1]] <<- data.frame(Outcome = y, Scenario = nm, Term = rownames(cm), Estimate = cm[, 1], SE = cm[, 2], P_Value = cm[, 4], row.names = NULL, stringsAsFactors = FALSE) }
    add_scen("Original (all cases)", n0, imp$original)
    for (nm in setdiff(names(imp), "original")) { v <- sub("_clean$", "", nm); add_scen(paste("Outliers of", short_lab(v, 30), "removed"), n0 - res$outlier_analysis$outlier_info[[v]]$n_outliers, imp[[nm]]) }
    for (nm in names(res$missing_data_analysis)) { mm <- res$missing_data_analysis[[nm]]; add_scen(if (nm == "listwise") "Listwise deletion" else "Mean imputation", mm$n_obs, mm) }
    for (nm in names(res$assumption_validation)) { a <- res$assumption_validation[[nm]]; if (!is.null(a$p_value)) asm[[length(asm) + 1]] <- data.frame(Outcome = y, Assumption = if (nm == "normality") "Normality of residuals" else "Homoscedasticity", Test = a$test, Statistic = as.numeric(a$statistic), P_Value = a$p_value, Assumption_Violated = sig_flag(a$p_value), stringsAsFactors = FALSE) }
    for (sv in names(res$subgroup_analysis)) for (lv in names(res$subgroup_analysis[[sv]]$level_models)) { lm_ <- res$subgroup_analysis[[sv]]$level_models[[lv]]; subg[[length(subg) + 1]] <- data.frame(Outcome = y, Subgroup_Variable = sv, Level = lv, N = lm_$n_obs, R2 = lm_$r_squared, stringsAsFactors = FALSE) }
    diag[[y]] <- list(fit = stats::lm(stats::reformulate(bt(xs), bt(y)), data = dat_c[stats::complete.cases(dat_c[, c(y, xs)]), ]), xs = xs)
  }
  outl <- do.call(rbind, outl); sc <- do.call(rbind, scen); cf <- do.call(rbind, cfs); asm <- do.call(rbind, asm); subg <- do.call(rbind, subg)
  base <- sc[sc$Scenario == "Original (all cases)", c("Outcome", "R2")]; names(base)[2] <- "R2_Original"; sc <- merge(sc, base, by = "Outcome"); sc$Delta_R2_vs_Original <- sc$R2 - sc$R2_Original
  b0 <- cf[cf$Scenario == "Original (all cases)", c("Outcome", "Term", "Estimate", "P_Value")]; names(b0)[3:4] <- c("Estimate_Original", "P_Original")
  cf <- merge(cf, b0, by = c("Outcome", "Term")); cf$Change_vs_Original <- cf$Estimate - cf$Estimate_Original
  cf$Sign_Changed <- sign(cf$Estimate) != sign(cf$Estimate_Original); cf$Significance_Changed <- sig_flag(cf$P_Value) != sig_flag(cf$P_Original); cf$Conclusion_Changed <- (cf$Sign_Changed | cf$Significance_Changed) & cf$Term != "(Intercept)"
  cf <- cf[order(cf$Outcome, cf$Scenario, cf$Term), ]
  save_tbl(ctx, outl, "outlier_counts", "Outliers per predictor (1.5 x IQR rule)")
  save_tbl(ctx, sc[order(sc$Outcome, sc$Scenario), ], "scenario_fit", "Model fit under every sensitivity scenario")
  save_tbl(ctx, cf, "scenario_coefficients", "Coefficients under every scenario (change vs the original model)")
  save_tbl(ctx, asm, "assumption_checks", "Regression assumption checks (Shapiro-Wilk, Breusch-Pagan)")
  save_tbl(ctx, subg, "subgroup_stability", "R2 of the same model inside demographic subgroups")

  fig_open(ctx)
  for (y in OUTCOMES_PERF) { f <- diag[[y]]$fit
    fig_add(ctx, local({ ff <- f; yy <- y; function() { op <- par(mfrow = c(2, 2), oma = c(0, 0, 3, 0)); on.exit(par(op)); plot(ff, which = c(1, 2, 3, 5), pch = 16, col = "#4C78A8AA"); mtext(paste("Sensitivity analysis diagnostics -", short_lab(yy, 60)), outer = TRUE, font = 2) } }))
    d <- sc[sc$Outcome == y, ]; d$Scenario <- factor(short_lab(d$Scenario, 46), levels = rev(short_lab(d$Scenario, 46)))
    fig_add(ctx, ggplot(d, aes(R2, Scenario)) + geom_col(fill = "#4C78A8") + geom_text(aes(label = sprintf("%.3f (N=%d)", R2, N)), hjust = 1.05, colour = "white", size = 3) + labs(title = paste("R² under each scenario -", short_lab(y, 60)), x = "R²", y = NULL) + theme_ss(9))
    cc <- cf[cf$Outcome == y & cf$Term != "(Intercept)", ]; cc$Scenario <- short_lab(cc$Scenario, 30); cc$Term <- short_lab(cc$Term, 34)
    fig_add(ctx, ggplot(cc, aes(Estimate, Scenario, colour = Conclusion_Changed)) + geom_vline(xintercept = 0, linetype = 2, colour = "grey60") + geom_linerange(aes(xmin = Estimate - 1.96 * SE, xmax = Estimate + 1.96 * SE), orientation = "y") + geom_point(size = 1.8) +
              scale_colour_manual(values = c(`FALSE` = "grey35", `TRUE` = "#E45756"), name = "conclusion changed") + facet_wrap(~Term, scales = "free_x", ncol = 2) +
              labs(title = paste("Coefficient stability -", short_lab(y, 60)), subtitle = "estimate +/- 1.96 SE under each scenario", x = NULL, y = NULL) + theme_ss(7)) }
  fig_close(ctx)

  alt <- sc[sc$Scenario != "Original (all cases)", ]; chg <- aggregate(Conclusion_Changed ~ Outcome + Scenario, cf, any); alt <- merge(alt, chg, by = c("Outcome", "Scenario"))
  tm <- alt[which.max(abs(alt$Delta_R2_vs_Original)), ]
  sm <- rbind(summ_row(DS_C, "Does any alternative scenario (outlier removal / missing-data method) change a predictor's sign or significance?", nrow(alt), sum(alt$Conclusion_Changed), NA_integer_, "|Delta R2| vs original model", alt$Delta_R2_vs_Original, interp_R2,
                       sprintf("%s: %s (dR2 = %.3f)", short_lab(tm$Outcome, 22), short_lab(tm$Scenario, 40), tm$Delta_R2_vs_Original), "Conclusion changed (sign or p<.05 status of a predictor)"),
              summ_row(DS_C, "Regression assumption checks (normality of residuals, homoscedasticity)", nrow(asm), sum(asm$Assumption_Violated), NA_integer_, NA_character_, NULL, NULL, NA_character_, "Assumption violated (p < .05)"))
  list(summary = sm, headline = kv_table(list(`Outcomes` = paste(OUTCOMES_PERF, collapse = "; "), `Scenarios compared with the original model` = nrow(alt), `Scenarios that changed a conclusion` = sum(alt$Conclusion_Changed),
                                             `Assumption checks violated` = paste(sum(asm$Assumption_Violated), "of", nrow(asm)),
                                             `Missing values in the analysed variables` = sum(is.na(dat_c[num_c])),
                                             Note = "With no missing values in the analysed variables, listwise deletion and mean imputation reproduce the original model exactly.")))
}

# ==============================================================================
# T22  THEMATIC ANALYSIS  (exploratory factor analysis + correlation-distance hierarchical clustering,
#      cross-validated with the Adjusted Rand Index)      thematicAnalysisClass
#        continuous factor scores -> Pearson correlations
#        ranked Likert items      -> polychoric correlations
# ==============================================================================
test_T22 <- function(ctx) {
  tc <- quiet(thematicAnalysisClass$new(input = dat_c))
  to <- quiet(thematicAnalysisClass$new(input = dat_r, unique_threshold = 10))
  cat("Continuous variables:", paste(tc$continuous_cols, collapse = ", "), "\n")
  cat("Ordinal variables   :", paste(to$ordinal_cols, collapse = ", "), "\n")
  runs <- list(
    Continuous = guarded(quiet(tc$perform_thematic_analysis(variables = tc$continuous_cols, cor_type = "pearson",    rotation = "oblimin", fm = "minres", cluster_method = "ward.D2", plot = FALSE))),
    Ranked     = guarded(quiet(to$perform_thematic_analysis(variables = to$ordinal_cols,    cor_type = "polychoric", rotation = "oblimin", fm = "minres", cluster_method = "ward.D2", plot = FALSE))))
  kmo_lab <- function(m) as.character(cut(m, c(-Inf, .5, .6, .7, .8, .9, Inf), c("Unacceptable", "Miserable", "Mediocre", "Middling", "Meritorious", "Marvellous"), right = FALSE))
  out <- list(fact = list(), kmo = list(), load = list(), var = list(), fit = list(), phi = list(), clu = list(), xv = list()); sm <- list(); pl <- list()
  for (lb in names(runs)) {
    g <- runs[[lb]]
    if (!is.na(g$error) || is.null(g$value)) { cat("  [", lb, "] thematic analysis failed:", g$error, "\n"); next }
    r <- g$value; ff <- r$factorability; e <- r$efa; fa <- e$fa_result; cl <- r$clustering; cv <- r$cross_validation; pa <- r$parallel_analysis
    out$fact[[lb]] <- data.frame(Dataset = lb, Correlation_Type = r$cor_type, N_Complete_Cases = ff$n_obs, N_Variables = length(r$variables), KMO_Overall = ff$kmo$MSA, KMO_Label = kmo_lab(ff$kmo$MSA),
                                 Bartlett_ChiSq = unname(ff$bartlett$chisq), Bartlett_df = unname(ff$bartlett$df), P_Bartlett = ff$bartlett$p.value, Suitable_For_FA = ff$bartlett$p.value < ALPHA && ff$kmo$MSA >= .5, stringsAsFactors = FALSE)
    out$kmo[[lb]] <- data.frame(Dataset = lb, Variable = names(ff$kmo$MSAi), MSA = unname(ff$kmo$MSAi), stringsAsFactors = FALSE)
    L <- e$loadings_matrix; ta <- e$theme_assignment
    out$load[[lb]] <- data.frame(Dataset = lb, Variable = rownames(L), as.data.frame(L, check.names = FALSE), Communality = unname(fa$communality[rownames(L)]), Uniqueness = unname(fa$uniquenesses[rownames(L)]),
                                 Dominant_Theme = ta$Dominant_Theme[match(rownames(L), ta$Variable)], Dominant_Loading = ta$Loading[match(rownames(L), ta$Variable)], Loading_Strength = ta$Loading_Strength[match(rownames(L), ta$Variable)], row.names = NULL, stringsAsFactors = FALSE)
    out$var[[lb]] <- cbind(Dataset = lb, e$variance_explained, stringsAsFactors = FALSE)
    rm_ <- fa$RMSEA
    out$fit[[lb]] <- data.frame(Dataset = lb, N_Themes = e$n_factors, Suggested_By_Parallel_Analysis = (pa$suggested_n_factors %||% NA), Rotation = "oblimin", Method = "minres", N_Obs = e$n_obs,
                                Fit_ChiSq = fa$STATISTIC %||% NA_real_, Fit_df = fa$dof %||% NA_real_, P_Fit = fa$PVAL %||% NA_real_, TLI = fa$TLI %||% NA_real_, RMSEA = if (length(rm_)) unname(rm_[1]) else NA_real_,
                                RMSEA_Low = if (length(rm_) > 1) unname(rm_[2]) else NA_real_, RMSEA_High = if (length(rm_) > 2) unname(rm_[3]) else NA_real_, RMSR = fa$rms %||% NA_real_, Heywood_Case = isTRUE(e$heywood_case), stringsAsFactors = FALSE)
    if (!is.null(fa$Phi)) out$phi[[lb]] <- cbind(Dataset = lb, mat_to_df(as.matrix(fa$Phi), "Theme"), stringsAsFactors = FALSE)
    out$clu[[lb]] <- cbind(Dataset = lb, cl$cluster_assignment, stringsAsFactors = FALSE)
    out$xv[[lb]] <- cbind(Dataset = lb, cv$comparison_table, Percent_Agreement = cv$percent_agreement, Adjusted_Rand_Index = cv$adjusted_rand_index, stringsAsFactors = FALSE)
    cumv <- tail(stats::na.omit(e$variance_explained$Cumulative_Variance), 1)
    sm[[lb]] <- summ_row(lb, "Suitability for factor analysis (Bartlett) and agreement between EFA themes and variable clusters (ARI)", 1, as.integer(ff$bartlett$p.value < ALPHA), NA_integer_, "Adjusted Rand Index (EFA vs clustering)", cv$adjusted_rand_index, NULL,
                         sprintf("%d theme(s), %.0f%% cumulative variance, KMO = %.2f (%s), EFA-cluster agreement %.0f%% (ARI %.2f)", e$n_factors, 100 * (cumv %||% NA_real_), ff$kmo$MSA, kmo_lab(ff$kmo$MSA), cv$percent_agreement, cv$adjusted_rand_index), "Bartlett's test of sphericity rejects an identity correlation matrix")
    pl[[lb]] <- r
  }
  for (nm in names(out)) if (length(out[[nm]])) save_tbl(ctx, bind_fill(out[[nm]]), switch(nm, fact = "factorability", kmo = "kmo_per_variable", load = "theme_loadings", var = "variance_explained", fit = "efa_fit", phi = "theme_correlations", clu = "variable_clusters", xv = "efa_vs_cluster_crossvalidation"),
                                   c(fact = "Factorability: KMO and Bartlett's test", kmo = "KMO measure of sampling adequacy per variable", load = "EFA loadings, communalities and dominant theme", var = "Variance explained per theme",
                                     fit = "EFA model fit", phi = "Correlations between themes (oblimin)", clu = "Hierarchical clustering of the variables", xv = "Cross-validation of EFA themes against clusters")[[nm]])
  fig_open(ctx)
  for (lb in names(pl)) { r <- pl[[lb]]; e <- r$efa; fa <- e$fa_result
    pa <- r$parallel_analysis$parallel_analysis
    if (!is.null(pa) && !is.null(pa$fa.values)) { d <- data.frame(Factor = seq_along(pa$fa.values), Observed = pa$fa.values, Simulated = if (!is.null(pa$fa.sim)) pa$fa.sim[seq_along(pa$fa.values)] else NA_real_)
      fig_add(ctx, ggplot(reshape2::melt(d, id.vars = "Factor"), aes(Factor, value, colour = variable, linetype = variable)) + geom_hline(yintercept = 0, colour = "grey80") + geom_line() + geom_point() + geom_vline(xintercept = e$n_factors + .5, colour = "#E45756", linetype = 3) +
                scale_colour_manual(values = c(Observed = "#2166AC", Simulated = "grey40"), name = NULL) + scale_linetype_manual(values = c(Observed = 1, Simulated = 2), name = NULL) +
                labs(title = paste0("Parallel analysis scree plot - ", lb, " data (", r$cor_type, " correlations)"), subtitle = sprintf("suggested themes = %d (dotted line marks the number retained)", r$parallel_analysis$suggested_n_factors), x = "Factor number", y = "Eigenvalue") + theme_ss(10)) }
    L <- reshape2::melt(cbind(Variable = rownames(e$loadings_matrix), as.data.frame(e$loadings_matrix)), id.vars = "Variable", variable.name = "Theme", value.name = "Loading")
    ordv <- e$theme_assignment[order(e$theme_assignment$Dominant_Theme, -abs(e$theme_assignment$Loading)), "Variable"]; lm40 <- lab_map(ordv, 46)
    L$Variable <- factor(lm40[L$Variable], levels = rev(unname(lm40))); L$lab <- ifelse(abs(L$Loading) >= .3, sprintf("%.2f", L$Loading), "")
    fig_add(ctx, gg_heat(L, "Theme", "Variable", "Loading", "lab", paste0("EFA loadings - ", lb, " data"), sprintf("%d theme(s), oblimin rotation, minres; loadings >= .30 printed", e$n_factors), "Loading", midpoint = 0, limits = c(-1, 1), text_size = 3))
    fig_add(ctx, local({ rr <- r; lbl <- lb; function() { hc <- rr$clustering$hclust_obj; hc$labels <- short_lab(hc$labels, 44); op <- par(mar = c(17, 4, 4, 2)); on.exit(par(op))
      plot(hc, hang = -1, cex = .75, xlab = "", sub = "", main = paste0("Hierarchical clustering of the variables - ", lbl, " data (distance = 1 - |r|, Ward.D2)")); stats::rect.hclust(hc, k = rr$clustering$k, border = "#E45756") } }))
    fig_add(ctx, local({ ff_ <- fa; lbl <- lb; function() psych::fa.diagram(ff_, main = paste0("Factor diagram - ", lbl, " data"), cut = .3, simple = TRUE) })) }
  fig_close(ctx)
  sm <- bind_fill(sm)
  list(summary = sm, headline = kv_table(list(`Continuous variables` = length(tc$continuous_cols), `Ordinal variables` = length(to$ordinal_cols),
                                             `Datasets analysed successfully` = paste(names(pl), collapse = " + "), Note = "Themes are exploratory; cross-validation (ARI) shows how stable the EFA grouping is against an independent clustering of the same variables.")))
}


# ==============================================================================
# 4. EXECUTE THE TESTS  (order matters: T13 feeds T14, T04 feeds T15)
# ==============================================================================
run_test("T01", "Descriptive statistics",                test_T01)
run_test("T02", "Pearson correlation",                   test_T02)
run_test("T03", "Multiple linear regression",            test_T03)
run_test("T04", "ANCOVA demographic covariates",         test_T04)
run_test("T05", "Independent t-test",                    test_T05)
run_test("T06", "Mann-Whitney U",                        test_T06)
run_test("T07", "Kolmogorov-Smirnov two-sample",         test_T07)
run_test("T08", "Kruskal-Wallis with post hoc",          test_T08)
run_test("T09", "Levene variance homogeneity",           test_T09)
run_test("T10", "Anderson-Darling k-sample",             test_T10)
run_test("T11", "Chi-square with Fisher fallback",       test_T11)
run_test("T12", "Kendall tau-b",                         test_T12)
run_test("T13", "Goodman-Kruskal gamma",                 test_T13)
run_test("T14", "Ordinal logistic regression",           test_T14)
run_test("T15", "Stratified regression",                 test_T15)
run_test("T16", "Response surface methodology",          test_T16)
run_test("T17", "K-means cluster analysis",              test_T17)
run_test("T18", "Mediation lavaan demographic X",        test_T18)
run_test("T19", "Mediation numeric X bootstrap",         test_T19)
run_test("T20", "Moderation interaction",                test_T20)
run_test("T21", "Sensitivity robustness analysis",       test_T21)
run_test("T22", "Thematic analysis",                     test_T22)

# ==============================================================================
# 5. CROSS-TEST SUMMARY, COMPARATIVE TABLES, DATA-QUALITY FLAGS, README, MERGED FIGURES
# ==============================================================================
FAMILY <- c(T01 = "Description", T02 = "Association (continuous)", T03 = "Regression / model fit", T04 = "Regression / adjusted group effect",
            T05 = "Group difference (means)", T06 = "Group difference (ranks / location)", T07 = "Group difference (whole distribution)",
            T08 = "Group difference (ranks / location, 3+ groups)", T09 = "Group difference (variance)", T10 = "Group difference (whole distribution)",
            T11 = "Association (categorical)", T12 = "Association (ordinal)", T13 = "Association (ordinal)", T14 = "Regression / model fit (ordinal)",
            T15 = "Regression / heterogeneity across strata", T16 = "Response surface (model fit)", T17 = "Clustering / structure", T18 = "Mediation",
            T19 = "Mediation", T20 = "Moderation (interaction)", T21 = "Robustness", T22 = "Latent structure")
LOC_TESTS <- c("Independent t-test (Welch)", "Mann-Whitney U", "Kruskal-Wallis", "ANCOVA (adjusted covariate effect)")
DIS_TESTS <- c("Kolmogorov-Smirnov", "Anderson-Darling k-sample")
VAR_TESTS <- c("Levene (variance)")
kappa2 <- function(a, b) { tb <- table(factor(a, c(FALSE, TRUE)), factor(b, c(FALSE, TRUE))); n <- sum(tb); po <- sum(diag(tb)) / n; pe <- sum(rowSums(tb) * colSums(tb)) / n^2; if (pe >= 1) NA_real_ else (po - pe) / (1 - pe) }

finalize_run <- function() {
  if (!length(REG$summary_rows)) return(invisible(NULL))
  ctx <- new_ctx("00", "Summary and Comparison"); say("===== 00  Master summary and cross-test comparison =====")

  # ---- master summary: one row per test x dataset ---------------------------------
  master <- bind_fill(unname(REG$summary_rows[sort(names(REG$summary_rows))]))
  master$Family <- FAMILY[master$Test_ID]
  master$Component <- ifelse(is.na(master$What_It_Tests), NA_character_, short_lab(gsub(" for every.*$| \\(only after.*$", "", master$What_It_Tests), 70))   # short label to tell apart several rows of one test
  master$Significant_Retained_After_Holm_Pct <- ifelse(!is.na(master$N_Significant_Raw) & master$N_Significant_Raw > 0 & !is.na(master$N_Significant_Holm), round(100 * master$N_Significant_Holm / master$N_Significant_Raw, 1), NA_real_)
  cols <- c("Test_ID", "Test_Name", "Family", "Dataset", "Component", "What_It_Tests", "N_Analyses", "N_Significant_Raw", "N_Significant_Holm", "Pct_Significant_Raw", "Pct_Significant_Holm", "Significant_Retained_After_Holm_Pct",
            "Effect_Size_Metric", "Median_Abs_Effect", "Max_Abs_Effect", "Median_Effect_Magnitude", "Strongest_Result", "Significant_Means", "Status", "Runtime_sec", "N_Tables", "N_Figure_Pages", "N_Warnings", "Output_Folder")
  master <- master[, intersect(cols, names(master)), drop = FALSE]; rownames(master) <- NULL
  save_tbl(ctx, master, "Master_Summary_All_Tests", "Master summary: one row per test and dataset")
  compact <- master[, intersect(c("Test_ID", "Test_Name", "Dataset", "Component", "N_Analyses", "N_Significant_Raw", "N_Significant_Holm", "Pct_Significant_Raw", "Pct_Significant_Holm", "Effect_Size_Metric", "Median_Abs_Effect", "Median_Effect_Magnitude", "Status"), names(master))]
  save_tbl(ctx, compact, "Master_Summary_Compact", "Master summary (compact view)")

  # ---- comparison 1: tests side by side --------------------------------------------
  c1 <- master[!is.na(master$N_Analyses), c("Test_ID", "Test_Name", "Family", "Dataset", "Component", "N_Analyses", "N_Significant_Raw", "N_Significant_Holm", "Pct_Significant_Raw", "Pct_Significant_Holm", "Significant_Retained_After_Holm_Pct", "Effect_Size_Metric", "Median_Abs_Effect", "Median_Effect_Magnitude", "Significant_Means")]
  rk <- c1$N_Analyses >= 5
  c1$Rank_By_Pct_Significant_Raw  <- ifelse(rk, rank(-c1$Pct_Significant_Raw, ties.method = "min", na.last = "keep"), NA)
  c1$Rank_By_Pct_Significant_Holm <- ifelse(rk & !is.na(c1$Pct_Significant_Holm), rank(-ifelse(rk, c1$Pct_Significant_Holm, NA), ties.method = "min", na.last = "keep"), NA)
  c1 <- c1[order(c1$Family, c1$Test_ID, c1$Dataset), ]
  save_tbl(ctx, c1, "Comparison_1_Test_Level", "Comparison 1 - tests side by side (ranks only among tests with >= 5 analyses)")

  # ---- comparison 2 / 3: the same outcome x factor question answered by different tests ------------
  g <- if (length(REG$group)) bind_fill(REG$group) else NULL; conc_list <- list(); agree <- NULL
  if (!is.null(g) && nrow(g)) {
    g$P_Holm <- ave(g$P_Value, g$Test, g$Dataset, FUN = holm); g$Significant <- sig_flag(g$P_Value); g$Significant_Holm <- sig_flag(g$P_Holm)
    save_tbl(ctx, g[order(g$Dataset, g$Outcome, g$Grouping, g$Test), ], "Comparison_2_Long_All_Group_Tests", "Comparison 2 (long) - every group-comparison result with its own effect size (Holm recomputed within test x dataset)")
    for (ds in unique(g$Dataset)) {
      gd <- g[g$Dataset == ds, ]; keys <- unique(gd[, c("Dataset", "Outcome", "Grouping")]); kk <- paste(keys$Outcome, keys$Grouping, sep = "\r"); tests <- unique(gd$Test); w <- keys; P <- H <- NULL
      for (t in tests) { z <- gd[gd$Test == t, ]; m <- match(kk, paste(z$Outcome, z$Grouping, sep = "\r")); w[[paste0("P_", slugify(t))]] <- z$P_Value[m]; w[[paste0("PHolm_", slugify(t))]] <- z$P_Holm[m] }
      pm <- as.matrix(w[, paste0("P_", slugify(tests)), drop = FALSE]); hm <- as.matrix(w[, paste0("PHolm_", slugify(tests)), drop = FALSE]); colnames(pm) <- colnames(hm) <- tests
      cnt <- function(mat, set, thr = ALPHA) { s <- intersect(set, tests); if (!length(s)) return(rep(0L, nrow(mat))); rowSums(!is.na(mat[, s, drop = FALSE]) & mat[, s, drop = FALSE] < thr) }
      av <- function(mat, set) { s <- intersect(set, tests); if (!length(s)) return(rep(0L, nrow(mat))); rowSums(!is.na(mat[, s, drop = FALSE])) }
      w$Tests_Available <- av(pm, tests); w$Tests_Significant_Raw <- cnt(pm, tests); w$Tests_Significant_Holm <- cnt(hm, tests)
      w$Location_Tests_Available <- av(pm, LOC_TESTS); w$Location_Tests_Significant <- cnt(pm, LOC_TESTS); w$Location_Tests_Significant_Holm <- cnt(hm, LOC_TESTS)
      w$Distribution_Tests_Significant <- cnt(pm, DIS_TESTS); w$Variance_Test_Significant <- cnt(pm, VAR_TESTS)
      w$Location_Verdict <- ifelse(w$Location_Tests_Available == 0, "n/a", ifelse(w$Location_Tests_Significant == w$Location_Tests_Available, "All significant", ifelse(w$Location_Tests_Significant == 0, "None significant", sprintf("Mixed (%d of %d)", w$Location_Tests_Significant, w$Location_Tests_Available))))
      w$Overall_Verdict <- ifelse(w$Location_Tests_Available > 0 & w$Location_Tests_Significant == w$Location_Tests_Available & w$Location_Tests_Significant_Holm > 0, "Robust group difference (all location tests agree, survives Holm)",
                           ifelse(w$Location_Tests_Available > 0 & w$Location_Tests_Significant == w$Location_Tests_Available, "Consistent but not Holm-robust",
                           ifelse(w$Location_Tests_Significant == 0 & (w$Distribution_Tests_Significant + w$Variance_Test_Significant) > 0, "Shape / spread differs, location does not",
                           ifelse(w$Tests_Significant_Raw == 0, "No evidence of a difference", "Mixed evidence - interpret with care"))))
      w <- w[order(-w$Tests_Significant_Holm, -w$Tests_Significant_Raw, w$Outcome, w$Grouping), ]; rownames(w) <- NULL
      conc_list[[ds]] <- w
      save_tbl(ctx, w, paste0("Comparison_2_Concordance_", ds), paste0("Comparison 2 - same outcome x factor across every group test (", ds, " dataset)"))
    }
    agree <- do.call(rbind, lapply(unique(g$Dataset), function(ds) { gd <- g[g$Dataset == ds, ]; ts <- unique(gd$Test); if (length(ts) < 2) return(NULL)
      do.call(rbind, lapply(utils::combn(ts, 2, simplify = FALSE), function(p) { a <- gd[gd$Test == p[1], ]; b <- gd[gd$Test == p[2], ]; ka <- paste(a$Outcome, a$Grouping, sep = "\r"); kb <- paste(b$Outcome, b$Grouping, sep = "\r"); k <- intersect(ka, kb)
        if (!length(k)) return(NULL); pa <- a$P_Value[match(k, ka)]; pb <- b$P_Value[match(k, kb)]; sa <- pa < ALPHA; sb <- pb < ALPHA
        data.frame(Dataset = ds, Test_A = p[1], Test_B = p[2], N_Shared = length(k), Both_Significant = sum(sa & sb), Only_A = sum(sa & !sb), Only_B = sum(!sa & sb), Neither = sum(!sa & !sb), Agreement_Pct = round(100 * mean(sa == sb), 1),
                   Cohens_Kappa = round(kappa2(sa, sb), 3), Spearman_Rho_of_minus_log10_p = round(suppressWarnings(stats::cor(-log10(pmax(pa, 1e-300)), -log10(pmax(pb, 1e-300)), method = "spearman")), 3), stringsAsFactors = FALSE) })) }))
    if (!is.null(agree) && nrow(agree)) {
      save_tbl(ctx, agree, "Comparison_3_Test_Agreement", "Comparison 3 - do two tests reach the same decision on the same outcome x factor? (raw p < .05)")
      for (ds in unique(agree$Dataset)) { a <- agree[agree$Dataset == ds, ]; ts <- unique(c(a$Test_A, a$Test_B)); mA <- mK <- matrix(NA_real_, length(ts), length(ts), dimnames = list(ts, ts)); diag(mA) <- 100; diag(mK) <- 1
        for (i in seq_len(nrow(a))) { mA[a$Test_A[i], a$Test_B[i]] <- mA[a$Test_B[i], a$Test_A[i]] <- a$Agreement_Pct[i]; mK[a$Test_A[i], a$Test_B[i]] <- mK[a$Test_B[i], a$Test_A[i]] <- a$Cohens_Kappa[i] }
        save_tbl(ctx, mat_to_df(mA, "Test"), paste0("Comparison_3_Agreement_Pct_Matrix_", ds), paste0("Decision agreement (%) between tests - ", ds, " dataset"))
        save_tbl(ctx, mat_to_df(mK, "Test"), paste0("Comparison_3_Kappa_Matrix_", ds), paste0("Cohen's kappa between test decisions - ", ds, " dataset")) }
    }
  }

  # ---- data-quality flags -----------------------------------------------------------------------
  cv <- function(df, cats, ds) do.call(rbind, lapply(cats, function(v) { x <- df[[v]]; x <- x[!is.na(x)]; tb <- table(x); kk <- tolower(gsub("\\s+", " ", trimws(names(tb)))); out <- NULL
    for (k in unique(kk[duplicated(kk)])) out <- rbind(out, data.frame(Dataset = ds, Variable = v, Issue = "Labels differ only by capitalisation / spacing", Detail = paste(sprintf("%s (n=%d)", names(tb)[kk == k], as.integer(tb)[kk == k]), collapse = " | "), stringsAsFactors = FALSE))
    sm <- tb[tb < SMALL_GROUP_N]; if (length(sm)) out <- rbind(out, data.frame(Dataset = ds, Variable = v, Issue = paste0("Levels with n < ", SMALL_GROUP_N), Detail = paste(sprintf("%s (n=%d)", names(sm), as.integer(sm)), collapse = " | "), stringsAsFactors = FALSE)); out }))
  raw_c <- na.omit(data_SCFs); bl <- do.call(rbind, lapply(names(raw_c)[!vapply(raw_c, is.numeric, logical(1))], function(v) { b <- sum(trimws(raw_c[[v]]) == "", na.rm = TRUE); if (b > 0) data.frame(Dataset = DS_C, Variable = v, Issue = "Blank strings treated as missing", Detail = paste(b, "respondent(s)"), stringsAsFactors = FALSE) }))
  dq <- rbind(cv(dat_c, cat_c, DS_C), cv(dat_r, cat_r, DS_R), bl,
              data.frame(Dataset = DS_R, Variable = free_text, Issue = "Free-text / timestamp column excluded from the analysis", Detail = "not a statistical variable", stringsAsFactors = FALSE),
              data.frame(Dataset = DS_C, Variable = "(rows)", Issue = "Rows removed by na.omit() on the factor-score file", Detail = paste(nrow(data_SCFs) - nrow(dat_c), "row(s)"), stringsAsFactors = FALSE))
  dq <- dq[order(dq$Dataset, dq$Issue, dq$Variable), ]; rownames(dq) <- NULL
  save_tbl(ctx, dq, "Data_Quality_Flags", "Data-quality flags that affect interpretation")

  # ---- figures for the comparison ----------------------------------------------------------------
  fig_open(ctx)
  pl <- master[!is.na(master$N_Analyses) & master$N_Analyses >= 5, ]
  if (nrow(pl)) { pl$Label <- paste0(pl$Test_ID, " ", short_lab(pl$Test_Name, 34), " [", pl$Dataset, "]")
    lg <- rbind(data.frame(Label = pl$Label, Type = "raw p < .05", Pct = pl$Pct_Significant_Raw), data.frame(Label = pl$Label, Type = "Holm p < .05", Pct = pl$Pct_Significant_Holm)); lg$Label <- factor(lg$Label, levels = rev(unique(pl$Label)))
    fig_add(ctx, ggplot(lg, aes(Pct, Label, fill = Type)) + geom_col(position = "dodge", na.rm = TRUE) + scale_fill_manual(values = c(`raw p < .05` = "#F2A65A", `Holm p < .05` = "#E45756"), name = NULL) +
              labs(title = "Share of significant results per test (raw vs Holm-adjusted)", subtitle = "each bar = % of that test's analyses (tests with >= 5 analyses); Holm not defined for some tests", x = "% significant", y = NULL) + theme_ss(8)) }
  for (ds in names(conc_list)) { w <- conc_list[[ds]]; w$prop <- ifelse(w$Tests_Available > 0, w$Tests_Significant_Raw / w$Tests_Available, NA_real_); w$lab <- ifelse(w$Tests_Available > 0, paste0(w$Tests_Significant_Raw, "/", w$Tests_Available), ""); w$Grouping_s <- NULL
    ol <- lab_map(unique(w$Outcome), 34); gl <- lab_map(unique(w$Grouping), 30); w$Outcome_s <- factor(ol[w$Outcome], levels = rev(unname(ol))); w$Grouping_s <- factor(gl[w$Grouping], levels = unname(gl))
    fig_add(ctx, gg_heat(w, "Grouping_s", "Outcome_s", "prop", "lab", paste0("Cross-test concordance - ", ds, " dataset"), "cell = tests with raw p < .05 / tests that could be run on that outcome x factor", "share significant", limits = c(0, 1), text_size = if (nrow(w) > 200) 2.2 else 3.2))
    vc <- as.data.frame(table(Verdict = w$Overall_Verdict)); fig_add(ctx, ggplot(vc, aes(Freq, reorder(Verdict, Freq))) + geom_col(fill = "#4C78A8") + geom_text(aes(label = Freq), hjust = -.2) + labs(title = paste0("Overall verdict per outcome x factor - ", ds, " dataset"), x = "Number of outcome x factor pairs", y = NULL) + theme_ss(9) + scale_x_continuous(expand = expansion(mult = c(0, .12)))) }
  if (!is.null(agree) && nrow(agree)) for (ds in unique(agree$Dataset)) { a <- agree[agree$Dataset == ds, ]; a2 <- rbind(a[, c("Test_A", "Test_B", "Agreement_Pct")], data.frame(Test_A = a$Test_B, Test_B = a$Test_A, Agreement_Pct = a$Agreement_Pct)); a2$lab <- sprintf("%.0f", a2$Agreement_Pct)
    fig_add(ctx, gg_heat(a2, "Test_A", "Test_B", "Agreement_Pct", "lab", paste0("Decision agreement between tests (%) - ", ds, " dataset"), "share of shared outcome x factor pairs on which both tests give the same significant / not-significant decision", "% agreement", limits = c(0, 100), text_size = 4)) }
  fig_close(ctx)

  # ---- session info, README, copy of the script ---------------------------------------------------------
  writeLines(capture.output(sessionInfo()), file.path(ctx$dir, "Session_Info.txt"))
  if (length(.file) == 1 && file.exists(.file)) try(file.copy(.file, file.path(ctx$dir, basename(.file)), overwrite = TRUE), silent = TRUE)
  ok <- master$Status %in% "OK"; idx <- unique(master[, c("Test_ID", "Test_Name", "Family", "Status", "Runtime_sec", "N_Tables", "N_Figure_Pages", "Output_Folder")]); idx$Folder <- basename(idx$Output_Folder)
  md <- c("# Second survey - consolidated statistical results", "",
          sprintf("Generated: %s  |  R %s  |  %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), paste(R.version$major, R.version$minor, sep = "."), R.version$platform),
          sprintf("Script: `%s`   |   Mode: %s", if (length(.file) == 1) basename(.file) else "main_SecondSurvey_Final.r", if (QUICK) "QUICK (reduced bootstraps - NOT for reporting)" else "FULL"), "",
          "## Data", "",
          sprintf("* **Continuous dataset** (CFA factor scores): N = %d, %d numeric scores, %d categorical variables.", nrow(dat_c), length(num_c), length(cat_c)),
          sprintf("* **Ranked dataset** (Likert items): N = %d, %d numeric items, %d categorical variables%s.", nrow(dat_r), length(num_r), length(cat_r), if (RANKED_COMPLETE_CASES_ORIGINAL) " (original listwise deletion ON)" else ""),
          sprintf("* Significance level alpha = %.2f. Holm adjustment is applied within each test family (test x dataset). Seed = %d.", ALPHA, SEED), "",
          "## What is in each folder", "",
          "Every test folder `Txx_<name>/` contains its tables as `.csv` + `.txt` + `.md`, one `*_figures.pdf` with all of that test's figures, `Txx_summary.*` (headline numbers) and `Txx_log.txt`.",
          "This folder (`00_Summary_and_Comparison/`) holds the cross-test tables and `All_Figures_Combined.pdf`.", "",
          "| Test | Name | Family | Status | Tables | Figure pages | Runtime (s) | Folder |", "|---|---|---|---|---|---|---|---|",
          sprintf("| %s | %s | %s | %s | %s | %s | %s | `%s` |", idx$Test_ID, idx$Test_Name, idx$Family, idx$Status, idx$N_Tables, idx$N_Figure_Pages, idx$Runtime_sec, idx$Folder), "",
          "## Cross-test tables (this folder)", "",
          "* `00_Master_Summary_All_Tests` - one row per test and dataset: analyses run, significant (raw / Holm), effect-size metric and its median magnitude, strongest result.",
          "* `00_Comparison_1_Test_Level` - tests side by side, grouped by the kind of question they answer; shows how many findings survive Holm correction.",
          "* `00_Comparison_2_Concordance_<dataset>` - for every outcome x factor: the p-value of every group test (t-test, Mann-Whitney, Kruskal-Wallis, ANCOVA, KS, Anderson-Darling, Levene) with a verdict on whether they agree.",
          "* `00_Comparison_3_*` - test x test agreement (% same decision, Cohen's kappa, Spearman correlation of -log10 p).",
          "* `00_Data_Quality_Flags` - blank strings, label variants and tiny groups that affect interpretation.", "",
          "## Changes relative to `main_SecondSurvey_Edited_First.r`", "",
          "1. Ranked sheet: `na.omit()` on every column cut N from 219 to 112 (one free-text column has 103 blanks). Free-text columns are now dropped and each test uses its own complete cases (`RANKED_COMPLETE_CASES_ORIGINAL` restores the old behaviour).",
          "2. Blank strings in the demographic columns are treated as missing (the R6 classes did this silently before; the rewrite makes it explicit).",
          "3. Stratified regression: the outcome was among its own predictors (R2 = 1 by construction). Fixed.",
          "4. Pairwise Mann-Whitney post hoc: the original read a list element that did not exist (table always empty). Now computed, Holm- and Bonferroni-adjusted within each omnibus test.",
          "5. Multiple regression: the column named `R_Squared` held the SSE. Now proper R2 / adjusted R2 / F / p / eta2 / omega2 / AIC / BIC / VIF / residual checks for every outcome x predictor set.",
          "6. t-test: Welch is primary (the original ran a pooled test but described Welch); Student is shown; Cohen's d / Hedges g keep their sign.",
          "7. Sensitivity analysis: `Sensitivity` was both outcome and predictor, and the report referenced an undefined object. Fixed.",
          "8. RSM: canonical eigenvalues were read from a non-existent element (surface type was always N/A). Fixed; stationary points outside the observed range are flagged as extrapolation.",
          "9. Chi-square: adjusted standardized residuals from `chisq.test()$stdres`; the primary p switches to Fisher (Monte-Carlo, B = 10,000) when any expected count < 5; bias-corrected Cramer's V added.",
          "10. Cluster analysis: k-means is fitted once (same seed and algorithm as before: 69 / 81 / 61) and every demographic is compared against the same clusters.",
          "11. Moderation: one interaction model per outcome x predictor x moderator with an omnibus F test (the original repeated each once per mediator and dropped any model that raised a warning).",
          "12. Gamma: the original reported Kendall's p under the name `Gamma_P_Value`; gamma now has its own CI-based z-test.",
          "13. Mann-Whitney, KS, Kruskal-Wallis, Levene and Anderson-Darling now run on both datasets so the comparison tables are like for like.", "",
          "## Reading the results", "",
          "* A *test* here is a procedure (Kruskal-Wallis, chi-square, ...). Each block runs every outcome x factor combination of that procedure and reports the whole family together.",
          "* `Significant_Means` in the summaries states what a significant result means for that test (a group difference, a non-zero association, a violated assumption, ...).",
          "* Effect-size metrics differ between tests (d, r, epsilon2, V, R2, ...) and are **not** interchangeable; the master table therefore labels each median effect with that test's own convention (rules of thumb).",
          "* The data are cross-sectional self-reports: associations, mediation and moderation results are statistical, not causal.",
          "* Many demographic groups are tiny (see `00_Data_Quality_Flags` and the `Small_Group_Flag` columns). Results that rest on a group with n < 5 are fragile.",
          "* The T14 items + demographics model, the T15 strata and the T18 contrasts are heavily over-parameterised for their sample sizes; the flags in their tables say so.", "")
  writeLines(enc2utf8(md), file.path(ctx$dir, "README_Run_Info.md"), useBytes = TRUE)

  # ---- merge every test's figures into one PDF --------------------------------------------------------------
  if (MERGE_FIGURES && length(REG$fig_files) + (!is.na(ctx$pdf)) > 0) {
    files <- c(if (!is.na(ctx$pdf) && file.exists(ctx$pdf) && ctx$n_pages > 0) ctx$pdf, REG$fig_files); files <- files[file.exists(files)]
    out <- file.path(ctx$dir, "All_Figures_Combined.pdf"); tool <- Sys.which("pdfunite")
    if (nzchar(tool) && length(files) > 1) { st <- system2(tool, c(shQuote(files), shQuote(out)), stdout = FALSE, stderr = FALSE); say("Merged ", length(files), " figure PDFs -> All_Figures_Combined.pdf (exit ", st, ")") }
    else if (nzchar(Sys.which("qpdf")) && length(files) > 1) { st <- system2(Sys.which("qpdf"), c("--empty", "--pages", shQuote(files), "--", shQuote(out)), stdout = FALSE, stderr = FALSE); say("Merged with qpdf (exit ", st, ")") }
    else say("pdfunite / qpdf not found - per-test PDFs were not merged")
  }
  invisible(master)
}

master_out <- tryCatch(finalize_run(), error = function(e) { message("Cross-test summary failed: ", conditionMessage(e)); NULL })
if (!is.null(master_out)) {
  say("==================================================================")
  say("DONE. Tests OK: ", sum(unique(master_out[, c("Test_ID", "Status")])$Status == "OK"), " / ", nrow(unique(master_out[, c("Test_ID", "Status")])),
      if (any(master_out$Status != "OK")) paste0("   FAILED: ", paste(unique(master_out$Test_ID[master_out$Status != "OK"]), collapse = ", ")) else "")
  say("Results folder: ", normalizePath(OUT_ROOT, mustWork = FALSE))
}
