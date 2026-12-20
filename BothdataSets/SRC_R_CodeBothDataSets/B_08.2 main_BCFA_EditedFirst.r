# ==============================================================================
# main_BCFA_EditedFirst.r
# Unified statistical-test pipeline for BOTH survey data sets (2019 + 2025)
# Written by Meqdad Hasan  |  restructured so that:
#   * every TEST (e.g. "Kruskal-Wallis") is ONE self-contained block covering all
#     of its variable / factor combinations  (a variable is NOT a separate test)
#   * every test writes into its OWN folder:
#         <id>/<id>_<Table>.csv | .txt | .md      (all tables & data frames)
#         <id>/<id>_Figures.pdf                   (all figures of that test)
#         <id>/<id>_Console_Log.txt               (everything the classes print)
#   * every test registers its key results in ONE common registry, from which the
#     final "Summary by test" and "Comparative tables between tests" are built
#     (folder 90_Summary_and_Comparison)
#
# How to run : open the RStudio project ("analysis with sreajeth.Rproj") or
#              setwd() to the project root, then source() this file.
#              Rscript main_BCFA_EditedFirst.r
# Run subset : Sys.setenv(BCFA_ONLY = "09,10,90")   # comma-separated id prefixes; add 90 to rebuild the summary tables
# ==============================================================================

#-------------------------------------------------------------------------------
# STEP 0: clear console, plot devices and environment
#-------------------------------------------------------------------------------
cat("\014")
while (dev.cur() > 1) dev.off()
rm(list = ls())

options(error = function() { traceback(3); q(status = 1) })
#-------------------------------------------------------------------------------
# STEP 1: libraries (only the ones actually used) and the author's own classes
#-------------------------------------------------------------------------------
suppressPackageStartupMessages({
  library(ggplot2)
  library(car)        # Levene, Type-II ANOVA, VIF
  library(R6)
  library(rsm)        # response-surface objects (S3 methods for contour / persp)
})
for (pkg in c("lavaan", "semPlot", "psych", "kSamples", "DescTools", "tidyr",
              "nortest", "cluster", "factoextra", "lmtest", "MASS")) {
  if (!requireNamespace(pkg, quietly = TRUE))
    stop("Package '", pkg, "' is required: install.packages('", pkg, "')")
}

for (f in c("regrissorClass.r", "cfTestClass.r", "perform_kw_then_pairwise_mw.r")) {
  if (!file.exists(f))
    stop("Cannot find '", f, "'. Set the working directory to the project root first.")
  source(f)
}
# NOTE: ComparativeAnalyzer.r is deliberately NOT sourced any more. Its
# "simulated paired t-test" adds rnorm() noise to real data and its
# "before/after" method pairs different respondents; neither is a valid test.

#-------------------------------------------------------------------------------
# STEP 2: configuration (edit here only)
#-------------------------------------------------------------------------------
ALPHA           <- 0.05      # significance level for every test
SEED            <- 123       # re-set at the start of every test block
N_BOOT          <- 1000      # bootstrap replicates (mediation / moderation)
FISHER_B        <- 10000     # Monte-Carlo replicates for Fisher's exact test (r x c)
MU_REFERENCE    <- 0         # reference for one-sample t-tests (factor scores are
                             # standardised: the grand mean is 0 by construction)
MIN_N_POSTHOC   <- 5         # pairwise tests with a group smaller than this are flagged
MIN_N_RSM_GROUP <- 30        # response-surface models per subgroup need >= this many cases
ONLY_TESTS      <- Sys.getenv("BCFA_ONLY", "")

PATH_BCFA   <- "BothdataSets/Exploratory Factor Analysis/group_cfa_factors_input_data.csv"
PATH_RANKED <- "BothdataSets/Source_DataSets_/BothDataSetsfull-Cleaned-Cleaned.csv"
RUN_ID      <- format(Sys.time(), "%Y-%m-%d_%H-%M-%S")
output_root <- file.path("/home/meqdad/Dropbox/Code packages/Research result-Sreejt-Meqdad/Analysis/analysis with sreajeth/BothdataSets/Results", paste0("BCFA_Analysis_Output_", format(Sys.time(), "%Y%m%d_%H%M%S")))
#dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

FACTORS     <- c("Sensitivity", "Performance", "Th_AQ_Effect", "Li_So_Effect")
TWO_GROUP   <- c("Gender", "Cohort")
MULTI_GROUP <- c("Occupation", "Location.of.Leaving", "Length", "age", "Weight")
ALL_DEMO    <- c(TWO_GROUP, MULTI_GROUP)
PALETTE     <- c("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00",
                 "#56B4E9", "#F0E442", "#999999")

LEVEL_ORDER <- list(
  age    = c("18 - 30", "30 - 45", "45 - 60", "Above 60"),
  Length = c("Under 150", "150 - 160", "160 - 170", "170 - 180", "180 - 190", "more than 190"),
  Weight = c("<=55 kg", "56-70 kg", "71-85 kg", "86-100 kg", "101-115 kg", "116-130 kg", ">=131 kg")
)

#-------------------------------------------------------------------------------
# STEP 3: load data and derive the survey cohort from the timestamp
#-------------------------------------------------------------------------------
data_BCFA    <- read.csv(PATH_BCFA,   header = TRUE)   # CFA factor scores + demographics
data_BOrRank <- read.csv(PATH_RANKED, header = TRUE)   # cleaned Likert (ranked) responses

# Cohort. The original script assumed rows 1:360 = 2019 and 361:572 = 2025, but the
# timestamps show the rows are NOT ordered by survey wave (a large share of the first 360
# respondents answered in 2025; the exact count is printed in 00_README_Index.md). Cohort is
# therefore taken from the timestamp itself; some timestamps are stored as Excel serial
# numbers (all April 2025) and are converted.
ts_raw    <- data_BOrRank$Timestamp
ts_parsed <- as.Date(as.POSIXct(strptime(ts_raw, "%m/%d/%y %I:%M %p", tz = "UTC")))
ts_serial <- suppressWarnings(as.numeric(ts_raw))
miss      <- is.na(ts_parsed)
ts_parsed[miss] <- as.Date(ts_serial[miss], origin = "1899-12-30")
survey_year <- as.integer(format(ts_parsed, "%Y"))
stopifnot(!anyNA(survey_year), all(survey_year %in% c(2019, 2025)))
COHORT <- ifelse(survey_year == 2019, "2019", "2025")

# the two files describe the same 572 respondents in the same row order
for (v in c("Gender", "age", "Length", "Weight"))
  stopifnot(identical(as.character(data_BCFA[[v]]), as.character(data_BOrRank[[v]])))
# Harmonise two labelling inconsistencies that exist only in the ranked file (the CFA
# file already has them merged): "office-work" vs "Office-work" (n = 34 / 325) and
# "Australia" (n = 1) which belongs to "Oceania". Without this, tests on the ranked data
# treat them as different groups.
occ_canon <- unique(data_BCFA$Occupation)
data_BOrRank$Occupation <- occ_canon[match(tolower(data_BOrRank$Occupation), tolower(occ_canon))]
data_BOrRank$Location.of.Leaving[data_BOrRank$Location.of.Leaving == "Australia"] <- "Oceania"
stopifnot(!anyNA(data_BOrRank$Occupation),
          all(data_BOrRank$Location.of.Leaving %in% data_BCFA$Location.of.Leaving))

data_BCFA$Cohort    <- COHORT
data_BOrRank$Cohort <- COHORT

RANKED_ITEMS <- names(data_BOrRank)[sapply(data_BOrRank, is.integer)]
DATASETS      <- list(BCFA = data_BCFA, RANK = data_BOrRank)
DATASET_LABEL <- c(BCFA = "CFA factor scores", RANK = "Ranked Likert items")

# the class objects used by the tests (every block works on its own clone)
analy_BCFA      <- regrissorClass$new(data_BCFA)
analy_BOr       <- regrissorClass$new(data_BOrRank)
conf_Analyzer   <- cfTestClass$new(input = data_BCFA,    file_sep = ",", header = TRUE)
analy_BOr_conf  <- cfTestClass$new(input = data_BOrRank, file_sep = ",", header = TRUE)

# ==============================================================================
# STEP 4: small statistical helpers (no output, no side effects)
# ==============================================================================
`%||%` <- function(a, b) if (is.null(a) || length(a) == 0) b else a
num1   <- function(x) if (is.null(x) || length(x) == 0) NA_real_ else as.numeric(x)[1]
rbind_list <- function(lst) {
  lst <- Filter(Negate(is.null), lst)
  if (length(lst) == 0) return(data.frame())
  do.call(rbind, lst)
}
ord_levels <- function(var, x) {
  u <- unique(na.omit(as.character(x))); o <- LEVEL_ORDER[[var]]
  if (!is.null(o) && all(u %in% o)) o[o %in% u] else sort(u)
}
holm_safe <- function(p) { out <- rep(NA_real_, length(p)); ok <- !is.na(p); out[ok] <- p.adjust(p[ok], "holm"); out }
bonf_safe <- function(p) { out <- rep(NA_real_, length(p)); ok <- !is.na(p); out[ok] <- p.adjust(p[ok], "bonferroni"); out }
stars     <- function(p) ifelse(is.na(p), "", ifelse(p < 0.001, "***", ifelse(p < 0.01, "**", ifelse(p < 0.05, "*", ""))))

cohens_d <- function(x, y) {
  n1 <- length(x); n2 <- length(y)
  if (n1 + n2 <= 2) return(c(d = NA_real_, g = NA_real_, lwr = NA_real_, upr = NA_real_))
  sp <- sqrt(((n1 - 1) * var(x) + (n2 - 1) * var(y)) / (n1 + n2 - 2))
  if (is.na(sp) || sp == 0) return(c(d = NA_real_, g = NA_real_, lwr = NA_real_, upr = NA_real_))
  d  <- (mean(x) - mean(y)) / sp
  g  <- d * (1 - 3 / (4 * (n1 + n2) - 9))
  se <- sqrt((n1 + n2) / (n1 * n2) + d^2 / (2 * (n1 + n2)))
  c(d = d, g = g, lwr = d - qnorm(0.975) * se, upr = d + qnorm(0.975) * se)
}
label_d       <- function(d) cut(abs(d), c(-Inf, .2, .5, .8, Inf), c("negligible", "small", "medium", "large"))
label_rb      <- function(r) cut(abs(r), c(-Inf, .1, .3, .5, Inf), c("negligible", "small", "medium", "large"))
# Rea & Parker (1992) bands for epsilon-squared
label_eps2    <- function(e) cut(e, c(-Inf, .01, .04, .16, .36, .64, Inf),
                                 c("negligible", "weak", "moderate", "relatively strong", "strong", "very strong"))
label_r       <- function(r) cut(abs(r), c(-Inf, .1, .3, .5, .7, Inf), c("negligible", "weak", "moderate", "strong", "very strong"))
label_eta2    <- function(e) cut(e, c(-Inf, .01, .06, .14, Inf), c("negligible", "small", "medium", "large"))

group_desc <- function(y, g) {
  g <- as.character(g); ok <- !is.na(y) & !is.na(g)
  lv <- unique(g[ok])
  rbind_list(lapply(lv, function(l) {
    v <- y[ok & g == l]
    data.frame(Group = l, N = length(v), Mean = mean(v), SD = if (length(v) > 1) sd(v) else NA_real_,
               Median = median(v), Q1 = unname(quantile(v, .25)), Q3 = unname(quantile(v, .75)),
               stringsAsFactors = FALSE)
  }))
}

# two groups of a numeric outcome, complete cases, groups sorted alphabetically
two_groups <- function(dat, outcome, factor) {
  ok <- !is.na(dat[[outcome]]) & !is.na(dat[[factor]])
  g  <- as.character(dat[[factor]][ok]); y <- dat[[outcome]][ok]
  lv <- sort(unique(g))
  if (length(lv) != 2) stop("'", factor, "' must have exactly two groups")
  list(y1 = y[g == lv[1]], y2 = y[g == lv[2]], lv = lv, y = y, g = g)
}

# ==============================================================================
# STEP 5: export / logging framework
# ==============================================================================
STATE <- new.env()
STATE$registry <- list()   # key results of every test  (long format)
STATE$files    <- list()   # manifest of every table written
STATE$runs     <- list()   # one row per test block (status, run time, ...)
STATE$cur      <- list(id = NA_character_, name = NA_character_, dir = NA_character_)

fmt_p <- function(p, na = "") ifelse(is.na(p), na, ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)))
is_p_col <- function(nm) grepl("(^|_)P(_|$)", nm)

display_df <- function(df) {
  out <- df
  for (nm in names(df)) {
    x <- df[[nm]]
    out[[nm]] <-
      if (is.numeric(x)) {
        if (is_p_col(nm)) fmt_p(x)
        else if (all(is.na(x) | abs(x - round(x)) < 1e-9)) ifelse(is.na(x), "", format(x, trim = TRUE, scientific = FALSE))
        else ifelse(is.na(x), "", formatC(x, digits = 4, format = "fg", width = 1))
      } else if (is.logical(x)) ifelse(is.na(x), "", as.character(x))
      else { y <- as.character(x); y[is.na(y)] <- ""; y }
  }
  out
}
fixed_width <- function(disp) {
  if (nrow(disp) == 0) return("(no rows)")
  w <- vapply(names(disp), function(nm) max(nchar(nm, "width"), nchar(disp[[nm]], "width"), na.rm = TRUE), numeric(1))
  pad <- function(v) paste(vapply(seq_along(v), function(i) format(v[i], width = w[i]), ""), collapse = "  ")
  c(pad(names(disp)), paste(strrep("-", w), collapse = "  "),
    apply(disp, 1, function(r) pad(unname(r))))
}
md_table <- function(disp) {
  esc <- function(x) gsub("\\|", "\\\\|", gsub("[\r\n]+", " ", x))
  if (nrow(disp) == 0) return("_(no rows)_")
  c(paste0("| ", paste(esc(names(disp)), collapse = " | "), " |"),
    paste0("|", paste(rep("---", ncol(disp)), collapse = "|"), "|"),
    apply(disp, 1, function(r) paste0("| ", paste(esc(unname(r)), collapse = " | "), " |")))
}

# Write ONE table in the three formats (.csv / .txt / .md) into the current test folder
write_table <- function(x, name, title = name, note = NULL, dir = STATE$cur$dir) {
  if (is.matrix(x) || inherits(x, "table")) {
    m <- as.matrix(x); x <- data.frame(Row = rownames(m), as.data.frame(m, stringsAsFactors = FALSE),
                                       check.names = FALSE, stringsAsFactors = FALSE)
  }
  df <- as.data.frame(x, stringsAsFactors = FALSE); rownames(df) <- NULL
  disp <- display_df(df)
  base <- file.path(dir, paste0(STATE$cur$id, "_", name))
  utils::write.csv(df, paste0(base, ".csv"), row.names = FALSE, na = "NA")
  writeLines(c(title, strrep("=", nchar(title)), if (!is.null(note)) c(strwrap(note, 120), ""), "",
               fixed_width(disp), ""), paste0(base, ".txt"))
  writeLines(c(paste0("### ", title), "", if (!is.null(note)) c(note, ""), md_table(disp), ""), paste0(base, ".md"))
  STATE$files[[length(STATE$files) + 1]] <- data.frame(
    Test_ID = STATE$cur$id, Table = name, Title = title, Rows = nrow(df), Columns = ncol(df),
    stringsAsFactors = FALSE)
  invisible(df)
}
show <- function(p) { print(p); invisible(p) }
theme_pub <- function() theme_minimal(base_size = 11) +
  theme(plot.title = element_text(face = "bold"), strip.text = element_text(face = "bold"),
        panel.grid.minor = element_blank())

# Register the KEY results of a test in the common registry. Missing columns are NA.
REG_COLS <- c("Test_ID", "Test", "Sub_Test", "Section", "Comp_Col", "Dataset", "Outcome", "Factor",
              "Comparison", "N", "Statistic_Name", "Statistic", "DF", "P_Value", "P_Adj_Holm",
              "Effect_Size_Name", "Effect_Size", "Sig_Raw", "Sig_Holm", "Note")
register <- function(df, sub_test = "Main", section = "Outcome x Factor", comp_col = NA_character_) {
  if (is.null(df) || nrow(df) == 0) return(invisible(NULL))
  df$Test_ID <- STATE$cur$id; df$Test <- STATE$cur$name
  if (is.null(df$Sub_Test)) df$Sub_Test <- sub_test
  if (is.null(df$Section))  df$Section  <- section
  if (is.null(df$Comp_Col)) df$Comp_Col <- comp_col
  for (cn in setdiff(REG_COLS, names(df))) df[[cn]] <- NA
  df$DF <- as.character(df$DF)
  grp <- interaction(df$Test_ID, df$Sub_Test, drop = TRUE)
  df$P_Adj_Holm <- ave(df$P_Value, grp, FUN = holm_safe)
  df$Sig_Raw  <- ifelse(is.na(df$Sig_Raw),  df$P_Value    < ALPHA, df$Sig_Raw)
  df$Sig_Holm <- ifelse(is.na(df$Sig_Holm), df$P_Adj_Holm < ALPHA, df$Sig_Holm)
  STATE$registry[[length(STATE$registry) + 1]] <- df[, REG_COLS]
  invisible(df)
}

# Aggregate registry rows (count significant results, effect sizes) by a grouping column
summarise_registry <- function(sm, by = "Sub_Test") {
  rbind_list(lapply(unique(sm[[by]]), function(g) {
    z <- sm[sm[[by]] == g, ]; eff <- z$Effect_Size[!is.na(z$Effect_Size)]
    data.frame(Group = g, N_Results = nrow(z), N_With_P = sum(!is.na(z$P_Value)), N_Sig_Raw = sum(z$Sig_Raw, na.rm = TRUE),
               N_Sig_Holm = sum(z$Sig_Holm, na.rm = TRUE), Pct_Sig_Raw = round(100 * mean(z$Sig_Raw, na.rm = TRUE), 1),
               Pct_Sig_Holm = round(100 * mean(z$Sig_Holm, na.rm = TRUE), 1),
               Min_P = if (any(!is.na(z$P_Value))) min(z$P_Value, na.rm = TRUE) else NA_real_,
               Effect_Size_Name = paste(unique(na.omit(z$Effect_Size_Name)), collapse = "; "),
               Median_Abs_Effect = if (length(eff)) median(abs(eff)) else NA_real_, Max_Abs_Effect = if (length(eff)) max(abs(eff)) else NA_real_,
               stringsAsFactors = FALSE) }))
}

# Run ONE test block: own folder, own PDF of figures, own console log, error-isolated.
# `fun(dir)` may return list(headline = "...") which is used in the summary table.
run_test <- function(id, name, fun, purpose = "", caveat = "") {
  if (nzchar(ONLY_TESTS) && !any(startsWith(id, trimws(strsplit(ONLY_TESTS, ",")[[1]])))) return(invisible(NULL))
  dir <- file.path(OUT_DIR, id); dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  STATE$cur <- list(id = id, name = name, dir = dir)
  log_file <- file.path(dir, paste0(id, "_Console_Log.txt"))
  pdf_file <- file.path(dir, paste0(id, "_Figures.pdf"))
  reg_rows <- function() sum(vapply(STATE$registry, nrow, 1L))
  n_reg0   <- reg_rows(); n_files0 <- length(STATE$files)
  t0 <- Sys.time(); status <- "OK"; err <- ""; headline <- NA_character_; warn_log <- character()
  set.seed(SEED)
  sink(log_file, split = TRUE)
  cat("\n", strrep("#", 78), "\n# TEST ", id, " : ", name, "\n", strrep("#", 78), "\n", sep = "")
  pdf(pdf_file, width = 10, height = 7, onefile = TRUE)
  dev_pdf <- dev.cur()
  res <- tryCatch(
    withCallingHandlers(fun(dir), warning = function(w) {
      warn_log <<- c(warn_log, conditionMessage(w)); invokeRestart("muffleWarning") }),
    error = function(e) { status <<- "FAILED"; err <<- conditionMessage(e)
      cat("\n*** ERROR in test", id, ":", conditionMessage(e), "\n"); NULL })
  if (is.list(res) && !is.null(res$headline)) headline <- res$headline
  if (length(warn_log)) {
    cat("\n---- warnings raised inside this test (", length(warn_log), " in total; unique messages) ----\n", sep = "")
    tab <- sort(table(warn_log), decreasing = TRUE)
    for (i in seq_along(tab)) cat(sprintf("  [%dx] %s\n", tab[[i]], names(tab)[i]))
  }
  if (dev_pdf %in% dev.list()) { dev.set(dev_pdf); dev.off() }
  while (sink.number() > 0) sink()
  pages <- suppressWarnings(tryCatch(as.integer(system2("qpdf", c("--show-npages", pdf_file),
                                                       stdout = TRUE, stderr = FALSE)), error = function(e) NA_integer_))
  if (length(pages) == 0 || is.na(pages)) pages <- NA_integer_
  if (!is.na(pages) && pages == 0) { unlink(pdf_file); pages <- 0L }
  secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  message(sprintf("[%s] %-46s %-6s %6.1fs  %d result rows, %d tables, %s figure pages",
                  format(Sys.time(), "%H:%M:%S"), paste(id, name), status, secs,
                  reg_rows() - n_reg0, length(STATE$files) - n_files0, pages))
  # per-test summary table = the key results this test registered
  mine <- Filter(function(d) d$Test_ID[1] == id, STATE$registry)
  if (length(mine) && status == "OK") {
    sm <- rbind_list(mine)
    STATE$cur <- list(id = id, name = name, dir = dir)
    write_table(sm[, setdiff(names(sm), c("Test_ID", "Test", "Comp_Col"))], "Summary_Table",
                title = paste("Summary table -", name),
                note = paste0("One row per hypothesis test / model of this test. P_Adj_Holm = Holm correction within ",
                              "each Sub_Test family; Sig_* use alpha = ", ALPHA, "."))
    ss <- summarise_registry(sm, "Sub_Test"); names(ss)[1] <- "Sub_Test"
    write_table(ss, "Test_Summary", title = paste("Summary of the test -", name),
                note = paste0("Counts of significant results at alpha = ", ALPHA, ", unadjusted and after Holm correction (family = the Sub_Test). ",
                              "Median / max effect sizes are on the scale named in Effect_Size_Name."))
  }
  STATE$runs[[length(STATE$runs) + 1]] <- data.frame(
    Test_ID = id, Test = name, Purpose = purpose, Caveat = caveat, Status = status, Error = err,
    Seconds = round(secs, 1), Result_Rows = reg_rows() - n_reg0,
    Tables = length(STATE$files) - n_files0, Figure_Pages = pages, Warnings = length(warn_log),
    Headline = headline, stringsAsFactors = FALSE)
  invisible(res)
}

# A shared ggplot for "outcome by group" boxplots (used by several two-group / k-group tests)
plot_group_box <- function(dat, outcomes, factor, title) {
  long <- do.call(rbind, lapply(outcomes, function(o)
    data.frame(Outcome = o, Group = as.character(dat[[factor]]), Value = dat[[o]])))
  long <- long[!is.na(long$Group) & !is.na(long$Value), ]
  long$Group <- factor(long$Group, levels = ord_levels(factor, long$Group))
  ggplot(long, aes(Group, Value, fill = Group)) +
    geom_boxplot(outlier.shape = NA, alpha = .55, width = .6) +
    geom_jitter(width = .15, alpha = .25, size = .7) +
    stat_summary(fun = mean, geom = "point", shape = 23, fill = "white", size = 2.4) +
    facet_wrap(~Outcome, scales = "free_y") + scale_fill_manual(values = rep(PALETTE, 3)) +
    labs(title = title, x = factor, y = NULL, caption = "diamond = mean") +
    theme_pub() + theme(legend.position = "none", axis.text.x = element_text(angle = 30, hjust = 1))
}

# ==============================================================================
# STEP 6: TEST BLOCKS 00 - 07  (descriptives, assumptions, two-group / k-group
#         distribution and location tests)
# ==============================================================================
count_headline <- function(p, what = "comparisons") {
  sprintf("%d of %d %s significant at alpha = %.2f (%d after Holm correction)",
          sum(p < ALPHA, na.rm = TRUE), sum(!is.na(p)), what, ALPHA, sum(holm_safe(p) < ALPHA, na.rm = TRUE))
}
skew_fn <- function(x) { x <- x[!is.na(x)]; m <- mean(x); mean((x - m)^3) / mean((x - m)^2)^1.5 }
kurt_fn <- function(x) { x <- x[!is.na(x)]; m <- mean(x); mean((x - m)^4) / mean((x - m)^2)^2 - 3 }

# (outcome x factor) grids reused by several tests
GRID_BCFA_TWO   <- expand.grid(Outcome = FACTORS, Factor = TWO_GROUP,   stringsAsFactors = FALSE)
GRID_BCFA_ALL   <- expand.grid(Outcome = FACTORS, Factor = ALL_DEMO,    stringsAsFactors = FALSE)
GRID_BCFA_MULTI <- expand.grid(Outcome = FACTORS, Factor = MULTI_GROUP, stringsAsFactors = FALSE)
GRID_RANK_GENDER <- data.frame(Outcome = RANKED_ITEMS, Factor = "Gender", stringsAsFactors = FALSE)

# ------------------------------------------------------------------------------
# 00  DESCRIPTIVE STATISTICS  (not a hypothesis test; context for every other test)
# ------------------------------------------------------------------------------
run_test("00_Descriptive_Statistics", "Descriptive statistics", function(dir) {
  d <- data_BCFA
  q <- function(v, p) unname(quantile(d[[v]], p))
  desc <- data.frame(Variable = FACTORS, N = colSums(!is.na(d[FACTORS])),
                     Mean = sapply(FACTORS, function(v) mean(d[[v]])), SD = sapply(FACTORS, function(v) sd(d[[v]])),
                     Median = sapply(FACTORS, function(v) median(d[[v]])),
                     Q1 = sapply(FACTORS, q, .25), Q3 = sapply(FACTORS, q, .75),
                     Min = sapply(FACTORS, function(v) min(d[[v]])), Max = sapply(FACTORS, function(v) max(d[[v]])),
                     Skewness = sapply(FACTORS, function(v) skew_fn(d[[v]])),
                     Excess_Kurtosis = sapply(FACTORS, function(v) kurt_fn(d[[v]])), row.names = NULL)
  write_table(desc, "Factor_Scores", "Descriptive statistics of the four CFA factor scores",
              "Factor scores are standardised, so every mean is 0 by construction.")

  by_grp <- rbind_list(lapply(seq_len(nrow(GRID_BCFA_ALL)), function(i) {
    o <- GRID_BCFA_ALL$Outcome[i]; f <- GRID_BCFA_ALL$Factor[i]
    g <- group_desc(d[[o]], d[[f]]); cbind(Outcome = o, Factor = f, g) }))
  write_table(by_grp, "Factor_Scores_By_Group", "Factor-score descriptives by every demographic group")

  freq <- rbind_list(lapply(ALL_DEMO, function(v) {
    tb <- table(d[[v]]); lv <- ord_levels(v, names(tb))
    data.frame(Variable = v, Category = lv, N = as.integer(tb[lv]),
               Percent = round(100 * as.integer(tb[lv]) / sum(tb), 2),
               Small_Group_n_lt_10 = as.integer(tb[lv]) < 10, row.names = NULL) }))
  write_table(freq, "Demographic_Frequencies", "Frequency of every demographic category",
              "Groups with n < 10 (flagged) make any subgroup comparison unreliable.")

  likert <- rbind_list(lapply(RANKED_ITEMS, function(v) {
    x <- data_BOrRank[[v]]; tb <- table(factor(x, levels = 1:5))
    data.frame(Item = v, N = length(x), Mean = mean(x), SD = sd(x), Median = median(x),
               IQR = IQR(x), Pct_1 = 100 * tb[[1]] / length(x), Pct_2 = 100 * tb[[2]] / length(x),
               Pct_3 = 100 * tb[[3]] / length(x), Pct_4 = 100 * tb[[4]] / length(x),
               Pct_5 = 100 * tb[[5]] / length(x)) }))
  write_table(likert, "Ranked_Items", "Ranked (Likert 1-5) items: distribution of responses")

  miss <- data.frame(Dataset = rep(c("CFA factor scores", "Ranked items"), c(ncol(data_BCFA), ncol(data_BOrRank))),
                     Variable = c(names(data_BCFA), names(data_BOrRank)),
                     Missing = c(colSums(is.na(data_BCFA)), colSums(is.na(data_BOrRank))), row.names = NULL)
  write_table(miss, "Missing_Values", "Missing values per variable")

  cohort_tab <- as.data.frame(table(Cohort = d$Cohort, Gender = d$Gender))
  write_table(cohort_tab, "Cohort_By_Gender", "Survey cohort (from timestamp) by gender")

  # figures ---------------------------------------------------------------
  long <- do.call(rbind, lapply(FACTORS, function(v) data.frame(Variable = v, Value = d[[v]])))
  nrm  <- do.call(rbind, lapply(FACTORS, function(v) {
    x <- seq(min(d[[v]]), max(d[[v]]), length.out = 200)
    data.frame(Variable = v, x = x, y = dnorm(x, mean(d[[v]]), sd(d[[v]]))) }))
  show(ggplot(long, aes(Value)) +
         geom_histogram(aes(y = after_stat(density)), bins = 30, fill = PALETTE[1], colour = "white", alpha = .8) +
         geom_line(data = nrm, aes(x, y), colour = PALETTE[2], linewidth = .9) +
         facet_wrap(~Variable, scales = "free") +
         labs(title = "Distribution of the four CFA factor scores", subtitle = "orange line = normal curve with the same mean and SD",
              x = NULL, y = "density") + theme_pub())
  fr <- do.call(rbind, lapply(ALL_DEMO, function(v) { tb <- table(d[[v]])
    data.frame(Variable = v, Category = factor(names(tb), levels = ord_levels(v, names(tb))), N = as.integer(tb)) }))
  show(ggplot(fr, aes(Category, N)) + geom_col(fill = PALETTE[3]) + geom_text(aes(label = N), vjust = -.3, size = 3) +
         facet_wrap(~Variable, scales = "free", ncol = 3) +
         labs(title = "Sample composition (n per category)", x = NULL) +
         theme_pub() + theme(axis.text.x = element_text(angle = 40, hjust = 1)))
  lk <- do.call(rbind, lapply(RANKED_ITEMS, function(v)
    data.frame(Item = v, Response = factor(data_BOrRank[[v]], levels = 5:1))))
  show(ggplot(lk, aes(Item, fill = Response)) + geom_bar(position = "fill") + coord_flip() +
         scale_fill_brewer(palette = "RdYlBu", direction = -1) + scale_y_continuous(labels = scales::percent) +
         labs(title = "Ranked items: share of responses 1 (low) to 5 (high)", x = NULL, y = NULL) + theme_pub())
  list(headline = sprintf("N = %d respondents (cohort 2019 = %d, 2025 = %d); no missing values: %s",
                          nrow(d), sum(d$Cohort == "2019"), sum(d$Cohort == "2025"), sum(miss$Missing) == 0))
}, purpose = "Describe the samples and score distributions",
   caveat = "Not a hypothesis test; supplies context (n per group, skewness) for choosing the tests below.")

# ------------------------------------------------------------------------------
# 01  LEVENE (Brown-Forsythe) TEST FOR HOMOGENEITY OF VARIANCE
# ------------------------------------------------------------------------------
run_test("01_Levene_Test", "Levene test (homogeneity of variance)", function(dir) {
  levene_row <- function(dataset, outcome, factor) {
    dat <- DATASETS[[dataset]]; ok <- !is.na(dat[[outcome]]) & !is.na(dat[[factor]])
    y <- dat[[outcome]][ok]; g <- factor(as.character(dat[[factor]][ok]))
    lt <- car::leveneTest(y ~ g, center = median)
    sds <- tapply(y, g, sd); sds <- sds[!is.na(sds)]
    data.frame(Dataset = DATASET_LABEL[[dataset]], Outcome = outcome, Factor = factor, N = length(y),
               K_Groups = nlevels(g), F_Value = lt$`F value`[1], DF1 = lt$Df[1], DF2 = lt$Df[2],
               P_Value = lt$`Pr(>F)`[1], SD_Ratio_Max_Min = max(sds) / min(sds),
               Decision = ifelse(lt$`Pr(>F)`[1] < ALPHA, "Variances differ", "Variances homogeneous"))
  }
  # all four factor scores against every demographic + the three combinations of the original script (ranked items)
  spec <- rbind(data.frame(Dataset = "BCFA", GRID_BCFA_ALL, stringsAsFactors = FALSE),
                data.frame(Dataset = "RANK", Outcome = c("Performance.under.TC", "TC.sensitivity", "Performance.under.AQ"),
                           Factor = c("Gender", "Gender", "Occupation"), stringsAsFactors = FALSE))
  res <- rbind_list(lapply(seq_len(nrow(spec)), function(i) levene_row(spec$Dataset[i], spec$Outcome[i], spec$Factor[i])))
  res$P_Holm <- holm_safe(res$P_Value)
  write_table(res, "Results", "Levene test: all outcome x factor combinations",
              "Median-centred (Brown-Forsythe) version. SD_Ratio_Max_Min > 2 is a common rule of thumb for a practically important variance difference. Location.of.Leaving contains groups with n = 1, whose SD is undefined and which contribute nothing to the variance comparison.")
  register(data.frame(Dataset = res$Dataset, Outcome = res$Outcome, Factor = res$Factor, N = res$N,
                      Statistic_Name = "F (Levene)", Statistic = res$F_Value, DF = paste(res$DF1, res$DF2, sep = ", "),
                      P_Value = res$P_Value, Effect_Size_Name = "SD ratio (max/min)", Effect_Size = res$SD_Ratio_Max_Min),
           sub_test = "Levene", comp_col = "Levene (variance)")
  # figure: absolute deviation from the group median (the quantity Levene's test analyses)
  for (f in ALL_DEMO) {
    long <- do.call(rbind, lapply(FACTORS, function(o) { g <- as.character(data_BCFA[[f]]); y <- data_BCFA[[o]]
      data.frame(Outcome = o, Group = factor(g, levels = ord_levels(f, g)), Dev = abs(y - ave(y, g, FUN = median))) }))
    pv <- res[res$Dataset == DATASET_LABEL[["BCFA"]] & res$Factor == f, ]
    long$Outcome <- factor(long$Outcome, levels = FACTORS, labels = sprintf("%s (Levene p %s)", FACTORS, fmt_p(pv$P_Value[match(FACTORS, pv$Outcome)])))
    show(ggplot(long, aes(Group, Dev, fill = Group)) + geom_boxplot(outlier.size = .6, alpha = .6) +
           facet_wrap(~Outcome, scales = "free_y") + scale_fill_manual(values = rep(PALETTE, 3)) +
           labs(title = paste("Spread by", f, "(absolute deviation from group median)"), x = NULL, y = "|y - group median|") +
           theme_pub() + theme(legend.position = "none", axis.text.x = element_text(angle = 30, hjust = 1)))
  }
  list(headline = sub("significant", "showing unequal variances", count_headline(res$P_Value, "variance comparisons")))
}, purpose = "Assumption check: equal variances across groups (justifies pooled t-test / ANOVA)",
   caveat = "Answers a different question (spread) from the location/distribution tests, so it is shown but not counted in their concordance.")

# ------------------------------------------------------------------------------
# 02  ANDERSON-DARLING NORMALITY TEST  (overall and within each two-level group)
# ------------------------------------------------------------------------------
run_test("02_Anderson_Darling_Normality", "Anderson-Darling normality test", function(dir) {
  rows <- list()
  for (o in FACTORS) {
    x <- data_BCFA[[o]]
    add <- function(scope, group, v) {
      a <- nortest::ad.test(v)
      rows[[length(rows) + 1]] <<- data.frame(Outcome = o, Scope = scope, Group = group, N = length(v),
        Skewness = skew_fn(v), Excess_Kurtosis = kurt_fn(v), AD_A = unname(a$statistic), P_Value = a$p.value)
    }
    add("Overall", "All respondents", x)
    for (f in TWO_GROUP) for (lv in sort(unique(data_BCFA[[f]]))) add(f, lv, x[data_BCFA[[f]] == lv])
  }
  res <- rbind_list(rows)
  res$Decision <- ifelse(res$P_Value < ALPHA, "Departs from normality", "Consistent with normality")
  write_table(res, "Results", "Anderson-Darling normality test: every factor score, overall and within each group",
              "With n = 572 the test flags even small departures; read it together with the skewness / kurtosis columns and the Q-Q plots.")
  register(data.frame(Dataset = DATASET_LABEL[["BCFA"]], Outcome = res$Outcome, Factor = res$Scope, Comparison = res$Group,
                      N = res$N, Statistic_Name = "A (Anderson-Darling)", Statistic = res$AD_A, P_Value = res$P_Value,
                      Effect_Size_Name = "Skewness", Effect_Size = res$Skewness),
           sub_test = "Normality")
  long <- do.call(rbind, lapply(FACTORS, function(o) {
    rbind(data.frame(Outcome = o, Group = "Overall", y = data_BCFA[[o]]),
          do.call(rbind, lapply(TWO_GROUP, function(f) data.frame(Outcome = o, Group = paste0(f, ": ", data_BCFA[[f]]), y = data_BCFA[[o]])))) }))
  show(ggplot(long, aes(sample = y)) + stat_qq(size = .6, alpha = .5, colour = PALETTE[1]) +
         stat_qq_line(colour = PALETTE[2]) + facet_grid(Outcome ~ Group, scales = "free_y") +
         labs(title = "Normal Q-Q plots of the factor scores", x = "theoretical quantile", y = "sample quantile") +
         theme_pub() + theme(strip.text.x = element_text(size = 7)))
  list(headline = sprintf("%d of %d normality tests reject normality (median skewness %.2f)", sum(res$P_Value < ALPHA),
                          nrow(res), median(res$Skewness)))
}, purpose = "Assumption check: are the factor scores normally distributed (parametric vs non-parametric choice)?",
   caveat = "Very powerful at n = 572; departures may be statistically detectable but small.")

# ------------------------------------------------------------------------------
# 03  ANDERSON-DARLING k-SAMPLE TEST  (do the groups share one distribution?)
# ------------------------------------------------------------------------------
run_test("03_Anderson_Darling_k_Sample", "Anderson-Darling k-sample test", function(dir) {
  adk_row <- function(outcome, factor) {
    dat <- data_BCFA; ok <- !is.na(dat[[outcome]]) & !is.na(dat[[factor]])
    grp <- split(dat[[outcome]][ok], as.character(dat[[factor]][ok])); k_all <- length(grp)
    grp <- grp[sapply(grp, length) >= 2]                       # ad.test needs n >= 2 per group
    a <- kSamples::ad.test(unname(grp))$ad
    data.frame(Outcome = outcome, Factor = factor, K_Groups = k_all, Groups_Used = length(grp),
               N_Used = sum(sapply(grp, length)), AD = a[1, 1], T_AD = a[1, 2], P_Value = a[1, 3],
               P_Value_Ties_Adjusted = a[2, 3])
  }
  res <- rbind_list(lapply(seq_len(nrow(GRID_BCFA_ALL)), function(i) adk_row(GRID_BCFA_ALL$Outcome[i], GRID_BCFA_ALL$Factor[i])))
  res$P_Holm <- holm_safe(res$P_Value)
  res$Decision <- ifelse(res$P_Value < ALPHA, "Distributions differ", "No evidence of difference")
  write_table(res, "Results", "Anderson-Darling k-sample test: all outcome x factor combinations",
              "H0: all groups are drawn from the same continuous distribution (sensitive to shifts in location, spread and shape). Groups with n < 2 are dropped (Groups_Used < K_Groups). P_Value = version 1 (continuous data), as in the class.")
  register(data.frame(Dataset = DATASET_LABEL[["BCFA"]], Outcome = res$Outcome, Factor = res$Factor, N = res$N_Used,
                      Statistic_Name = "T_AD (standardised)", Statistic = res$T_AD, DF = res$Groups_Used - 1,
                      P_Value = res$P_Value, Note = ifelse(res$Groups_Used < res$K_Groups, "groups with n < 2 dropped", NA)),
           sub_test = "AD k-sample", comp_col = "AD k-sample")
  for (f in ALL_DEMO) {
    long <- do.call(rbind, lapply(FACTORS, function(o) { g <- as.character(data_BCFA[[f]])
      keep <- g %in% names(which(table(g) >= 2))
      data.frame(Outcome = o, Group = factor(g[keep], levels = ord_levels(f, g[keep])), y = data_BCFA[[o]][keep]) }))
    show(ggplot(long, aes(y, colour = Group)) + stat_ecdf(linewidth = .7) + facet_wrap(~Outcome, scales = "free_x") +
           scale_colour_manual(values = rep(PALETTE, 3)) +
           labs(title = paste("Empirical distribution functions by", f), x = NULL, y = "cumulative proportion") + theme_pub())
  }
  list(headline = count_headline(res$P_Value, "distribution comparisons"))
}, purpose = "Do groups come from the same distribution? (omnibus, non-parametric)",
   caveat = "Omnibus only - does not say which groups differ. Location.of.Leaving includes single-case groups that are dropped.")

# ------------------------------------------------------------------------------
# 04  INDEPENDENT-SAMPLES t-TEST  (Student + Welch, all outcomes x two-level factors)
# ------------------------------------------------------------------------------
run_test("04_Independent_t_Test", "Independent-samples t-test", function(dir) {
  tt_row <- function(outcome, factor) {
    tg <- two_groups(data_BCFA, outcome, factor); a <- tg$y1; b <- tg$y2
    st <- t.test(a, b, var.equal = TRUE); we <- t.test(a, b, var.equal = FALSE)
    lev <- car::leveneTest(tg$y ~ factor(tg$g), center = median)$`Pr(>F)`[1]
    dd <- cohens_d(a, b)
    data.frame(Outcome = outcome, Factor = factor, Group1 = tg$lv[1], Group2 = tg$lv[2], N1 = length(a), N2 = length(b),
               Mean1 = mean(a), Mean2 = mean(b), SD1 = sd(a), SD2 = sd(b), Mean_Diff = mean(a) - mean(b),
               CI_Lower = we$conf.int[1], CI_Upper = we$conf.int[2],
               Student_t = unname(st$statistic), Student_DF = unname(st$parameter), Student_P = st$p.value,
               Welch_t = unname(we$statistic), Welch_DF = unname(we$parameter), Welch_P = we$p.value,
               Levene_P = lev, Cohen_d = dd[["d"]], Hedges_g = dd[["g"]], d_CI_Lower = dd[["lwr"]], d_CI_Upper = dd[["upr"]],
               Effect_Label = as.character(label_d(dd[["d"]])))
  }
  res <- rbind_list(lapply(seq_len(nrow(GRID_BCFA_TWO)), function(i) tt_row(GRID_BCFA_TWO$Outcome[i], GRID_BCFA_TWO$Factor[i])))
  res$Welch_P_Holm <- holm_safe(res$Welch_P)
  write_table(res, "Results", "Independent-samples t-test (Student and Welch): all outcome x two-level factor combinations",
              paste("Mean_Diff = Group1 - Group2 (groups sorted alphabetically); 95% CI is for the Welch difference. Welch's test is the primary result (no equal-variance assumption); Student's is the original class behaviour.",
                    "Cohort = 2019 vs 2025 survey wave: these are different respondents, so an INDEPENDENT test is required (the original 'paired' before/after test paired unrelated people)."))
  register(data.frame(Dataset = DATASET_LABEL[["BCFA"]], Outcome = res$Outcome, Factor = res$Factor, N = res$N1 + res$N2,
                      Statistic_Name = "t (Welch)", Statistic = res$Welch_t, DF = round(res$Welch_DF, 1), P_Value = res$Welch_P,
                      Effect_Size_Name = "Hedges g", Effect_Size = res$Hedges_g,
                      Note = paste0(res$Group1, " - ", res$Group2, " = ", round(res$Mean_Diff, 3))),
           sub_test = "Welch t-test", comp_col = "Welch t-test")
  for (f in TWO_GROUP) show(plot_group_box(data_BCFA, FACTORS, f, paste("Factor scores by", f, "(independent-samples t-test)")))
  fp <- res; fp$Label <- paste(fp$Outcome, "|", fp$Factor)
  show(ggplot(fp, aes(Cohen_d, reorder(Label, Cohen_d))) + geom_vline(xintercept = 0, linetype = 2) +
         geom_errorbar(aes(xmin = d_CI_Lower, xmax = d_CI_Upper), orientation = "y", width = .2) +
         geom_point(aes(colour = Welch_P_Holm < ALPHA), size = 3) +
         scale_colour_manual(values = c("FALSE" = PALETTE[8], "TRUE" = PALETTE[2]), name = "Holm-significant") +
         labs(title = "Standardised mean differences (Cohen's d, 95% CI)", x = "Cohen's d (Group1 - Group2)", y = NULL) + theme_pub())
  list(headline = count_headline(res$Welch_P, "t-tests"))
}, purpose = "Compare the mean of each factor score between two independent groups (Gender, survey Cohort)",
   caveat = "Assumes approximately normal scores (see 02); Welch used as the primary result. Gender and Cohort are not independent of each other (see 15).")

# ------------------------------------------------------------------------------
# 05  ONE-SAMPLE t-TEST  (group mean versus the reference value MU_REFERENCE)
# ------------------------------------------------------------------------------
run_test("05_One_Sample_t_Test", "One-sample t-test", function(dir) {
  os_row <- function(outcome, scope, group, x) {
    tt <- t.test(x, mu = MU_REFERENCE)
    data.frame(Outcome = outcome, Scope = scope, Group = group, N = length(x), Mu = MU_REFERENCE, Mean = mean(x), SD = sd(x),
               SE = sd(x) / sqrt(length(x)), t = unname(tt$statistic), DF = unname(tt$parameter), P_Value = tt$p.value,
               CI_Lower = tt$conf.int[1], CI_Upper = tt$conf.int[2], Cohen_d = (mean(x) - MU_REFERENCE) / sd(x))
  }
  rows <- list()
  for (o in FACTORS) {
    rows[[length(rows) + 1]] <- os_row(o, "Overall", "All respondents", data_BCFA[[o]])
    for (f in TWO_GROUP) for (lv in sort(unique(data_BCFA[[f]])))
      rows[[length(rows) + 1]] <- os_row(o, f, lv, data_BCFA[[o]][data_BCFA[[f]] == lv])
  }
  res <- rbind_list(rows)
  write_table(res, "Results", paste0("One-sample t-test against mu = ", MU_REFERENCE),
              paste("The factor scores are standardised (grand mean = 0), so the 'Overall' rows are 0 by construction and only serve as a check. A subgroup mean different from 0 means the subgroup differs from the grand mean.",
                    "The original script tested against mu = 5.0 and mu = 1.0, which are not meaningful reference values for standardised scores; change MU_REFERENCE in the configuration if a substantive benchmark exists."))
  register(data.frame(Dataset = DATASET_LABEL[["BCFA"]], Outcome = res$Outcome, Factor = res$Scope, Comparison = res$Group,
                      N = res$N, Statistic_Name = "t", Statistic = res$t, DF = res$DF, P_Value = res$P_Value,
                      Effect_Size_Name = "Cohen's d (vs mu)", Effect_Size = res$Cohen_d),
           sub_test = "One-sample t")
  res$Label <- paste(res$Scope, res$Group, sep = ": ")
  show(ggplot(res, aes(Mean, Label)) + geom_vline(xintercept = MU_REFERENCE, colour = PALETTE[2], linetype = 2) +
         geom_errorbar(aes(xmin = CI_Lower, xmax = CI_Upper), orientation = "y", width = .25) + geom_point(size = 2.4, colour = PALETTE[1]) +
         facet_wrap(~Outcome, scales = "free_x") +
         labs(title = paste0("Group means (95% CI) versus the reference value ", MU_REFERENCE), x = "mean factor score", y = NULL) + theme_pub())
  ov <- res[res$Scope != "Overall", ]
  list(headline = paste0(count_headline(ov$P_Value, "subgroup-vs-reference tests"), "; overall rows are 0 by construction"))
}, purpose = "Is a group mean different from a reference value?",
   caveat = "Reference value is the grand mean (0) because the scores are standardised - the original mu = 5 / 1 had no meaning for these scores.")

# ------------------------------------------------------------------------------
# 06  MANN-WHITNEY U TEST  (factor scores x Gender/Cohort, ranked items x Gender)
# ------------------------------------------------------------------------------
mw_ks_grid <- rbind(data.frame(Dataset = "BCFA", GRID_BCFA_TWO, stringsAsFactors = FALSE),
                    data.frame(Dataset = "RANK", GRID_RANK_GENDER, stringsAsFactors = FALSE))

run_test("06_Mann_Whitney_U_Test", "Mann-Whitney U test", function(dir) {
  mw_row <- function(dataset, outcome, factor) {
    tg <- two_groups(DATASETS[[dataset]], outcome, factor); a <- tg$y1; b <- tg$y2
    w  <- tryCatch(wilcox.test(a, b, conf.int = TRUE), error = function(e) wilcox.test(a, b))
    W  <- unname(w$statistic); n1 <- length(a); n2 <- length(b)
    data.frame(Dataset = DATASET_LABEL[[dataset]], Outcome = outcome, Factor = factor, Group1 = tg$lv[1], Group2 = tg$lv[2],
               N1 = n1, N2 = n2, Median1 = median(a), Median2 = median(b), U_W = W, P_Value = w$p.value,
               HL_Shift = num1(w$estimate), HL_CI_Lower = num1(w$conf.int[1]), HL_CI_Upper = num1(w$conf.int[2]),
               Rank_Biserial_r = 2 * W / (n1 * n2) - 1, Prob_G1_Greater = W / (n1 * n2))
  }
  res <- rbind_list(lapply(seq_len(nrow(mw_ks_grid)), function(i) mw_row(mw_ks_grid$Dataset[i], mw_ks_grid$Outcome[i], mw_ks_grid$Factor[i])))
  res$P_Holm <- holm_safe(res$P_Value)
  res$Effect_Label <- as.character(label_rb(res$Rank_Biserial_r))
  write_table(res, "Results", "Mann-Whitney U test: factor scores by Gender / Cohort and ranked items by Gender",
              paste("U_W is the statistic of Group1 (alphabetically first). Rank_Biserial_r > 0 means Group1 tends to score higher; Prob_G1_Greater is the probability that a random Group1 case exceeds a random Group2 case (ties count half).",
                    "HL_Shift = Hodges-Lehmann location shift. Ranked items contain many ties, so p-values use the normal approximation."))
  register(data.frame(Dataset = res$Dataset, Outcome = res$Outcome, Factor = res$Factor, N = res$N1 + res$N2,
                      Statistic_Name = "U (W)", Statistic = res$U_W, P_Value = res$P_Value,
                      Effect_Size_Name = "Rank-biserial r", Effect_Size = res$Rank_Biserial_r,
                      Note = paste0("Group1 = ", res$Group1)),
           sub_test = "Mann-Whitney", comp_col = "Mann-Whitney U")
  for (f in TWO_GROUP) show(plot_group_box(data_BCFA, FACTORS, f, paste("Factor scores by", f, "(Mann-Whitney U test)")))
  lk <- do.call(rbind, lapply(RANKED_ITEMS, function(v)
    data.frame(Item = v, Gender = data_BOrRank$Gender, Response = factor(data_BOrRank[[v]], levels = 1:5))))
  show(ggplot(lk, aes(Gender, fill = Response)) + geom_bar(position = "fill") + facet_wrap(~Item, ncol = 5) +
         scale_fill_brewer(palette = "RdYlBu", direction = -1) + scale_y_continuous(labels = scales::percent) +
         labs(title = "Ranked items by gender (share of responses 1-5)", x = NULL, y = NULL) +
         theme_pub() + theme(strip.text = element_text(size = 6.5), axis.text.x = element_text(size = 7)))
  res$Label <- paste(res$Outcome, "|", res$Factor)
  show(ggplot(res, aes(Rank_Biserial_r, reorder(Label, Rank_Biserial_r))) + geom_vline(xintercept = 0, linetype = 2) +
         geom_segment(aes(x = 0, xend = Rank_Biserial_r, yend = Label), colour = PALETTE[8]) +
         geom_point(aes(colour = P_Holm < ALPHA), size = 3) +
         scale_colour_manual(values = c("FALSE" = PALETTE[8], "TRUE" = PALETTE[2]), name = "Holm-significant") +
         labs(title = "Mann-Whitney effect sizes (rank-biserial r)", x = "rank-biserial r (Group1 vs Group2)", y = NULL) + theme_pub())
  list(headline = count_headline(res$P_Value, "Mann-Whitney tests"))
}, purpose = "Compare the distribution (location) of an outcome between two independent groups without assuming normality",
   caveat = "Ties in the ranked items (1-5) reduce power and make p-values approximate.")

# ------------------------------------------------------------------------------
# 07  TWO-SAMPLE KOLMOGOROV-SMIRNOV TEST
# ------------------------------------------------------------------------------
run_test("07_Kolmogorov_Smirnov_Test", "Two-sample Kolmogorov-Smirnov test", function(dir) {
  ks_row <- function(dataset, outcome, factor) {
    tg <- two_groups(DATASETS[[dataset]], outcome, factor)
    k  <- ks.test(tg$y1, tg$y2)
    data.frame(Dataset = DATASET_LABEL[[dataset]], Outcome = outcome, Factor = factor, Group1 = tg$lv[1], Group2 = tg$lv[2],
               N1 = length(tg$y1), N2 = length(tg$y2), D = unname(k$statistic), P_Value = k$p.value,
               Ties_Present = anyDuplicated(c(tg$y1, tg$y2)) > 0)
  }
  res <- rbind_list(lapply(seq_len(nrow(mw_ks_grid)), function(i) ks_row(mw_ks_grid$Dataset[i], mw_ks_grid$Outcome[i], mw_ks_grid$Factor[i])))
  res$P_Holm <- holm_safe(res$P_Value)
  write_table(res, "Results", "Two-sample Kolmogorov-Smirnov test: factor scores by Gender / Cohort and ranked items by Gender",
              "D = largest vertical distance between the two empirical distribution functions. With ties (all ranked items) the K-S test is conservative, so its p-values for the Likert items should be read with caution.")
  register(data.frame(Dataset = res$Dataset, Outcome = res$Outcome, Factor = res$Factor, N = res$N1 + res$N2,
                      Statistic_Name = "D", Statistic = res$D, P_Value = res$P_Value,
                      Effect_Size_Name = "KS D", Effect_Size = res$D,
                      Note = ifelse(res$Ties_Present, "ties present (conservative)", NA)),
           sub_test = "Kolmogorov-Smirnov", comp_col = "Kolmogorov-Smirnov")
  for (f in TWO_GROUP) {
    long <- do.call(rbind, lapply(FACTORS, function(o) data.frame(Outcome = o, Group = data_BCFA[[f]], y = data_BCFA[[o]])))
    show(ggplot(long, aes(y, colour = Group)) + stat_ecdf(linewidth = .8) + facet_wrap(~Outcome, scales = "free_x") +
           scale_colour_manual(values = PALETTE) +
           labs(title = paste("Empirical CDFs by", f, "(Kolmogorov-Smirnov)"), x = NULL, y = "cumulative proportion") + theme_pub())
  }
  lk <- do.call(rbind, lapply(RANKED_ITEMS, function(v) data.frame(Item = v, Gender = data_BOrRank$Gender, y = data_BOrRank[[v]])))
  show(ggplot(lk, aes(y, colour = Gender)) + stat_ecdf(geom = "step", linewidth = .7) + facet_wrap(~Item, ncol = 5) +
         scale_colour_manual(values = PALETTE) +
         labs(title = "Ranked items: empirical CDFs by gender", x = "response (1-5)", y = "cumulative proportion") +
         theme_pub() + theme(strip.text = element_text(size = 6.5)))
  list(headline = count_headline(res$P_Value, "Kolmogorov-Smirnov tests"))
}, purpose = "Do two groups have the same overall distribution (any difference in location, spread or shape)?",
   caveat = "Designed for continuous data; conservative for the tied 1-5 Likert items.")

# ==============================================================================
# STEP 7: TEST BLOCKS 08 - 14  (correlation, k-group non-parametric test,
#         regression family, ordinal association)
# ==============================================================================

# ------------------------------------------------------------------------------
# 08  PEARSON CORRELATION  (all pairs of the four factor scores)
# ------------------------------------------------------------------------------
run_test("08_Pearson_Correlation", "Pearson correlation", function(dir) {
  cls <- analy_BCFA$clone()$calculate_pearson_correlation(FACTORS, plot = FALSE)   # author's class = engine for the matrices
  pr  <- t(combn(FACTORS, 2))
  res <- rbind_list(lapply(seq_len(nrow(pr)), function(i) {
    x <- data_BCFA[[pr[i, 1]]]; y <- data_BCFA[[pr[i, 2]]]
    ct <- cor.test(x, y); sp <- suppressWarnings(cor.test(x, y, method = "spearman", exact = FALSE))
    data.frame(Var1 = pr[i, 1], Var2 = pr[i, 2], N = length(x), r = unname(ct$estimate), CI_Lower = ct$conf.int[1],
               CI_Upper = ct$conf.int[2], t = unname(ct$statistic), DF = unname(ct$parameter), P_Value = ct$p.value,
               R2 = unname(ct$estimate)^2, Spearman_rho = unname(sp$estimate), Spearman_P = sp$p.value)
  }))
  res$P_Holm <- holm_safe(res$P_Value); res$Strength <- as.character(label_r(res$r))
  chk <- max(abs(cls$correlation_matrix[cbind(pr[, 1], pr[, 2])] - res$r), abs(cls$p_value_matrix[cbind(pr[, 1], pr[, 2])] - res$P_Value))
  cat("Consistency with regrissorClass$calculate_pearson_correlation: max abs difference =", format(chk), "\n")
  stopifnot(chk < 1e-10)
  write_table(res, "Pairwise_Results", "Pearson correlation of every pair of factor scores",
              "Spearman columns are a rank-based robustness check (scores are not perfectly normal, see test 02). Pairs with |r| > .80 would raise multicollinearity concerns in the regressions.")
  write_table(cls$correlation_matrix, "Matrix_r", "Pearson correlation matrix (r)")
  write_table(cls$p_value_matrix, "Matrix_p", "Pearson correlation matrix (two-sided p-values, unadjusted)")
  hp <- matrix(NA_real_, 4, 4, dimnames = list(FACTORS, FACTORS))
  hp[cbind(pr[, 1], pr[, 2])] <- res$P_Holm; hp[cbind(pr[, 2], pr[, 1])] <- res$P_Holm
  write_table(hp, "Matrix_p_Holm", "Pearson correlation matrix (Holm-adjusted p-values)")
  register(data.frame(Dataset = DATASET_LABEL[["BCFA"]], Outcome = res$Var1, Factor = res$Var2, N = res$N,
                      Statistic_Name = "t (r)", Statistic = res$t, DF = res$DF, P_Value = res$P_Value,
                      Effect_Size_Name = "r", Effect_Size = res$r),
           sub_test = "Pearson r", section = "Numeric pair", comp_col = "Pearson r")
  tl <- do.call(rbind, lapply(seq_len(nrow(res)), function(i) rbind(
    data.frame(A = res$Var1[i], B = res$Var2[i], r = res$r[i], P = res$P_Holm[i]),
    data.frame(A = res$Var2[i], B = res$Var1[i], r = res$r[i], P = res$P_Holm[i]))))
  tl$A <- factor(tl$A, levels = FACTORS); tl$B <- factor(tl$B, levels = rev(FACTORS))
  show(ggplot(tl, aes(A, B, fill = r)) + geom_tile(colour = "white") +
         geom_text(aes(label = sprintf("%.2f%s", r, stars(P))), size = 4.2) +
         scale_fill_gradient2(low = PALETTE[2], mid = "white", high = PALETTE[1], limits = c(-1, 1)) +
         labs(title = "Pearson correlations between the factor scores", subtitle = "stars: Holm-adjusted significance (* <.05, ** <.01, *** <.001)",
              x = NULL, y = NULL) + theme_pub())
  panel_r <- function(x, y, ...) { usr <- par("usr"); on.exit(par(usr = usr)); par(usr = c(0, 1, 0, 1))
    text(.5, .5, sprintf("r = %.2f", cor(x, y)), cex = 1.5) }
  pairs(data_BCFA[FACTORS], lower.panel = panel.smooth, upper.panel = panel_r, pch = 16,
        col = adjustcolor(PALETTE[1], .3), main = "Scatter-plot matrix of the factor scores")
  list(headline = sprintf("%d of %d correlations significant; strongest |r| = %.2f (%s ~ %s)", sum(res$P_Holm < ALPHA), nrow(res),
                          max(abs(res$r)), res$Var1[which.max(abs(res$r))], res$Var2[which.max(abs(res$r))]))
}, purpose = "Linear association between pairs of continuous factor scores",
   caveat = "Correlation is not causation; all four scores come from one cross-sectional survey (common-method variance).")

# ------------------------------------------------------------------------------
# 09  KRUSKAL-WALLIS H TEST + PAIRWISE MANN-WHITNEY POST-HOC
#     ONE test: all four factor scores x all five multi-level factors
# ------------------------------------------------------------------------------
run_test("09_Kruskal_Wallis_Pairwise_MW", "Kruskal-Wallis H test (+ pairwise Mann-Whitney)", function(dir) {
  a <- analy_BCFA$clone()
  kw_rows <- list(); desc_rows <- list(); pw_rows <- list()
  for (f in MULTI_GROUP) for (o in FACTORS) {
    ok <- !is.na(data_BCFA[[o]]) & !is.na(data_BCFA[[f]]); y <- data_BCFA[[o]][ok]; g <- as.character(data_BCFA[[f]][ok])
    kw <- a$perform_kruskal_wallis(o, f, plot = FALSE)                       # author's class = engine for H, df, p
    n <- length(y); k <- length(unique(g)); H <- unname(kw$h_statistic)
    kw_rows[[length(kw_rows) + 1]] <- data.frame(Outcome = o, Factor = f, K_Groups = k, N = n, H = H,
      DF = unname(kw$degrees_of_freedom), P_Value = kw$p_value, Epsilon2 = H / (n - 1),
      Smallest_Group_n = min(table(g)))
    rk <- rank(y)
    desc_rows[[length(desc_rows) + 1]] <- cbind(Outcome = o, Factor = f, do.call(rbind, lapply(ord_levels(f, g), function(l)
      data.frame(Group = l, N = sum(g == l), Median = median(y[g == l]), IQR = IQR(y[g == l]), Mean_Rank = mean(rk[g == l])))))
    if (kw$p_value < ALPHA) {                                                # post-hoc only after a significant omnibus test (as in the original)
      pairs <- combn(ord_levels(f, g), 2, simplify = FALSE)
      pw <- rbind_list(lapply(pairs, function(pp) {
        x1 <- y[g == pp[1]]; x2 <- y[g == pp[2]]; w <- wilcox.test(x1, x2); W <- unname(w$statistic)
        data.frame(Outcome = o, Factor = f, Group1 = pp[1], Group2 = pp[2], N1 = length(x1), N2 = length(x2),
                   Median1 = median(x1), Median2 = median(x2), U_W = W, P_Value = w$p.value,
                   Rank_Biserial_r = 2 * W / (length(x1) * length(x2)) - 1,
                   Small_Group_Flag = min(length(x1), length(x2)) < MIN_N_POSTHOC)
      }))
      pw$P_Holm <- holm_safe(pw$P_Value); pw$P_Bonferroni <- bonf_safe(pw$P_Value)   # family = the pairs of THIS outcome x factor
      pw_rows[[length(pw_rows) + 1]] <- pw
    }
  }
  kw <- rbind_list(kw_rows); kw$P_Holm_All_Tests <- holm_safe(kw$P_Value)
  kw$Effect_Label <- as.character(label_eps2(kw$Epsilon2))
  write_table(kw, "Omnibus_Results", "Kruskal-Wallis H test: all outcome x factor combinations",
              paste("H is chi-square distributed with K_Groups - 1 df. Epsilon2 = H / (N - 1) (Tomczak & Tomczak, 2014); labels follow Rea & Parker (1992).",
                    "P_Holm_All_Tests corrects across all 20 omnibus tests. Groups with n = 1 (Location.of.Leaving) are included in H exactly as in the original analysis but carry almost no information."))
  write_table(rbind_list(desc_rows), "Group_Descriptives", "Median, IQR and mean rank per group")
  pw <- rbind_list(pw_rows)
  if (nrow(pw)) {
    write_table(pw, "Pairwise_MannWhitney", "Pairwise Mann-Whitney comparisons after a significant Kruskal-Wallis test",
                paste("Original design kept: pairs are only examined when the omnibus test is significant. P_Value is UNADJUSTED (as in the original script);",
                      "P_Holm / P_Bonferroni correct within the pairs of each outcome x factor. Small_Group_Flag marks pairs with a group of n <", MIN_N_POSTHOC, "- read those as descriptive only."))
    sig_tab <- aggregate(cbind(Raw = P_Value < ALPHA, Holm = P_Holm < ALPHA, Bonferroni = P_Bonferroni < ALPHA, Pairs = TRUE) ~ Outcome + Factor, data = pw, FUN = sum)
    write_table(sig_tab, "Pairwise_Survival_Of_Correction", "Pairwise comparisons that remain significant after correction",
                "How many of the pairwise Mann-Whitney comparisons are significant raw, after Holm, and after Bonferroni.")
  }
  register(data.frame(Dataset = DATASET_LABEL[["BCFA"]], Outcome = kw$Outcome, Factor = kw$Factor, N = kw$N,
                      Statistic_Name = "H", Statistic = kw$H, DF = kw$DF, P_Value = kw$P_Value,
                      Effect_Size_Name = "epsilon-squared", Effect_Size = kw$Epsilon2),
           sub_test = "Kruskal-Wallis", comp_col = "Kruskal-Wallis")
  if (nrow(pw)) register(data.frame(Dataset = DATASET_LABEL[["BCFA"]], Outcome = pw$Outcome, Factor = pw$Factor,
                      Comparison = paste(pw$Group1, "vs", pw$Group2), N = pw$N1 + pw$N2, Statistic_Name = "U (W)", Statistic = pw$U_W,
                      P_Value = pw$P_Value, Effect_Size_Name = "Rank-biserial r", Effect_Size = pw$Rank_Biserial_r,
                      Sig_Holm = pw$P_Holm < ALPHA, Note = ifelse(pw$Small_Group_Flag, paste0("group n < ", MIN_N_POSTHOC), NA)),
           sub_test = "Pairwise Mann-Whitney", section = "Pairwise")
  # figures: one page per factor (4 outcomes side by side), then effect sizes
  for (f in MULTI_GROUP) {
    long <- do.call(rbind, lapply(FACTORS, function(o) { r <- kw[kw$Outcome == o & kw$Factor == f, ]
      lab <- sprintf("%s\nH(%d) = %.1f, p %s, eps2 = %.3f", o, r$DF, r$H, ifelse(r$P_Value < .001, "< .001", sprintf("= %.3f", r$P_Value)), r$Epsilon2)
      data.frame(Panel = lab, Group = as.character(data_BCFA[[f]]), y = data_BCFA[[o]]) }))
    long$Group <- factor(long$Group, levels = ord_levels(f, long$Group))
    ncount <- table(long$Group) / length(FACTORS)
    show(ggplot(long, aes(Group, y, fill = Group)) + geom_boxplot(outlier.shape = NA, alpha = .55) +
           geom_jitter(width = .15, alpha = .2, size = .6) + facet_wrap(~Panel, scales = "free_y") +
           scale_fill_manual(values = rep(PALETTE, 3)) +
           scale_x_discrete(labels = function(l) paste0(l, "\n(n=", ncount[l], ")")) +
           labs(title = paste("Kruskal-Wallis:", f), x = NULL, y = NULL) +
           theme_pub() + theme(legend.position = "none", axis.text.x = element_text(size = 7)))
  }
  kw$Label <- paste(kw$Outcome, "|", kw$Factor)
  show(ggplot(kw, aes(Epsilon2, reorder(Label, Epsilon2))) +
         geom_segment(aes(x = 0, xend = Epsilon2, yend = Label), colour = PALETTE[8]) +
         geom_point(aes(colour = P_Holm_All_Tests < ALPHA), size = 3) +
         scale_colour_manual(values = c("FALSE" = PALETTE[8], "TRUE" = PALETTE[2]), name = "Holm-significant") +
         labs(title = "Kruskal-Wallis effect sizes (epsilon-squared)", x = "epsilon-squared", y = NULL) + theme_pub())
  list(headline = paste0(count_headline(kw$P_Value, "Kruskal-Wallis tests"),
                         if (nrow(pw)) sprintf("; post-hoc: %d of %d pairs significant unadjusted, %d after Holm", sum(pw$P_Value < ALPHA), nrow(pw), sum(pw$P_Holm < ALPHA)) else ""))
}, purpose = "Do three or more groups differ in an outcome (rank-based, no normality assumption)?",
   caveat = "Post-hoc pairs are only run after a significant omnibus test and are unadjusted in the original; several groups are tiny (n = 1 - 19).")

# ------------------------------------------------------------------------------
# 10  LINEAR REGRESSION  (simple, multiple, ANCOVA, interaction; one block)
# ------------------------------------------------------------------------------
REG_SPECS <- list(
  list(outcome = "Performance",  predictors = c("Th_AQ_Effect", "Li_So_Effect", "Sensitivity"), demo = NULL),
  list(outcome = "Sensitivity",  predictors = c("Th_AQ_Effect", "Li_So_Effect", "Performance"), demo = NULL),
  list(outcome = "Th_AQ_Effect", predictors = c("Sensitivity", "Li_So_Effect", "Performance"), demo = NULL),
  list(outcome = "Li_So_Effect", predictors = c("Sensitivity", "Th_AQ_Effect", "Performance"), demo = NULL),
  list(outcome = "Performance",  predictors = c("Th_AQ_Effect", "Li_So_Effect"), demo = c("Gender", "age")),
  list(outcome = "Performance",  predictors = c("Th_AQ_Effect", "Li_So_Effect"), demo = c("Location.of.Leaving", "Occupation", "Length", "Weight")),
  list(outcome = "Sensitivity",  predictors = c("Th_AQ_Effect", "Li_So_Effect"), demo = c("Length", "Weight")),
  list(outcome = "Sensitivity",  predictors = c("Th_AQ_Effect", "Li_So_Effect"), demo = c("Gender", "age")),
  list(outcome = "Sensitivity",  predictors = c("Th_AQ_Effect", "Li_So_Effect"), demo = c("Location.of.Leaving", "Occupation")),
  list(outcome = "Th_AQ_Effect", predictors = c("Sensitivity", "Li_So_Effect", "Performance"), demo = c("Length", "Weight")),
  list(outcome = "Th_AQ_Effect", predictors = c("Sensitivity", "Li_So_Effect", "Performance"), demo = c("Gender", "age")),
  list(outcome = "Th_AQ_Effect", predictors = c("Sensitivity", "Li_So_Effect", "Performance"), demo = c("Location.of.Leaving", "Occupation"))
)
# One pass over all specifications through the author's class; the logistic models (test 11)
# come from the very same calls, so they are cached here and re-used.
get_reg_runs <- function() {
  if (!is.null(STATE$reg_runs)) return(STATE$reg_runs)
  STATE$reg_runs <- lapply(REG_SPECS, function(s) {
    a <- analy_BCFA$clone()
    res <- a$perform_comprehensive_regression_analysis(outcome_var = s$outcome, predictors = s$predictors,
             demographic_predictors = s$demo, interaction_terms = !is.null(s$demo), include_logistic = !is.null(s$demo))
    list(spec = s, res = res, median_cut = median(analy_BCFA$data[[s$outcome]], na.rm = TRUE))
  })
  STATE$reg_runs
}
demo_label <- function(s) if (is.null(s$demo)) "numeric predictors" else paste(s$demo, collapse = "+")
lm_ci <- function(mdl) { cf <- summary(mdl)$coefficients; q <- qt(0.975, mdl$df.residual)
  data.frame(Term = rownames(cf), Estimate = cf[, 1], SE = cf[, 2], t = cf[, 3], P_Value = cf[, 4],
             CI_Lower = cf[, 1] - q * cf[, 2], CI_Upper = cf[, 1] + q * cf[, 2], row.names = NULL) }

run_test("10_Linear_Regression", "Linear regression", function(dir) {
  runs <- get_reg_runs()
  models <- list(); coefs <- list(); vifs <- list(); anovas <- list(); inter <- list(); keep <- list()
  add_model <- function(id, s, type, mdl) {
    sm <- summary(mdl); f <- sm$fstatistic; mf <- model.frame(mdl)
    y <- mf[[1]]; shap <- tryCatch(shapiro.test(resid(mdl))$p.value, error = function(e) NA_real_)
    models[[length(models) + 1]] <<- data.frame(Model_ID = id, Outcome = s$outcome, Model_Type = type,
      Predictors = paste(attr(terms(mdl), "term.labels"), collapse = " + "), N = nobs(mdl), K_Params = length(coef(mdl)),
      R2 = sm$r.squared, Adj_R2 = sm$adj.r.squared, F = unname(f[1]), DF1 = unname(f[2]), DF2 = unname(f[3]),
      P_Model = pf(f[1], f[2], f[3], lower.tail = FALSE), AIC = AIC(mdl), BIC = BIC(mdl), RMSE = sqrt(mean(resid(mdl)^2)),
      Shapiro_Resid_P = shap)
    cf <- lm_ci(mdl); cf$Model_ID <- id; cf$Outcome <- s$outcome; cf$Model_Type <- type
    if (type %in% c("Simple regression", "Multiple regression")) {
      preds <- setdiff(names(mf), names(mf)[1])
      cf$Std_Beta <- ifelse(cf$Term %in% preds, cf$Estimate * sapply(cf$Term, function(t) if (t %in% preds) sd(mf[[t]]) else NA) / sd(y), NA)
    } else cf$Std_Beta <- NA_real_
    coefs[[length(coefs) + 1]] <<- cf[, c("Model_ID", "Outcome", "Model_Type", "Term", "Estimate", "SE", "t", "P_Value", "CI_Lower", "CI_Upper", "Std_Beta")]
    keep[[id]] <<- list(model = mdl, spec = s, type = type)
  }
  for (r in runs) {
    s <- r$spec; res <- r$res; lab <- demo_label(s)
    if (is.null(s$demo)) {
      for (nm in grep("^simple_", names(res), value = TRUE))
        add_model(paste0(s$outcome, " ~ ", sub("^simple_", "", nm)), s, "Simple regression", res[[nm]]$model)
      add_model(paste0(s$outcome, " ~ ", paste(s$predictors, collapse = " + ")), s, "Multiple regression", res$multiple$model)
      v <- res$multiple$vif
      if (!is.null(v)) vifs[[length(vifs) + 1]] <- data.frame(Model_ID = paste0(s$outcome, " ~ ", paste(s$predictors, collapse = " + ")),
                                                              Predictor = names(v), VIF = as.numeric(v), row.names = NULL)
    } else {
      base_id <- paste0(s$outcome, " ~ ", paste(s$predictors, collapse = " + "), " + [", lab, "]")
      add_model(paste0(base_id, " (ANCOVA)"), s, "ANCOVA", res$demographic$model)
      add_model(paste0(base_id, " (interaction)"), s, "Interaction", res$interaction$model)
      for (nm in grep("^demo_anova_", names(res), value = TRUE)) {
        an <- as.data.frame(res[[nm]]); v <- sub("^demo_anova_", "", nm); ss_res <- an["Residuals", "Sum Sq"]
        anovas[[length(anovas) + 1]] <- data.frame(Outcome = s$outcome, Factor = v, N = sum(an$Df) + 1, SS = an[v, "Sum Sq"], DF1 = an[v, "Df"],
          DF2 = an["Residuals", "Df"], F = an[v, "F value"], P_Value = an[v, "Pr(>F)"], Eta2_Partial = an[v, "Sum Sq"] / (an[v, "Sum Sq"] + ss_res))
      }
      cmp <- anova(res$demographic$model, res$interaction$model)
      inter[[length(inter) + 1]] <- data.frame(Outcome = s$outcome, Demographics = lab, N = nobs(res$interaction$model),
        F = cmp$F[2], DF1 = abs(cmp$Df[2]), DF2 = cmp$Res.Df[2], P_Value = cmp$`Pr(>F)`[2],
        Delta_R2 = res$interaction$r_squared - res$demographic$r_squared)
    }
  }
  models <- rbind_list(models); coefs <- rbind_list(coefs); anovas <- rbind_list(anovas); inter <- rbind_list(inter); vifs <- rbind_list(vifs)
  write_table(models, "Model_Summary", "Linear regression: fit statistics of every model",
              paste("Simple and multiple models use the continuous factor scores only; ANCOVA adds the demographics as factors; 'interaction' adds every predictor x demographic product.",
                    "Location.of.Leaving contains groups with n = 1 (Sudan, Yemen) that cannot be estimated separately, so models containing it have aliased / unstable coefficients. Shapiro_Resid_P tests normality of the residuals."))
  write_table(coefs, "Coefficients", "Linear regression: all coefficients (95% CI) and standardised betas (simple / multiple models)")
  write_table(vifs, "VIF_Multiple_Models", "Variance inflation factors of the multiple regressions",
              "VIF > 5 (strict) or > 10 (lenient) indicates problematic multicollinearity.")
  write_table(anovas, "Demographic_ANOVA_TypeII", "One-way Type-II ANOVA of each outcome on each demographic factor",
              "From the 'individual demographic effects' step of the class. Partial eta-squared: .01 small, .06 medium, .14 large.")
  write_table(inter, "Interaction_Block_Test", "Do the predictor x demographic interactions improve the ANCOVA model? (nested F-test)")
  # registry -----------------------------------------------------------------
  D <- DATASET_LABEL[["BCFA"]]
  sim <- models[models$Model_Type == "Simple regression", ]
  sc  <- coefs[coefs$Model_Type == "Simple regression" & coefs$Term != "(Intercept)", ]
  sim$Predictor <- sub(".* ~ ", "", sim$Model_ID)
  register(data.frame(Dataset = D, Outcome = sim$Outcome, Factor = sim$Predictor, N = sim$N, Statistic_Name = "t (slope)",
                      Statistic = sc$t[match(sim$Model_ID, sc$Model_ID)], DF = sim$DF2, P_Value = sim$P_Model,
                      Effect_Size_Name = "R2", Effect_Size = sim$R2),
           sub_test = "Simple regression", section = "Numeric pair", comp_col = "Simple regression slope")
  for (tp in c("Multiple regression", "ANCOVA", "Interaction")) {
    m <- models[models$Model_Type == tp, ]
    register(data.frame(Dataset = D, Outcome = m$Outcome, Factor = m$Model_ID, N = m$N, Statistic_Name = "F (model)", Statistic = m$F,
                        DF = paste(m$DF1, m$DF2, sep = ", "), P_Value = m$P_Model, Effect_Size_Name = "Adj R2", Effect_Size = m$Adj_R2),
             sub_test = tp, section = "Model")
  }
  register(data.frame(Dataset = D, Outcome = inter$Outcome, Factor = inter$Demographics, N = inter$N, Statistic_Name = "F (interaction block)",
                      Statistic = inter$F, DF = paste(inter$DF1, inter$DF2, sep = ", "), P_Value = inter$P_Value,
                      Effect_Size_Name = "Delta R2", Effect_Size = inter$Delta_R2),
           sub_test = "Interaction block (nested F)", section = "Model")
  register(data.frame(Dataset = D, Outcome = anovas$Outcome, Factor = anovas$Factor, N = anovas$N, Statistic_Name = "F (Type II)",
                      Statistic = anovas$F, DF = paste(anovas$DF1, anovas$DF2, sep = ", "), P_Value = anovas$P_Value,
                      Effect_Size_Name = "partial eta2", Effect_Size = anovas$Eta2_Partial),
           sub_test = "One-way ANOVA (Type II)", comp_col = "One-way ANOVA (Type II)")
  # figures --------------------------------------------------------------------
  for (o in FACTORS) {
    ss <- sim[sim$Outcome == o, ]
    long <- do.call(rbind, lapply(ss$Predictor, function(p) { d <- na.omit(data_BCFA[c(o, p)])
      data.frame(Panel = sprintf("%s ~ %s\nR2 = %.3f, p %s", o, p, ss$R2[ss$Predictor == p], ifelse(ss$P_Model[ss$Predictor == p] < .001, "< .001", sprintf("= %.3f", ss$P_Model[ss$Predictor == p]))),
                 x = d[[p]], y = d[[o]]) }))
    show(ggplot(long, aes(x, y)) + geom_point(alpha = .3, size = 1, colour = PALETTE[1]) +
           geom_smooth(method = "lm", formula = y ~ x, colour = PALETTE[2], fill = PALETTE[2], alpha = .15) + facet_wrap(~Panel, scales = "free_x") +
           labs(title = paste("Simple linear regressions with", o, "as outcome"), x = NULL, y = o) + theme_pub())
  }
  for (id in models$Model_ID[models$Model_Type == "Multiple regression"]) {
    op <- par(mfrow = c(2, 2), oma = c(0, 0, 2.5, 0)); plot(keep[[id]]$model, which = c(1, 2, 3, 5), pch = 16, col = adjustcolor(PALETTE[1], .5))
    mtext(paste("Residual diagnostics:", id), outer = TRUE, font = 2); par(op)
  }
  cf <- coefs[coefs$Model_Type == "Multiple regression" & coefs$Term != "(Intercept)", ]
  cf$Sd_Ratio <- cf$Std_Beta / cf$Estimate
  cf$Beta_Lower <- cf$CI_Lower * cf$Sd_Ratio; cf$Beta_Upper <- cf$CI_Upper * cf$Sd_Ratio
  show(ggplot(cf, aes(Std_Beta, Term)) + geom_vline(xintercept = 0, linetype = 2) +
         geom_errorbar(aes(xmin = Beta_Lower, xmax = Beta_Upper), orientation = "y", width = .2) +
         geom_point(aes(colour = P_Value < ALPHA), size = 2.8) + facet_wrap(~Outcome, scales = "free_y") +
         scale_colour_manual(values = c("FALSE" = PALETTE[8], "TRUE" = PALETTE[2]), name = "p < .05") +
         labs(title = "Multiple regressions: standardised coefficients (95% CI)", x = "standardised beta", y = NULL) + theme_pub())
  show(ggplot(models, aes(Adj_R2, reorder(Model_ID, Adj_R2), fill = Model_Type)) + geom_col() + scale_fill_manual(values = PALETTE) +
         labs(title = "Adjusted R-squared of every model", x = "adjusted R2", y = NULL, fill = NULL) +
         theme_pub() + theme(axis.text.y = element_text(size = 5.5), legend.position = "bottom"))
  mult <- models[models$Model_Type == "Multiple regression", ]
  list(headline = sprintf("%d models fitted; %d of %d simple slopes significant after Holm; multiple-regression adjusted R2 = %s",
                          nrow(models), sum(holm_safe(sim$P_Model) < ALPHA), nrow(sim), paste(sprintf("%.2f (%s)", mult$Adj_R2, mult$Outcome), collapse = ", ")))
}, purpose = "How much of each factor score is explained by the other scores and by demographics?",
   caveat = "Cross-sectional, so associations only; the four scores are moderately correlated (see VIF); sparse demographic categories make ANCOVA / interaction coefficients unstable.")

# ------------------------------------------------------------------------------
# 11  LOGISTIC REGRESSION  (outcome dichotomised at its median)
# ------------------------------------------------------------------------------
run_test("11_Logistic_Regression", "Logistic regression (median-split outcome)", function(dir) {
  runs <- Filter(function(r) !is.null(r$res$logistic), get_reg_runs())
  mods <- list(); cfs <- list(); keep <- list()
  for (r in runs) {
    s <- r$spec; mdl <- r$res$logistic$model
    id <- paste0(s$outcome, ">median ~ ", paste(c(s$predictors, s$demo), collapse = " + "))
    mf <- model.frame(mdl); y <- mf[[1]]; p <- fitted(mdl)
    auc <- unname(wilcox.test(p[y == 1], p[y == 0])$statistic) / (sum(y == 1) * sum(y == 0))
    n <- length(y); nd <- mdl$null.deviance; dv <- deviance(mdl)
    mods[[length(mods) + 1]] <- data.frame(Model_ID = id, Outcome = s$outcome, Median_Cut = r$median_cut, N = n,
      N_Above_Median = sum(y == 1), N_At_Or_Below = sum(y == 0), K_Params = length(coef(mdl)), AIC = AIC(mdl), Null_Deviance = nd,
      Residual_Deviance = dv, LR_Chi2 = nd - dv, LR_DF = mdl$df.null - mdl$df.residual, P_Model = pchisq(nd - dv, mdl$df.null - mdl$df.residual, lower.tail = FALSE),
      McFadden_R2 = 1 - dv / nd, Nagelkerke_R2 = (1 - exp((dv - nd) / n)) / (1 - exp(-nd / n)), AUC_Apparent = auc, Converged = mdl$converged)
    sm <- summary(mdl)$coefficients; ci <- suppressMessages(confint.default(mdl))
    cfs[[length(cfs) + 1]] <- data.frame(Model_ID = id, Outcome = s$outcome, Term = rownames(sm), Log_Odds = sm[, 1], SE = sm[, 2], z = sm[, 3],
      P_Value = sm[, 4], Odds_Ratio = exp(sm[, 1]), OR_CI_Lower = exp(ci[, 1]), OR_CI_Upper = exp(ci[, 2]), row.names = NULL)
    keep[[id]] <- list(y = y, p = p, auc = auc)
  }
  mods <- rbind_list(mods); cfs <- rbind_list(cfs)
  write_table(mods, "Model_Summary", "Logistic regression: fit statistics of every model",
              paste("Outcome = 1 when the score is ABOVE its median (ties at the median fall in the 0 group). Dichotomising a continuous score discards information - the linear models (test 10) are the primary analysis.",
                    "AUC is apparent (in-sample, optimistic). LR_Chi2 tests the whole model against the intercept-only model."))
  write_table(cfs, "Coefficients_Odds_Ratios", "Logistic regression: odds ratios with Wald 95% CI",
              "Wald intervals are used; for sparse categories (Location.of.Leaving, n = 1 groups) estimates can be unstable (see the warnings in the console log).")
  register(data.frame(Dataset = DATASET_LABEL[["BCFA"]], Outcome = mods$Outcome, Factor = mods$Model_ID, N = mods$N,
                      Statistic_Name = "LR chi-square", Statistic = mods$LR_Chi2, DF = mods$LR_DF, P_Value = mods$P_Model,
                      Effect_Size_Name = "McFadden R2", Effect_Size = mods$McFadden_R2, Note = paste0("AUC = ", round(mods$AUC_Apparent, 3))),
           sub_test = "Model likelihood-ratio test", section = "Model")
  fp <- cfs[cfs$Term %in% FACTORS, ]
  show(ggplot(fp, aes(Odds_Ratio, Term)) + geom_vline(xintercept = 1, linetype = 2) +
         geom_errorbar(aes(xmin = OR_CI_Lower, xmax = OR_CI_Upper), orientation = "y", width = .2) +
         geom_point(aes(colour = P_Value < ALPHA), size = 2.6) + facet_wrap(~Model_ID, ncol = 2) + scale_x_log10() +
         scale_colour_manual(values = c("FALSE" = PALETTE[8], "TRUE" = PALETTE[2]), name = "p < .05") +
         labs(title = "Odds ratios of the factor-score predictors (log scale, 95% CI)", x = "odds ratio", y = NULL) +
         theme_pub() + theme(strip.text = element_text(size = 6)))
  roc <- do.call(rbind, lapply(names(keep), function(id) { k <- keep[[id]]; o <- order(k$p, decreasing = TRUE); yy <- k$y[o]
    data.frame(Model = sprintf("%s\nAUC = %.2f", id, k$auc), FPR = c(0, cumsum(yy == 0) / sum(yy == 0)), TPR = c(0, cumsum(yy == 1) / sum(yy == 1))) }))
  show(ggplot(roc, aes(FPR, TPR)) + geom_abline(linetype = 2, colour = PALETTE[8]) + geom_line(colour = PALETTE[1], linewidth = .8) +
         facet_wrap(~Model, ncol = 3) + coord_equal() +
         labs(title = "ROC curves (in-sample)", x = "false-positive rate", y = "true-positive rate") + theme_pub() + theme(strip.text = element_text(size = 5.5)))
  list(headline = sprintf("%d of %d logistic models significant vs the null (Holm); AUC range %.2f-%.2f (apparent)",
                          sum(holm_safe(mods$P_Model) < ALPHA), nrow(mods), min(mods$AUC_Apparent), max(mods$AUC_Apparent)))
}, purpose = "Probability of an above-median score as a function of the other scores and demographics",
   caveat = "Median-split outcome loses information; separation / instability with single-case Location groups; AUC is in-sample.")

# ------------------------------------------------------------------------------
# 12  ORDINAL LOGISTIC REGRESSION  (proportional-odds model on the ranked items)
# ------------------------------------------------------------------------------
run_test("12_Ordinal_Logistic_Regression", "Ordinal logistic regression", function(dir) {
  a <- analy_BOr$clone()
  outc <- "Performance.under.TC"; preds <- c("TC.sensitivity", "AQ.sensitivity", "Gender")
  m <- a$fit_ordinal_logistic_regression(outcome = outc, predictors = preds, conf_level = 0.95, plot = FALSE)
  mdl <- m$model; mf <- mdl$model
  null <- MASS::polr(reformulate("1", response = outc), data = mf, Hess = TRUE)
  ci <- confint.default(mdl)
  cf <- m$coefficients
  slope <- cf$Term %in% rownames(ci)
  cf$OR_CI_Lower <- NA_real_; cf$OR_CI_Upper <- NA_real_
  cf$OR_CI_Lower[slope] <- exp(ci[cf$Term[slope], 1]); cf$OR_CI_Upper[slope] <- exp(ci[cf$Term[slope], 2])
  cf$Type <- ifelse(slope, "Predictor", "Threshold (cut-point)")
  cf$Odds_Ratio[!slope] <- NA
  lr <- 2 * (as.numeric(logLik(mdl)) - as.numeric(logLik(null))); df_lr <- length(coef(mdl))
  fit <- data.frame(Outcome = outc, Predictors = paste(preds, collapse = " + "), N = nobs(mdl), Levels = nlevels(mf[[1]]),
                    LR_Chi2 = lr, DF = df_lr, P_Model = pchisq(lr, df_lr, lower.tail = FALSE),
                    McFadden_R2 = 1 - as.numeric(logLik(mdl)) / as.numeric(logLik(null)), AIC = AIC(mdl), Residual_Deviance = deviance(mdl))
  write_table(fit, "Model_Summary", "Ordinal (proportional-odds) logistic regression: model fit")
  write_table(cf[, c("Type", "Term", "Estimate", "Std_Error", "Z_Value", "P_Value", "Odds_Ratio", "OR_CI_Lower", "OR_CI_Upper")], "Coefficients_Odds_Ratios",
              "Ordinal logistic regression: coefficients and odds ratios (Wald 95% CI)",
              "Odds ratio > 1: higher values of the predictor raise the odds of a higher performance category. p-values use the normal approximation of the t value (as in the class).")
  po <- m$proportional_odds_test
  if (!is.null(po)) write_table(as.matrix(po), "Proportional_Odds_Brant_Test", "Brant test of the proportional-odds assumption",
                                "A significant row means the odds ratio of that predictor is not constant across the cut-points (assumption violated).")
  pr <- cf[cf$Type == "Predictor", ]
  register(data.frame(Dataset = DATASET_LABEL[["RANK"]], Outcome = outc, Factor = paste(preds, collapse = " + "), N = fit$N,
                      Statistic_Name = "LR chi-square", Statistic = fit$LR_Chi2, DF = fit$DF, P_Value = fit$P_Model,
                      Effect_Size_Name = "McFadden R2", Effect_Size = fit$McFadden_R2),
           sub_test = "Model likelihood-ratio test", section = "Model")
  register(data.frame(Dataset = DATASET_LABEL[["RANK"]], Outcome = outc, Factor = pr$Term, N = fit$N, Statistic_Name = "z (Wald)",
                      Statistic = pr$Z_Value, P_Value = pr$P_Value, Effect_Size_Name = "Odds ratio", Effect_Size = pr$Odds_Ratio),
           sub_test = "Predictor (Wald z)", section = "Model")
  show(ggplot(pr, aes(Odds_Ratio, reorder(Term, Odds_Ratio))) + geom_vline(xintercept = 1, linetype = 2) +
         geom_errorbar(aes(xmin = OR_CI_Lower, xmax = OR_CI_Upper), orientation = "y", width = .15) +
         geom_point(aes(colour = P_Value < ALPHA), size = 3) +
         scale_colour_manual(values = c("FALSE" = PALETTE[8], "TRUE" = PALETTE[2]), name = "p < .05") + scale_x_log10() +
         labs(title = paste("Ordinal logistic regression:", outc), x = "odds ratio (log scale, 95% CI)", y = NULL) + theme_pub())
  gender_ref <- (mdl$xlevels$Gender %||% sort(unique(as.character(mf$Gender))))[1]
  pp <- do.call(rbind, lapply(sort(unique(a$data$TC.sensitivity)), function(v) {
    nd <- data.frame(TC.sensitivity = v, AQ.sensitivity = mean(mf$AQ.sensitivity), Gender = gender_ref)
    pr_ <- predict(mdl, nd, type = "probs"); data.frame(TC.sensitivity = v, Category = names(pr_), Probability = as.numeric(pr_)) }))
  show(ggplot(pp, aes(TC.sensitivity, Probability, colour = Category)) + geom_line(linewidth = .9) + geom_point() +
         scale_colour_manual(values = PALETTE) +
         labs(title = paste("Predicted probability of each", outc, "category"),
              subtitle = paste0("AQ.sensitivity at its mean, Gender = ", gender_ref), x = "TC.sensitivity") + theme_pub())
  list(headline = sprintf("Model LR chi2(%d) = %.1f, p %s, McFadden R2 = %.3f; %d of %d predictors significant", df_lr, lr, fmt_p(fit$P_Model), fit$McFadden_R2,
                          sum(pr$P_Value < ALPHA), nrow(pr)))
}, purpose = "Predict an ordinal (1-5) response from ordinal / categorical predictors",
   caveat = "Assumes proportional odds (see Brant table); one model only (as in the original), so no multiplicity issue but limited scope.")

# ------------------------------------------------------------------------------
# 13 / 14  ORDINAL ASSOCIATION: KENDALL'S TAU-b  and  GOODMAN-KRUSKAL GAMMA
#          (all pairs of the 13 ranked items)
# ------------------------------------------------------------------------------
ord_pairs <- t(combn(RANKED_ITEMS, 2))
plot_assoc <- function(res, coef_col, label) {
  tl <- rbind(data.frame(A = res$Var1, B = res$Var2, v = res[[coef_col]], P = res$P_Holm),
              data.frame(A = res$Var2, B = res$Var1, v = res[[coef_col]], P = res$P_Holm))
  tl$A <- factor(tl$A, levels = RANKED_ITEMS); tl$B <- factor(tl$B, levels = rev(RANKED_ITEMS))
  show(ggplot(tl, aes(A, B, fill = v)) + geom_tile(colour = "white") +
         geom_text(aes(label = ifelse(is.na(P), "", ifelse(P < ALPHA, "*", ""))), size = 4) +
         scale_fill_gradient2(low = PALETTE[2], mid = "white", high = PALETTE[1], limits = c(-1, 1), name = label) +
         labs(title = paste(label, "between the ranked items"), subtitle = "* = significant after Holm correction across all pairs", x = NULL, y = NULL) +
         theme_pub() + theme(axis.text.x = element_text(angle = 45, hjust = 1)))
  top <- head(res[order(-abs(res[[coef_col]])), ], 15); top$Pair <- paste(top$Var1, "-", top$Var2)
  top$Value <- top[[coef_col]]; top$Abs_Value <- abs(top$Value)
  show(ggplot(top, aes(Abs_Value, reorder(Pair, Abs_Value), fill = Value > 0)) + geom_col() +
         scale_fill_manual(values = c("TRUE" = PALETTE[1], "FALSE" = PALETTE[2]), labels = c("negative", "positive"), name = NULL) +
         labs(title = paste("15 strongest", label, "pairs"), x = paste("|", label, "|"), y = NULL) + theme_pub())
}

run_test("13_Kendall_Tau_b", "Kendall's tau-b (ordinal association)", function(dir) {
  res <- rbind_list(lapply(seq_len(nrow(ord_pairs)), function(i) {
    x <- data_BOrRank[[ord_pairs[i, 1]]]; y <- data_BOrRank[[ord_pairs[i, 2]]]
    ct <- cor.test(x, y, method = "kendall", exact = FALSE)
    data.frame(Var1 = ord_pairs[i, 1], Var2 = ord_pairs[i, 2], N = length(x), Tau_b = unname(ct$estimate), Z = unname(ct$statistic), P_Value = ct$p.value)
  }))
  res$P_Holm <- holm_safe(res$P_Value); res$Strength <- as.character(label_r(res$Tau_b))
  write_table(res, "Pairwise_Results", "Kendall's tau-b for every pair of ranked items (78 pairs)",
              "tau-b corrects for ties (essential for 1-5 items). Holm correction across all 78 pairs. Strength bands are descriptive conventions for |tau|.")
  write_table(res[res$P_Holm < ALPHA, ], "Significant_After_Holm", "Pairs significant after Holm correction")
  register(data.frame(Dataset = DATASET_LABEL[["RANK"]], Outcome = res$Var1, Factor = res$Var2, N = res$N, Statistic_Name = "z",
                      Statistic = res$Z, P_Value = res$P_Value, Effect_Size_Name = "Kendall tau-b", Effect_Size = res$Tau_b),
           sub_test = "Kendall tau-b", section = "Ordinal pair")
  plot_assoc(res, "Tau_b", "Kendall tau-b")
  list(headline = sprintf("%s; median |tau-b| = %.2f", count_headline(res$P_Value, "item pairs"), median(abs(res$Tau_b))))
}, purpose = "Rank association between two ordinal items, corrected for ties",
   caveat = "78 simultaneous tests (Holm applied); associations do not show which item drives which.")

run_test("14_Goodman_Kruskal_Gamma", "Goodman-Kruskal gamma (ordinal association)", function(dir) {
  res <- rbind_list(lapply(seq_len(nrow(ord_pairs)), function(i) {
    x <- data_BOrRank[[ord_pairs[i, 1]]]; y <- data_BOrRank[[ord_pairs[i, 2]]]
    g  <- DescTools::GoodmanKruskalGamma(x, y, conf.level = 0.95)
    cd <- DescTools::ConDisPairs(table(x, y))
    ase <- (g[["upr.ci"]] - g[["lwr.ci"]]) / (2 * qnorm(0.975))
    clipped <- is.na(g[["lwr.ci"]]) || is.na(g[["upr.ci"]]) || g[["lwr.ci"]] <= -1 || g[["upr.ci"]] >= 1 || is.na(ase) || ase == 0
    z <- if (clipped) NA_real_ else g[["gamma"]] / ase
    data.frame(Var1 = ord_pairs[i, 1], Var2 = ord_pairs[i, 2], N = length(x), Gamma = g[["gamma"]], CI_Lower = g[["lwr.ci"]], CI_Upper = g[["upr.ci"]],
               Concordant = cd$C, Discordant = cd$D, Z_Approx = z, P_Value = ifelse(clipped, NA_real_, 2 * pnorm(-abs(z))), CI_Clipped_At_1 = clipped)
  }))
  res$P_Holm <- holm_safe(res$P_Value); res$Strength <- as.character(label_r(res$Gamma))
  write_table(res, "Pairwise_Results", "Goodman-Kruskal gamma for every pair of ranked items (78 pairs)",
              paste("gamma = (C - D) / (C + D); ties are ignored, so |gamma| is always >= |tau-b| and overstates association when ties are common (as with 1-5 items) - use tau-b (test 13) as the primary measure.",
                    "The p-value is an asymptotic Wald test (gamma / ASE, ASE recovered from the 95% CI); it is not defined where the CI reaches +/-1."))
  write_table(res[!is.na(res$P_Holm) & res$P_Holm < ALPHA, ], "Significant_After_Holm", "Pairs significant after Holm correction")
  register(data.frame(Dataset = DATASET_LABEL[["RANK"]], Outcome = res$Var1, Factor = res$Var2, N = res$N, Statistic_Name = "z (Wald)",
                      Statistic = res$Z_Approx, P_Value = res$P_Value, Effect_Size_Name = "Goodman-Kruskal gamma", Effect_Size = res$Gamma),
           sub_test = "Goodman-Kruskal gamma", section = "Ordinal pair")
  plot_assoc(res, "Gamma", "Goodman-Kruskal gamma")
  list(headline = sprintf("%s; median |gamma| = %.2f", count_headline(res$P_Value, "item pairs"), median(abs(res$Gamma))))
}, purpose = "Rank association between two ordinal items (ties ignored)",
   caveat = "Overstates association relative to tau-b when there are many ties; Wald p-value is approximate.")

# ==============================================================================
# STEP 8: TEST BLOCKS 15 - 21  (categorical association, stratified regression,
#         mediation / moderation, robustness, clustering, response surface)
# ==============================================================================

# ------------------------------------------------------------------------------
# 15  CHI-SQUARE TEST OF INDEPENDENCE  (+ Fisher exact test when expected counts < 5)
#     ONE test: every pair of categorical variables (incl. the derived Cohort)
# ------------------------------------------------------------------------------
run_test("15_Chi_Square_Fisher", "Chi-square test of independence (+ Fisher exact)", function(dir) {
  cf   <- cfTestClass$new(input = data_BCFA, file_sep = ",", header = TRUE)       # author's class = engine
  vars <- cf$categorical_cols
  prs  <- t(combn(vars, 2))
  rows <- list(); cells <- list(); tabs <- list()
  for (i in seq_len(nrow(prs))) {
    v1 <- prs[i, 1]; v2 <- prs[i, 2]
    cr <- cf$perform_chi_square_test(var1 = v1, var2 = v2)
    ct <- cr$contingency_table; ex <- cr$expected_frequencies
    low <- any(ex < 5); fisher_p <- NA_real_
    if (low) fisher_p <- fisher.test(ct, simulate.p.value = TRUE, B = FISHER_B)$p.value
    ch <- suppressWarnings(chisq.test(ct))
    rows[[i]] <- data.frame(Var1 = v1, Var2 = v2, N = cr$sample_size, Table = paste(dim(ct), collapse = " x "),
      Chi2 = cr$chi_square_statistic, DF = cr$degrees_of_freedom, Chi2_P = cr$p_value, Min_Expected = min(ex),
      Pct_Cells_Expected_lt5 = 100 * mean(ex < 5), Fisher_MC_P = fisher_p,
      P_Used = ifelse(low, fisher_p, cr$p_value), P_Basis = ifelse(low, "Fisher exact (Monte-Carlo)", "Chi-square"),
      Cramers_V = cr$effect_sizes$cramers_v, V_Class_Label = cr$effect_sizes$cramers_v_interpretation)
    # proper adjusted standardised residuals (the class divides the Pearson residual by sqrt(expected) a second time,
    # which is not a standardised residual, so they are recomputed here from chisq.test()$stdres)
    sr <- ch$stdres
    cells[[i]] <- data.frame(Var1 = v1, Var2 = v2, Level1 = rep(rownames(ct), ncol(ct)), Level2 = rep(colnames(ct), each = nrow(ct)),
                             Observed = as.vector(ct), Expected = as.vector(ch$expected), Std_Residual = as.vector(sr),
                             Abs_Gt_2 = abs(as.vector(sr)) > 2, Abs_Gt_3 = abs(as.vector(sr)) > 3)
    tabs[[i]] <- list(v1 = v1, v2 = v2, tab = ct, cells = cells[[i]])
  }
  res <- rbind_list(rows); res$P_Holm <- holm_safe(res$P_Used)
  write_table(res, "Pairwise_Results", "Chi-square / Fisher tests: every pair of categorical variables",
              paste("P_Used is the chi-square p-value unless any expected count < 5, in which case the Monte-Carlo Fisher exact p-value (B =", FISHER_B,
                    ") is used. Holm correction across all pairs. Cramer's V labels are the class's fixed cut-offs; Cohen's V benchmarks depend on the smaller table dimension, so treat labels as rough.",
                    "Cohort (derived from the timestamp) is included so that shifts in sample composition between 2019 and 2025 are visible."))
  write_table(rbind_list(cells), "Standardised_Residuals", "Adjusted standardised residuals of every cell",
              "|z| > 2 marks a cell that deviates from independence (about 5% of cells would exceed 2 by chance); |z| > 3 is a stricter screen.")
  write_table(rbind_list(lapply(tabs, function(t) { d <- as.data.frame(t$tab); names(d) <- c("Level1", "Level2", "Count")
    cbind(Var1 = t$v1, Var2 = t$v2, d) })), "Contingency_Tables", "All contingency tables (long format)")
  register(data.frame(Dataset = DATASET_LABEL[["BCFA"]], Outcome = res$Var1, Factor = res$Var2, N = res$N, Statistic_Name = "chi-square",
                      Statistic = res$Chi2, DF = res$DF, P_Value = res$P_Used, Effect_Size_Name = "Cramer's V", Effect_Size = res$Cramers_V,
                      Note = res$P_Basis), sub_test = "Chi-square / Fisher", section = "Categorical pair")
  vm <- rbind(data.frame(A = res$Var1, B = res$Var2, V = res$Cramers_V, P = res$P_Holm), data.frame(A = res$Var2, B = res$Var1, V = res$Cramers_V, P = res$P_Holm))
  vm$A <- factor(vm$A, levels = vars); vm$B <- factor(vm$B, levels = rev(vars))
  show(ggplot(vm, aes(A, B, fill = V)) + geom_tile(colour = "white") +
         geom_text(aes(label = sprintf("%.2f%s", V, stars(P))), size = 3.6) +
         scale_fill_gradient(low = "white", high = PALETTE[1], limits = c(0, 1)) +
         labs(title = "Association between demographic variables (Cramer's V)", subtitle = "stars: Holm-adjusted significance across all pairs", x = NULL, y = NULL) +
         theme_pub() + theme(axis.text.x = element_text(angle = 30, hjust = 1)))
  for (i in seq_along(tabs)) {
    t <- tabs[[i]]; r <- res[i, ]; cl <- t$cells
    cl$Level1 <- factor(cl$Level1, levels = ord_levels(t$v1, cl$Level1)); cl$Level2 <- factor(cl$Level2, levels = ord_levels(t$v2, cl$Level2))
    show(ggplot(cl, aes(Level2, Level1, fill = Std_Residual)) + geom_tile(colour = "white") + geom_text(aes(label = Observed), size = 3) +
           scale_fill_gradient2(low = PALETTE[2], mid = "white", high = PALETTE[1], limits = c(-4, 4), oob = scales::squish, name = "std.\nresidual") +
           labs(title = sprintf("%s x %s", t$v1, t$v2), subtitle = sprintf("chi2(%d) = %.1f, %s p %s, Cramer's V = %.2f; numbers = observed counts",
                                 r$DF, r$Chi2, ifelse(r$P_Basis == "Chi-square", "chi-square", "Fisher"), fmt_p(r$P_Used), r$Cramers_V), x = t$v2, y = t$v1) +
           theme_pub() + theme(axis.text.x = element_text(angle = 35, hjust = 1)))
  }
  list(headline = sprintf("%s; %d of %d needed Fisher's exact test (expected counts < 5)", count_headline(res$P_Used, "variable pairs"),
                          sum(res$P_Basis != "Chi-square"), nrow(res)))
}, purpose = "Are two categorical variables (demographics, cohort) associated?",
   caveat = "Most tables are sparse (Location, Occupation, Length); Fisher / Monte-Carlo p-values used there. Association between demographics matters as a possible confounder in every subgroup comparison.")

# ------------------------------------------------------------------------------
# 16  STRATIFIED REGRESSION  (Performance ~ Sensitivity + Th_AQ_Effect + Li_So_Effect
#     within every stratum of every categorical variable)
# ------------------------------------------------------------------------------
run_test("16_Stratified_Regression", "Stratified regression", function(dir) {
  cf <- cfTestClass$new(input = data_BCFA, file_sep = ",", header = TRUE)
  outc <- "Performance"; preds <- c("Sensitivity", "Th_AQ_Effect", "Li_So_Effect")
  vars <- cf$categorical_cols
  pooled <- summary(lm(reformulate(preds, outc), data = data_BCFA))
  srows <- list(); crows <- list(); hrows <- list(); skipped <- list(); r2plot <- list()
  for (v in vars) {
    sr <- cf$perform_stratified_analysis(data = cf$data, outcome = outc, predictors = preds, stratify_by_var = v)   # class = engine
    all_lv <- sort(unique(na.omit(cf$data[[v]]))); kept_lv <- sub(paste0("^", v, "_"), "", names(sr))
    if (length(setdiff(all_lv, kept_lv))) skipped[[length(skipped) + 1]] <- data.frame(Stratify_By = v, Stratum = setdiff(all_lv, kept_lv),
      N = sapply(setdiff(all_lv, kept_lv), function(l) sum(cf$data[[v]] == l, na.rm = TRUE)), Reason = "too few cases for the model (n < predictors + 5)")
    for (nm in names(sr)) {
      lvl <- sub(paste0("^", v, "_"), "", nm); mdl <- sr[[nm]]$model; sm <- summary(mdl); f <- sm$fstatistic; mf <- model.frame(mdl)
      srows[[length(srows) + 1]] <- data.frame(Stratify_By = v, Stratum = lvl, N = sr[[nm]]$n_obs, R2 = sr[[nm]]$r_squared, Adj_R2 = sm$adj.r.squared,
        F = unname(f[1]), DF1 = unname(f[2]), DF2 = unname(f[3]), P_Model = pf(f[1], f[2], f[3], lower.tail = FALSE))
      cc <- lm_ci(mdl); cc <- cc[cc$Term != "(Intercept)", ]
      sc <- sapply(cc$Term, function(t) { sy <- sd(mf[[1]]); if (is.na(sy) || sy == 0) NA_real_ else sd(mf[[t]]) / sy })
      crows[[length(crows) + 1]] <- cbind(Stratify_By = v, Stratum = lvl, N = sr[[nm]]$n_obs, cc, Std_Beta = cc$Estimate * sc,
                                          Beta_Lower = cc$CI_Lower * sc, Beta_Upper = cc$CI_Upper * sc)
    }
    if (length(kept_lv) >= 2) {                                      # is the relationship the same in all retained strata?
      d <- cf$data[cf$data[[v]] %in% kept_lv, c(outc, preds, v)]; d <- d[complete.cases(d), ]; d$g <- factor(d[[v]])
      m0 <- lm(reformulate(c(preds, "g"), outc), d); m1 <- lm(reformulate(c(paste0("(", paste(preds, collapse = " + "), ")*g")), outc), d)
      an <- anova(m0, m1)
      hrows[[length(hrows) + 1]] <- data.frame(Stratify_By = v, Strata_Compared = length(kept_lv), N = nrow(d), F = an$F[2], DF1 = an$Df[2],
        DF2 = an$Res.Df[2], P_Value = an$`Pr(>F)`[2], R2_Common_Slopes = summary(m0)$r.squared, R2_Stratum_Specific_Slopes = summary(m1)$r.squared,
        Delta_R2 = summary(m1)$r.squared - summary(m0)$r.squared)
    }
  }
  st <- rbind_list(srows); co <- rbind_list(crows); het <- rbind_list(hrows)
  write_table(st, "Stratum_Fit", "R-squared of the Performance model within every stratum",
              paste0("Pooled model (all respondents): R2 = ", round(pooled$r.squared, 4), ", adjusted R2 = ", round(pooled$adj.r.squared, 4), ". Differences in R2 between strata are NOT a significance test - see the heterogeneity table."))
  write_table(co, "Stratum_Coefficients", "Coefficients of the Performance model within every stratum (95% CI, standardised beta)")
  write_table(het, "Slope_Heterogeneity_Test", "Do the slopes differ between strata? (F-test of predictor x stratum interactions)",
              "Compares a model with stratum-specific intercepts and common slopes against a fully stratum-specific model. This is the formal test that the original R2-only comparison lacked.")
  if (length(skipped)) write_table(rbind_list(skipped), "Skipped_Strata", "Strata too small to fit the model")
  register(data.frame(Dataset = DATASET_LABEL[["BCFA"]], Outcome = outc, Factor = het$Stratify_By, N = het$N, Statistic_Name = "F (slope heterogeneity)",
                      Statistic = het$F, DF = paste(het$DF1, het$DF2, sep = ", "), P_Value = het$P_Value, Effect_Size_Name = "Delta R2", Effect_Size = het$Delta_R2),
           sub_test = "Slope heterogeneity", section = "Model")
  st$Label <- paste0(st$Stratum, " (n=", st$N, ")")
  show(ggplot(st, aes(Label, R2)) + geom_hline(yintercept = pooled$r.squared, linetype = 2, colour = PALETTE[2]) + geom_col(fill = PALETTE[1]) +
         facet_wrap(~Stratify_By, scales = "free_x") +
         labs(title = "Performance model: R-squared within each stratum", subtitle = "dashed line = pooled model", x = NULL, y = "R2") +
         theme_pub() + theme(axis.text.x = element_text(angle = 40, hjust = 1, size = 6.5)))
  for (v in vars) {
    d <- co[co$Stratify_By == v, ]; d$Stratum <- factor(d$Stratum, levels = ord_levels(v, d$Stratum))
    show(ggplot(d, aes(Std_Beta, Stratum)) + geom_vline(xintercept = 0, linetype = 2) + geom_errorbar(aes(xmin = Beta_Lower, xmax = Beta_Upper), orientation = "y", width = .2) +
           geom_point(aes(colour = P_Value < ALPHA), size = 2.4) + facet_wrap(~Term) +
           scale_colour_manual(values = c("FALSE" = PALETTE[8], "TRUE" = PALETTE[2]), name = "p < .05") +
           labs(title = paste("Standardised coefficients by", v), subtitle = sprintf("slope-heterogeneity F-test: p %s", fmt_p(het$P_Value[het$Stratify_By == v])), x = "standardised beta (95% CI)", y = NULL) +
           theme_pub())
  }
  list(headline = sprintf("%d of %d stratifying variables show significantly different slopes (%d after Holm); R2 ranges %.2f-%.2f (pooled %.2f)",
                          sum(het$P_Value < ALPHA), nrow(het), sum(holm_safe(het$P_Value) < ALPHA), min(st$R2), max(st$R2), pooled$r.squared))
}, purpose = "Does the Performance ~ Sensitivity + Th_AQ_Effect + Li_So_Effect relationship differ across demographic strata?",
   caveat = "Small strata give unstable R2; strata with too few cases are skipped and listed; cross-sectional.")

# ------------------------------------------------------------------------------
# 17  MEDIATION ANALYSIS  (lavaan with categorical X = age, and OLS bootstrap with X = Sensitivity)
# ------------------------------------------------------------------------------
get_ols_med <- function() {            # cached so that test 18 re-uses the same bootstrap run
  if (!is.null(STATE$ols_med)) return(STATE$ols_med)
  cf <- cfTestClass$new(input = data_BCFA, file_sep = ",", header = TRUE)
  set.seed(SEED + 1)                     # own seed: the bootstrap does not depend on which blocks ran before
  STATE$ols_med <- cf$perform_mediation_moderation_analysis(data = cf$data, demographic_var = "Sensitivity", outcome_var = "Performance",
                                                            mediator_var = "Th_AQ_Effect", moderator_var = "Gender", n_boot = N_BOOT, alpha = ALPHA)
  STATE$ols_med
}

run_test("17_Mediation_Analysis", "Mediation analysis (indirect effects)", function(dir) {
  cf <- cfTestClass$new(input = data_BCFA, file_sep = ",", header = TRUE)
  x_lav <- "age"; m_var <- "Th_AQ_Effect"; y_var <- "Performance"
  lv <- cf$perform_lavaan_mediation(data = cf$data, demographic_var = x_lav, outcome_var = y_var, mediator_var = m_var,
                                    reference_group = NULL, n_boot = N_BOOT)
  est <- lv$estimates; est <- est[est$op %in% c("~", ":="), ]
  est$Path_Type <- ifelse(est$op == ":=", "Indirect effect (a x b)", ifelse(est$rhs == m_var & est$lhs == y_var, "b: mediator -> outcome",
                    ifelse(est$lhs == m_var, "a: X -> mediator", "c': X -> outcome (direct)")))
  est$Significant_By_CI <- est$ci.lower > 0 | est$ci.upper < 0
  lt <- data.frame(Path_Type = est$Path_Type, Path = ifelse(est$op == ":=", est$lhs, paste(est$lhs, "~", est$rhs)), Label = est$label,
                   Estimate = est$est, SE = est$se, Z = est$z, P_Value = est$pvalue, CI_Lower = est$ci.lower, CI_Upper = est$ci.upper,
                   Std_All = est$std.all, Significant_By_CI = est$Significant_By_CI)
  write_table(lt, "Lavaan_Paths", paste0("Mediation with a categorical predictor: ", x_lav, " -> ", m_var, " -> ", y_var),
              paste("Each non-reference age group is compared with the reference (first) group. Bootstrap percentile 95% CIs (", N_BOOT, "resamples). An indirect effect is treated as significant when its CI excludes 0.",
                    "Data are cross-sectional: 'mediation' describes a statistical decomposition, not a demonstrated causal chain."))
  ols <- get_ols_med(); md <- ols$mediation
  ot <- data.frame(X = "Sensitivity", Total_Effect_c = unname(md$total_effects), Total_P = unname(md$total_ps),
                   Path_a = unname(md$a_effects), Path_a_P = unname(md$a_ps), Direct_Effect_c_prime = unname(md$direct_effects), Direct_P = unname(md$direct_ps),
                   Path_b = md$b_effect, Path_b_P = md$b_p, Indirect_ab = unname(md$indirect_effects), Indirect_CI_Lower = unname(md$indirect_cis[1, ]),
                   Indirect_CI_Upper = unname(md$indirect_cis[2, ]), Proportion_Mediated = unname(md$proportion_mediated))
  ot$Significant_By_CI <- ot$Indirect_CI_Lower > 0 | ot$Indirect_CI_Upper < 0
  write_table(ot, "OLS_Bootstrap_Mediation", paste0("OLS mediation with a continuous predictor: Sensitivity -> ", m_var, " -> ", y_var),
              "Baron-Kenny paths estimated by OLS; percentile bootstrap CI for the indirect effect. Proportion mediated is unstable when the total effect is close to 0.")
  D <- DATASET_LABEL[["BCFA"]]; ind <- lt[lt$Path_Type == "Indirect effect (a x b)", ]
  register(data.frame(Dataset = D, Outcome = y_var, Factor = paste0(x_lav, ": ", ind$Path), Statistic_Name = "z (bootstrap SE)",
                      Statistic = est$z[est$op == ":="], P_Value = ind$P_Value, Effect_Size_Name = "indirect effect", Effect_Size = ind$Estimate,
                      Sig_Raw = ind$Significant_By_CI, Note = sprintf("mediator %s; 95%% CI [%.3f, %.3f]", m_var, ind$CI_Lower, ind$CI_Upper)),
           sub_test = "Indirect effect (lavaan, categorical X)", section = "Model")
  register(data.frame(Dataset = D, Outcome = y_var, Factor = paste0("Sensitivity via ", m_var), N = nrow(data_BCFA), Statistic_Name = "a x b",
                      Statistic = ot$Indirect_ab, P_Value = NA_real_, Effect_Size_Name = "indirect effect", Effect_Size = ot$Indirect_ab,
                      Sig_Raw = ot$Significant_By_CI, Note = sprintf("95%% CI [%.3f, %.3f]; proportion mediated %.2f", ot$Indirect_CI_Lower, ot$Indirect_CI_Upper, ot$Proportion_Mediated)),
           sub_test = "Indirect effect (OLS bootstrap, continuous X)", section = "Model")
  pf_ <- lt; pf_$Label <- ifelse(pf_$Path_Type == "Indirect effect (a x b)", pf_$Path, pf_$Path)
  show(ggplot(pf_, aes(Estimate, Label)) + geom_vline(xintercept = 0, linetype = 2) + geom_errorbar(aes(xmin = CI_Lower, xmax = CI_Upper), orientation = "y", width = .2) +
         geom_point(aes(colour = Significant_By_CI), size = 2.6) + facet_grid(Path_Type ~ ., scales = "free_y", space = "free_y") +
         scale_colour_manual(values = c("FALSE" = PALETTE[8], "TRUE" = PALETTE[2]), name = "95% CI excludes 0") +
         labs(title = paste("Lavaan mediation:", x_lav, "->", m_var, "->", y_var), x = "unstandardised estimate (bootstrap 95% CI)", y = NULL) +
         theme_pub() + theme(strip.text.y = element_text(angle = 0, size = 7)))
  tryCatch({ semPlot::semPaths(lv$fit, what = "est", whatLabels = "est", layout = "tree2", edge.label.cex = .8, sizeMan = 7, nCharNodes = 0,
                               title = FALSE, mar = c(4, 4, 6, 4))
             mtext(paste("Path diagram:", x_lav, "->", m_var, "->", y_var), side = 3, line = 1, font = 2) },
           error = function(e) cat("semPaths skipped:", conditionMessage(e), "\n"))
  ols_long <- data.frame(Effect = c("Total (c)", "Direct (c')", "Indirect (a x b)"), Estimate = c(ot$Total_Effect_c, ot$Direct_Effect_c_prime, ot$Indirect_ab))
  show(ggplot(ols_long, aes(Effect, Estimate, fill = Effect)) + geom_col() + scale_fill_manual(values = PALETTE, guide = "none") +
         labs(title = "OLS mediation: Sensitivity -> Th_AQ_Effect -> Performance", subtitle = sprintf("indirect effect 95%% bootstrap CI [%.3f, %.3f]", ot$Indirect_CI_Lower, ot$Indirect_CI_Upper), x = NULL) + theme_pub())
  list(headline = sprintf("lavaan: %d of %d age-group indirect effects have a CI excluding 0; OLS (Sensitivity): indirect = %.3f, 95%% CI [%.3f, %.3f]",
                          sum(ind$Significant_By_CI), nrow(ind), ot$Indirect_ab, ot$Indirect_CI_Lower, ot$Indirect_CI_Upper))
}, purpose = "Does Th_AQ_Effect transmit the association of age (categorical) / Sensitivity (continuous) with Performance?",
   caveat = "Cross-sectional design: temporal ordering is assumed by the model, not shown by the data; theory-conditional analysis.")

# ------------------------------------------------------------------------------
# 18  MODERATION ANALYSIS  (Sensitivity x Gender on Performance)
# ------------------------------------------------------------------------------
run_test("18_Moderation_Analysis", "Moderation analysis (interaction)", function(dir) {
  ols <- get_ols_med(); mo <- ols$moderation
  d <- data_BCFA; m_full <- lm(Performance ~ Sensitivity * Gender, d); m_main <- lm(Performance ~ Sensitivity + Gender, d)
  ints <- grep(":", names(coef(m_full)), value = TRUE)          # (the class drops the name when there is a single interaction row)
  cls_b <- unname(mo$interaction_effects[1])
  cat("Consistency with the class: interaction estimate", format(cls_b), "vs refit", format(unname(coef(m_full)[ints[1]])), "\n")
  stopifnot(abs(cls_b - unname(coef(m_full)[ints[1]])) < 1e-8)
  cf <- lm_ci(m_full); an <- anova(m_main, m_full)
  write_table(cf, "Interaction_Model", "Performance ~ Sensitivity x Gender: coefficients (95% CI)",
              "The class reports no simple slopes for a categorical moderator; they are computed below from group-wise regressions.")
  slopes <- rbind_list(lapply(sort(unique(d$Gender)), function(g) { mg <- lm(Performance ~ Sensitivity, d[d$Gender == g, ]); s <- lm_ci(mg)[2, ]
    data.frame(Gender = g, N = nobs(mg), Slope = s$Estimate, SE = s$SE, t = s$t, DF = mg$df.residual, P_Value = s$P_Value, CI_Lower = s$CI_Lower, CI_Upper = s$CI_Upper,
               R2 = summary(mg)$r.squared) }))
  write_table(slopes, "Simple_Slopes", "Simple slope of Sensitivity on Performance within each gender")
  test <- data.frame(Term = ints[1], Estimate = cls_b, t = summary(m_full)$coefficients[ints[1], 3], DF = m_full$df.residual, P_Value = summary(m_full)$coefficients[ints[1], 4],
                     F_Nested = an$F[2], P_Nested = an$`Pr(>F)`[2], R2_Main_Effects = summary(m_main)$r.squared, R2_With_Interaction = summary(m_full)$r.squared,
                     Delta_R2 = summary(m_full)$r.squared - summary(m_main)$r.squared)
  write_table(test, "Moderation_Test", "Is the Sensitivity -> Performance slope different for men and women?")
  D <- DATASET_LABEL[["BCFA"]]
  register(data.frame(Dataset = D, Outcome = "Performance", Factor = "Sensitivity x Gender", N = nrow(d), Statistic_Name = "t (interaction)", Statistic = test$t,
                      DF = test$DF, P_Value = test$P_Value, Effect_Size_Name = "Delta R2", Effect_Size = test$Delta_R2),
           sub_test = "Interaction term", section = "Model")
  register(data.frame(Dataset = D, Outcome = "Performance", Factor = paste0("Sensitivity slope | Gender = ", slopes$Gender), N = slopes$N,
                      Statistic_Name = "t (slope)", Statistic = slopes$t, DF = slopes$DF, P_Value = slopes$P_Value, Effect_Size_Name = "R2", Effect_Size = slopes$R2),
           sub_test = "Simple slope", section = "Model")
  show(ggplot(d, aes(Sensitivity, Performance, colour = Gender, fill = Gender)) + geom_point(alpha = .3, size = 1) +
         geom_smooth(method = "lm", formula = y ~ x, alpha = .15) + scale_colour_manual(values = PALETTE) + scale_fill_manual(values = PALETTE) +
         labs(title = "Moderation of the Sensitivity -> Performance slope by Gender",
              subtitle = sprintf("interaction: b = %.3f, p %s, delta R2 = %.4f", test$Estimate, fmt_p(test$P_Value), test$Delta_R2)) + theme_pub())
  list(headline = sprintf("Interaction b = %.3f (t = %.2f, p %s); slopes: %s", test$Estimate, test$t, fmt_p(test$P_Value),
                          paste(sprintf("%s %.2f", slopes$Gender, slopes$Slope), collapse = ", ")))
}, purpose = "Does Gender change the strength of the Sensitivity -> Performance relationship?",
   caveat = "A single pre-specified interaction (as in the original); with small ΔR2 the test may lack power; exploratory if not theory-driven.")

# ------------------------------------------------------------------------------
# 19  SENSITIVITY / ROBUSTNESS ANALYSIS  (outliers, missing data, assumptions, subgroups)
# ------------------------------------------------------------------------------
ROBUSTNESS_MODELS <- list(list(y = "Performance", x = c("Sensitivity", "Th_AQ_Effect", "Li_So_Effect")))

run_test("19_Sensitivity_Robustness", "Sensitivity analysis and robustness testing", function(dir) {
  cf <- cfTestClass$new(input = data_BCFA, file_sep = ",", header = TRUE)
  tabs <- list(out = list(), imp = list(), coefs = list(), miss = list(), assum = list(), sub = list(), stab = list())
  for (mm in ROBUSTNESS_MODELS) {
    res <- cf$perform_sensitivity_analysis(data = cf$data, model_type = "linear", dependent_var = mm$y, independent_vars = mm$x,
                                           outlier_method = "iqr", missing_data_methods = c("listwise", "mean_imputation"), alpha = ALPHA)
    oi <- res$outlier_analysis$outlier_info
    tabs$out[[mm$y]] <- data.frame(Model = mm$y, Predictor = names(oi), N_Outliers_IQR = sapply(oi, `[[`, "n_outliers"), Pct_Outliers = sapply(oi, `[[`, "outlier_percentage"), row.names = NULL)
    im <- res$outlier_analysis$impact_on_models
    tabs$imp[[mm$y]] <- rbind_list(lapply(names(im), function(n) data.frame(Model = mm$y, Scenario = ifelse(n == "original", "Original (all cases)", paste("Outliers of", sub("_clean$", "", n), "removed")),
                                                                          R2 = im[[n]]$r_squared, Adj_R2 = im[[n]]$adj_r_squared)))
    cc <- rbind_list(lapply(names(im), function(n) { m <- im[[n]]$coefficients
      data.frame(Model = mm$y, Scenario = ifelse(n == "original", "Original (all cases)", paste("Outliers of", sub("_clean$", "", n), "removed")),
                 Term = rownames(m), Estimate = m[, 1], SE = m[, 2], t = m[, 3], P_Value = m[, 4], row.names = NULL) }))
    tabs$coefs[[mm$y]] <- cc
    stab <- rbind_list(lapply(mm$x, function(p) { z <- cc[cc$Term == p, ]
      data.frame(Model = mm$y, Predictor = p, Estimate_Original = z$Estimate[1], P_Original = z$P_Value[1], Scenarios = nrow(z),
                 Same_Direction_Everywhere = length(unique(sign(z$Estimate))) == 1, Same_Significance_Everywhere = length(unique(z$P_Value < ALPHA)) == 1,
                 Max_Abs_Change_In_Estimate = max(abs(z$Estimate - z$Estimate[1]))) }))
    stab$Conclusion_Robust <- stab$Same_Direction_Everywhere & stab$Same_Significance_Everywhere
    tabs$stab[[mm$y]] <- stab
    tabs$miss[[mm$y]] <- rbind_list(lapply(names(res$missing_data_analysis), function(n) { z <- res$missing_data_analysis[[n]]
      data.frame(Model = mm$y, Method = z$method, N = z$n_obs, R2 = z$r_squared, Adj_R2 = z$adj_r_squared) }))
    av <- res$assumption_validation
    tabs$assum[[mm$y]] <- data.frame(Model = mm$y, Assumption = c("Normality of residuals", "Constant variance (homoscedasticity)"), Test = c(av$normality$test, av$homogeneity$test),
      Statistic = c(unname(av$normality$statistic), unname(av$homogeneity$statistic)), P_Value = c(unname(av$normality$p_value), unname(av$homogeneity$p_value)))
    tabs$assum[[mm$y]]$Assumption_Holds <- tabs$assum[[mm$y]]$P_Value >= ALPHA
    tabs$sub[[mm$y]] <- rbind_list(lapply(names(res$subgroup_analysis), function(v) rbind_list(lapply(names(res$subgroup_analysis[[v]]$level_models), function(l) {
      z <- res$subgroup_analysis[[v]]$level_models[[l]]; data.frame(Model = mm$y, Variable = v, Level = l, N = z$n_obs, R2 = z$r_squared) }))))
  }
  out <- rbind_list(tabs$out); imp <- rbind_list(tabs$imp); cc <- rbind_list(tabs$coefs); miss <- rbind_list(tabs$miss)
  assum <- rbind_list(tabs$assum); sub <- rbind_list(tabs$sub); stab <- rbind_list(tabs$stab)
  write_table(out, "Outlier_Counts", "Outliers per predictor (1.5 x IQR rule)")
  write_table(imp, "Outlier_Impact_On_R2", "R-squared with and without each predictor's outliers")
  write_table(cc, "Outlier_Impact_On_Coefficients", "Regression coefficients under every outlier scenario")
  write_table(stab, "Conclusion_Stability", "Are the coefficient conclusions stable across all outlier scenarios?",
              "Robust = the sign AND the significance decision (alpha = 0.05) are the same in every scenario.")
  write_table(miss, "Missing_Data_Methods", "Listwise deletion versus mean imputation",
              "The data set has no missing values (see test 00), so both methods use identical data and give identical results - this comparison is uninformative here.")
  write_table(assum, "Assumption_Checks", "Residual assumptions of the original model",
              "Assumption_Holds = FALSE means the assumption is rejected at alpha = 0.05. Shapiro-Wilk on residuals; Breusch-Pagan for heteroscedasticity (lmtest).")
  write_table(sub, "Subgroup_Consistency", "R-squared of the same model within each demographic subgroup")
  D <- DATASET_LABEL[["BCFA"]]
  oc <- cc[cc$Scenario == "Original (all cases)" & cc$Term != "(Intercept)", ]
  register(data.frame(Dataset = D, Outcome = oc$Model, Factor = oc$Term, N = nrow(data_BCFA), Statistic_Name = "t (original model)", Statistic = oc$t,
                      DF = nrow(data_BCFA) - 4, P_Value = oc$P_Value, Effect_Size_Name = "unstandardised b", Effect_Size = oc$Estimate,
                      Note = ifelse(stab$Conclusion_Robust[match(oc$Term, stab$Predictor)], "conclusion robust to outlier removal", "conclusion CHANGES with outlier removal")),
           sub_test = "Predictor coefficient (robustness)", section = "Model")
  d <- data_BCFA; mm <- ROBUSTNESS_MODELS[[1]]
  long <- do.call(rbind, lapply(mm$x, function(p) { x <- d[[p]]; q <- quantile(x, c(.25, .75)); f <- 1.5 * diff(q)
    data.frame(Predictor = p, Value = x, Outlier = x < q[1] - f | x > q[2] + f) }))
  show(ggplot(long, aes(Predictor, Value)) + geom_boxplot(outlier.shape = NA, fill = PALETTE[6], alpha = .5) +
         geom_jitter(aes(colour = Outlier), width = .15, size = 1, alpha = .6) + scale_colour_manual(values = c("FALSE" = PALETTE[8], "TRUE" = PALETTE[2])) +
         labs(title = "Predictor distributions with IQR outliers flagged", x = NULL, y = NULL) + theme_pub())
  ce <- cc[cc$Term != "(Intercept)", ]; ce$Lo <- ce$Estimate - 1.96 * ce$SE; ce$Hi <- ce$Estimate + 1.96 * ce$SE
  show(ggplot(ce, aes(Estimate, Scenario)) + geom_vline(xintercept = 0, linetype = 2) + geom_errorbar(aes(xmin = Lo, xmax = Hi), orientation = "y", width = .2) +
         geom_point(colour = PALETTE[1], size = 2.4) + facet_wrap(~Term) +
         labs(title = paste("Coefficient stability across outlier scenarios:", mm$y), x = "estimate (approx. 95% CI)", y = NULL) + theme_pub() + theme(axis.text.y = element_text(size = 6.5)))
  fm <- lm(reformulate(mm$x, mm$y), data = d)
  op <- par(mfrow = c(2, 2), oma = c(0, 0, 2.5, 0)); plot(fm, which = c(1, 2, 3, 5), pch = 16, col = adjustcolor(PALETTE[1], .5)); mtext(paste("Residual diagnostics:", mm$y), outer = TRUE, font = 2); par(op)
  if (nrow(sub)) show(ggplot(sub, aes(paste0(Level, " (n=", N, ")"), R2)) + geom_col(fill = PALETTE[3]) + facet_wrap(~Variable, scales = "free_x") +
         labs(title = "Subgroup consistency: R-squared of the same model", x = NULL, y = "R2") + theme_pub() + theme(axis.text.x = element_text(angle = 40, hjust = 1, size = 6.5)))
  list(headline = sprintf("%d of %d predictor conclusions robust to outlier removal; residual normality %s, homoscedasticity %s", sum(stab$Conclusion_Robust), nrow(stab),
                          ifelse(assum$Assumption_Holds[1], "holds", "rejected"), ifelse(assum$Assumption_Holds[2], "holds", "rejected")))
}, purpose = "Do the regression conclusions survive outlier removal, alternative missing-data handling and subgroup splits?",
   caveat = "No missing data in this data set (missing-data comparison uninformative); analysis run for the Performance model as in the original.")

# ------------------------------------------------------------------------------
# 20  K-MEANS CLUSTER ANALYSIS + TWO-WAY ANOVA (demographic x cluster)
#     ONE clustering (same seed / same data), compared against every demographic
# ------------------------------------------------------------------------------
run_test("20_KMeans_Cluster_Analysis", "K-means cluster analysis", function(dir) {
  runs <- lapply(ALL_DEMO, function(f) { a <- analy_BCFA$clone()
    res <- a$perform_cluster_analysis(variables = FACTORS, demographic_column = f, k = NULL, k_max = 10, plot = FALSE)
    list(f = f, res = res, cluster = a$data$cluster) })
  same <- all(sapply(runs, function(r) identical(r$cluster, runs[[1]]$cluster)))
  cat("Identical cluster assignment in all", length(runs), "class calls:", same, "\n"); stopifnot(same)
  r1 <- runs[[1]]$res; cl <- runs[[1]]$cluster; km <- r1$clusters
  sc <- scale(data_BCFA[FACTORS]); sil <- cluster::silhouette(cl, dist(sc))
  wss <- data.frame(K = seq_along(r1$wss), Total_Within_SS = r1$wss, Chosen = seq_along(r1$wss) == r1$final_k)
  write_table(wss, "Elbow_WSS", sprintf("Elbow curve: detected k = %d, final k used = %d (minimum of 3 enforced)", r1$optimal_k, r1$final_k))
  cen <- data.frame(Cluster = 1:r1$final_k, N = as.integer(table(cl)), Pct = round(100 * as.integer(table(cl)) / length(cl), 1), km$centers, row.names = NULL)
  names(cen)[-(1:3)] <- paste0(FACTORS, "_z")
  write_table(cen, "Cluster_Centroids_Scaled", "Cluster sizes and centroids (standardised units)",
              sprintf("Between-cluster share of variance = %.1f%%; mean silhouette width = %.3f (>0.5 good, 0.25-0.5 weak, <0.25 no substantial structure).", 100 * km$betweenss / km$totss, mean(sil[, "sil_width"])))
  write_table(aggregate(data_BCFA[FACTORS], list(Cluster = cl), mean), "Cluster_Means_Original_Units", "Cluster means of the factor scores")
  an_rows <- list(); as_rows <- list()
  for (r in runs) {
    for (v in FACTORS) {
      an <- as.data.frame(r$res$differences[[v]][[1]]); rn <- trimws(rownames(an)); ssr <- an[rn == "Residuals", "Sum Sq"]
      term <- ifelse(rn == "Residuals", "Residuals", ifelse(grepl(":", rn, fixed = TRUE), "Demographic x Cluster (interaction)",
                     ifelse(grepl("cluster", rn, fixed = TRUE), "Cluster (main effect)", "Demographic (main effect)")))
      an_rows[[length(an_rows) + 1]] <- data.frame(Demographic = r$f, Outcome = v, Term = term, DF = an$Df, SS = an$`Sum Sq`, MS = an$`Mean Sq`, F = an$`F value`,
        P_Value = an$`Pr(>F)`, Eta2_Partial = ifelse(term == "Residuals", NA, an$`Sum Sq` / (an$`Sum Sq` + ssr)),
        Note = ifelse(term == "Cluster (main effect)", "circular: clusters were built from these variables", ifelse(term == "Residuals", "", "")))
    }
    tb <- table(Cluster = cl, Group = data_BCFA[[r$f]]); ex <- suppressWarnings(chisq.test(tb))$expected; low <- any(ex < 5)
    ch <- suppressWarnings(chisq.test(tb)); fp <- if (low) fisher.test(tb, simulate.p.value = TRUE, B = FISHER_B)$p.value else NA_real_
    cramers_denom <- sum(tb) * (min(dim(tb)) - 1)
    cramers_v_val <- if (cramers_denom > 0) sqrt(unname(ch$statistic) / cramers_denom) else NA_real_
    as_rows[[length(as_rows) + 1]] <- data.frame(Demographic = r$f, N = sum(tb), Chi2 = unname(ch$statistic), DF = unname(ch$parameter), Chi2_P = ch$p.value, Fisher_MC_P = fp,
      P_Used = ifelse(low, fp, ch$p.value), P_Basis = ifelse(low, "Fisher exact (Monte-Carlo)", "Chi-square"), Cramers_V = cramers_v_val)
  }
  an <- rbind_list(an_rows); an <- an[an$Term != "Residuals", ]; as <- rbind_list(as_rows)
  write_table(an, "TwoWay_ANOVA", "Two-way ANOVA (demographic x cluster) for every factor score",
              "Sequential (Type I) sums of squares as produced by the class, demographic entered first. The CLUSTER main effect is circular (clusters are built from these scores) and must not be interpreted as a finding; the demographic and interaction rows are the informative ones.")
  write_table(as, "Cluster_By_Demographic_Association", "Is cluster membership associated with each demographic?")
  write_table(data.frame(Cluster = cl, data_BCFA[c(FACTORS, ALL_DEMO)]), "Cluster_Assignments", "Cluster assignment of every respondent")
  D <- DATASET_LABEL[["BCFA"]]
  for (tm in c("Demographic x Cluster (interaction)", "Demographic (main effect)")) { z <- an[an$Term == tm, ]
    register(data.frame(Dataset = D, Outcome = z$Outcome, Factor = z$Demographic, N = nrow(data_BCFA), Statistic_Name = "F", Statistic = z$F, DF = z$DF, P_Value = z$P_Value,
                        Effect_Size_Name = "partial eta2", Effect_Size = z$Eta2_Partial), sub_test = paste("Two-way ANOVA:", tm)) }
  register(data.frame(Dataset = D, Outcome = "Cluster membership", Factor = as$Demographic, N = as$N, Statistic_Name = "chi-square", Statistic = as$Chi2, DF = as$DF,
                      P_Value = as$P_Used, Effect_Size_Name = "Cramer's V", Effect_Size = as$Cramers_V, Note = as$P_Basis), sub_test = "Cluster x demographic association", section = "Categorical pair")
  ed <- data.frame(K = seq_along(r1$wss), WSS = r1$wss)
  show(ggplot(ed, aes(K, WSS)) + geom_line() + geom_point() + geom_vline(xintercept = r1$final_k, linetype = 2, colour = PALETTE[2]) +
         scale_x_continuous(breaks = 1:10) +
         labs(title = "Elbow plot", subtitle = sprintf("elbow at k = %d; final k = %d", r1$optimal_k, r1$final_k), x = "number of clusters k", y = "total within-cluster sum of squares") + theme_pub())
  show(factoextra::fviz_cluster(km, data = sc, geom = "point", ellipse.type = "convex", ggtheme = theme_pub(), main = "K-means clusters (first two principal components)"))
  cp <- data.frame(Cluster = factor(rep(1:r1$final_k, times = length(FACTORS))), Variable = factor(rep(FACTORS, each = r1$final_k), levels = FACTORS),
                   z = as.vector(km$centers[, FACTORS]))
  show(ggplot(cp, aes(Variable, z, group = Cluster, colour = Cluster)) + geom_hline(yintercept = 0, linetype = 2, colour = "grey60") + geom_line(linewidth = 1) + geom_point(size = 2.5) +
         scale_colour_manual(values = PALETTE) + labs(title = "Cluster profiles (standardised centroids)", x = NULL, y = "z-score") + theme_pub())
  plot(sil, col = PALETTE[1:r1$final_k], main = sprintf("Silhouette plot (mean width %.3f)", mean(sil[, "sil_width"])), border = NA)
  for (f in ALL_DEMO) { dd <- data.frame(Cluster = factor(cl), Group = factor(data_BCFA[[f]], levels = ord_levels(f, data_BCFA[[f]]))); a_ <- as[as$Demographic == f, ]
    show(ggplot(dd, aes(Cluster, fill = Group)) + geom_bar(position = "fill") + scale_fill_manual(values = rep(PALETTE, 3)) + scale_y_continuous(labels = scales::percent) +
           labs(title = paste("Cluster composition by", f), subtitle = sprintf("association: chi2(%d) = %.1f, %s p %s, Cramer's V = %.2f", a_$DF, a_$Chi2, ifelse(a_$P_Basis == "Chi-square", "chi-square", "Fisher"), fmt_p(a_$P_Used), a_$Cramers_V),
                x = "cluster", y = "share of cluster") + theme_pub()) }
  inter <- an[an$Term == "Demographic x Cluster (interaction)", ]
  list(headline = sprintf("k = %d clusters (elbow %d), mean silhouette %.2f; %d of %d demographic x cluster interactions significant; %d of %d demographics associated with cluster membership",
                          r1$final_k, r1$optimal_k, mean(sil[, "sil_width"]), sum(inter$P_Value < ALPHA, na.rm = TRUE), sum(!is.na(inter$P_Value)), sum(as$P_Used < ALPHA), nrow(as)))
}, purpose = "Find groups of respondents with similar IEQ profiles and test whether demographics differ across them",
   caveat = "Clusters are exploratory (structure is weak if silhouette < 0.5); the ANOVA cluster effect is circular; demographic terms are Type I (order-dependent) in unbalanced data.")

# ------------------------------------------------------------------------------
# 21  RESPONSE SURFACE METHODOLOGY  (first-/second-order models, canonical analysis)
# ------------------------------------------------------------------------------
RSM_SPECS <- list(
  list(id = "RSM1", response = "Performance",  vars = c("Sensitivity", "Th_AQ_Effect"),                  type = "first_order"),
  list(id = "RSM2", response = "Performance",  vars = c("Sensitivity", "Th_AQ_Effect"),                  type = "second_order"),
  list(id = "RSM3", response = "Performance",  vars = c("Sensitivity", "Th_AQ_Effect", "Li_So_Effect"),  type = "second_order"),
  list(id = "RSM4", response = "Sensitivity",  vars = c("Th_AQ_Effect", "Li_So_Effect"),                 type = "second_order"))
RSM_SUBGROUP_VARS <- c("Gender", "Cohort", "Location.of.Leaving", "Occupation")

run_test("21_Response_Surface_Methodology", "Response surface methodology", function(dir) {
  fit_rsm <- function(s, dat) {
    a <- analy_BCFA$clone(); a$data <- dat
    f <- as.formula(paste(s$response, "~", ifelse(s$type == "first_order", "FO(", "SO("), paste(s$vars, collapse = ", "), ")"))
    a$perform_response_surface_analysis_two(formula = f, data = dat, model_type = s$type, plot = FALSE, coded = TRUE, steepest_ascent = TRUE, canonical = TRUE, contour = FALSE)
  }
  summarise_rsm <- function(s, dat, res, subset) {
    m <- res$model; sm <- summary(m); f <- sm$fstatistic; row <- data.frame(Model_ID = s$id, Subset = subset, Response = s$response, Model_Type = s$type,
      Predictors = paste(s$vars, collapse = " + "), N = nobs(m), R2 = sm$r.squared, Adj_R2 = sm$adj.r.squared, F = unname(f[1]), DF1 = unname(f[2]), DF2 = unname(f[3]),
      P_Model = pf(f[1], f[2], f[3], lower.tail = FALSE), Eigenvalues = NA_character_, Surface_Type = NA_character_, Stationary_Point = NA_character_,
      Stationary_Point_In_Data_Range = NA, Curvature_F = NA_real_, Curvature_DF = NA_character_, Curvature_P = NA_real_)
    if (s$type == "second_order" && !is.null(res$canonical_analysis) && !is.null(res$canonical_analysis$eigen)) {
      ev <- res$canonical_analysis$eigen$values; xs <- res$canonical_analysis$xs
      rng <- sapply(s$vars, function(v) range(dat[[v]], na.rm = TRUE))
      if (!is.null(ev) && !any(is.na(ev))) {
        row$Eigenvalues <- paste(signif(ev, 3), collapse = ", ")
        row$Surface_Type <- if (all(ev < 0)) "maximum" else if (all(ev > 0)) "minimum" else "saddle point"
      }
      if (!is.null(xs) && !any(is.na(xs))) {
        row$Stationary_Point <- paste(sprintf("%s = %.2f", names(xs), xs), collapse = "; ")
        row$Stationary_Point_In_Data_Range <- all(xs >= rng[1, ] & xs <= rng[2, ])
      }
      fo <- rsm::rsm(as.formula(paste(s$response, "~ FO(", paste(s$vars, collapse = ", "), ")")), data = dat)
      an <- anova(fo, m); row$Curvature_F <- an$F[2]; row$Curvature_DF <- paste(an$Df[2], an$Res.Df[2], sep = ", "); row$Curvature_P <- an$`Pr(>F)`[2]
    }
    row
  }
  fits <- list(); rows <- list(); coefs <- list()
  for (s in RSM_SPECS) {
    res <- fit_rsm(s, data_BCFA); fits[[s$id]] <- list(s = s, res = res)
    rows[[length(rows) + 1]] <- summarise_rsm(s, data_BCFA, res, "All respondents")
    cm <- summary(res$model)$coefficients
    coefs[[length(coefs) + 1]] <- data.frame(Model_ID = s$id, Subset = "All respondents", Term = rownames(cm), Estimate = cm[, 1], SE = cm[, 2], t = cm[, 3], P_Value = cm[, 4], row.names = NULL)
  }
  steep <- fits$RSM1$res$steepest_ascent
  if (!is.null(steep)) write_table(steep, "RSM1_Steepest_Ascent", "Path of steepest ascent from the centre of the design (first-order model RSM1)",
                                   "Distance is in the units of the (uncoded) predictors. Following the path beyond the observed range is extrapolation.")
  # the same second-order models within demographic subgroups (only groups large enough to estimate 6 - 10 parameters)
  sub_specs <- Filter(function(s) s$type == "second_order" && length(s$vars) == 2, RSM_SPECS)
  skipped <- list()
  for (f in RSM_SUBGROUP_VARS) for (g in sort(unique(data_BCFA[[f]]))) {
    dat <- data_BCFA[data_BCFA[[f]] == g, ]
    if (nrow(dat) < MIN_N_RSM_GROUP) { skipped[[length(skipped) + 1]] <- data.frame(Variable = f, Group = g, N = nrow(dat)); next }
    for (s in sub_specs) {
      s2 <- s; s2$id <- paste0(s$id, "-", f, "=", g)
      res <- fit_rsm(s2, dat); rows[[length(rows) + 1]] <- summarise_rsm(s2, dat, res, paste0(f, " = ", g))
      cm <- summary(res$model)$coefficients
      coefs[[length(coefs) + 1]] <- data.frame(Model_ID = s2$id, Subset = paste0(f, " = ", g), Term = rownames(cm), Estimate = cm[, 1], SE = cm[, 2], t = cm[, 3], P_Value = cm[, 4], row.names = NULL)
    }
  }
  rs <- rbind_list(rows); co <- rbind_list(coefs)
  write_table(rs, "Model_Summary", "Response surface models: fit, curvature test and canonical analysis",
              paste("Curvature_P = F-test of the second-order terms (interaction + quadratic) against the first-order model. Surface_Type comes from the signs of the canonical eigenvalues.",
                    "Stationary_Point_In_Data_Range = FALSE means the 'optimum' lies outside the observed factor scores and is an extrapolation that should not be interpreted.",
                    "The lack-of-fit test printed by the rsm package is not reported: replicated score patterns have zero pure error, which makes it degenerate (F ~ 1e29)."))
  write_table(co, "Coefficients", "Response surface models: coefficients")
  if (length(skipped)) write_table(rbind_list(skipped), "Skipped_Subgroups", paste("Subgroups with fewer than", MIN_N_RSM_GROUP, "respondents (second-order model not estimated)"),
                                   "The original script analysed the first three groups of each variable regardless of size (some with n = 7 - 16 for a model with 6 parameters).")
  D <- DATASET_LABEL[["BCFA"]]
  register(data.frame(Dataset = D, Outcome = rs$Response, Factor = paste0(rs$Model_ID, ": ", rs$Predictors, " [", rs$Subset, "]"), N = rs$N, Statistic_Name = "F (model)",
                      Statistic = rs$F, DF = paste(rs$DF1, rs$DF2, sep = ", "), P_Value = rs$P_Model, Effect_Size_Name = "R2", Effect_Size = rs$R2,
                      Note = ifelse(is.na(rs$Surface_Type), NA, paste0(rs$Surface_Type, ifelse(rs$Stationary_Point_In_Data_Range, "", " - stationary point outside data range")))),
           sub_test = "Model F-test", section = "Model")
  cu <- rs[!is.na(rs$Curvature_P), ]
  register(data.frame(Dataset = D, Outcome = cu$Response, Factor = paste0(cu$Model_ID, ": ", cu$Predictors, " [", cu$Subset, "]"), N = cu$N, Statistic_Name = "F (curvature)",
                      Statistic = cu$Curvature_F, DF = cu$Curvature_DF, P_Value = cu$Curvature_P, Effect_Size_Name = "R2 (second order)", Effect_Size = cu$R2),
           sub_test = "Curvature (second- vs first-order)", section = "Model")
  for (id in names(fits)) { z <- fits[[id]]; m <- z$res$model; vs <- z$s$vars
    tryCatch({
      if (length(vs) == 2) { par(mfrow = c(1, 2), oma = c(0, 0, 2.5, 0))
        contour(m, as.formula(paste("~", paste(vs, collapse = " + "))), image = TRUE, main = "contour")
        persp(m, as.formula(paste("~", paste(vs, collapse = " + "))), col = "lightblue", contours = list(z = "bottom", col = "colors"), zlab = z$s$response, main = "surface")
        mtext(sprintf("%s: %s ~ %s (%s)", id, z$s$response, paste(vs, collapse = " + "), z$s$type), outer = TRUE, font = 2)
      } else { par(mfrow = c(1, 3), oma = c(0, 0, 2.5, 0))
        contour(m, as.formula(paste("~", paste(vs, collapse = " + "))), image = TRUE)
        mtext(sprintf("%s: %s ~ %s (%s)", id, z$s$response, paste(vs, collapse = " + "), z$s$type), outer = TRUE, font = 2) }
    }, error = function(e) cat("Surface plot skipped for", id, ":", conditionMessage(e), "\n"))
    par(mfrow = c(1, 1), oma = c(0, 0, 0, 0)) }
  show(ggplot(rs, aes(R2, reorder(paste0(Model_ID, " [", Subset, "]"), R2), fill = Model_Type)) + geom_col() + scale_fill_manual(values = PALETTE) +
         labs(title = "R-squared of every response-surface model", x = "R2", y = NULL, fill = NULL) + theme_pub() + theme(axis.text.y = element_text(size = 6), legend.position = "bottom"))
  so <- rs[rs$Model_Type == "second_order", ]
  list(headline = sprintf("%d models; curvature supported (p < .05) in %d of %d second-order models; %d of %d stationary points lie outside the observed data range",
                          nrow(rs), sum(cu$Curvature_P < ALPHA), nrow(cu), sum(!so$Stationary_Point_In_Data_Range), nrow(so)))
}, purpose = "Is there curvature / interaction in how two or three factor scores jointly relate to a response, and where is the stationary point?",
   caveat = "Observational data, not a designed experiment: stationary points are usually far outside the data (extrapolation); only the curvature test and R2 are safe to interpret.")

# ==============================================================================
# STEP 9: CROSS-TEST SUMMARY AND COMPARISON  (folder 90)
#   * Summary_By_Test          one row per TEST (Kruskal-Wallis = one row)
#   * Comparative tables       the SAME outcome x factor question answered by several tests
#   * Test_Agreement           how often two tests reach the same decision
#   * Class_Consistency_Check  author's class methods vs the base-R computations used here
# ==============================================================================
TEST_TRAITS <- data.frame(
  Prefix = c("00", "01", "02", "03", "04", "05", "06", "07", "08", "09", "10", "11", "12", "13", "14", "15", "16", "17", "18", "19", "20", "21"),
  Approach = c("Descriptive", "Assumption check", "Assumption check", "Non-parametric", "Parametric", "Parametric", "Non-parametric", "Non-parametric",
               "Parametric", "Non-parametric", "Parametric model", "Parametric model", "Parametric model", "Non-parametric", "Non-parametric", "Non-parametric",
               "Parametric model", "Parametric model (bootstrap)", "Parametric model", "Robustness check", "Exploratory", "Parametric model"),
  Data_Type = c("All", "Continuous", "Continuous", "Continuous", "Continuous", "Continuous", "Continuous + ordinal", "Continuous + ordinal", "Continuous",
                "Continuous", "Continuous (+ categorical predictors)", "Binary (median split of continuous)", "Ordinal", "Ordinal", "Ordinal", "Categorical",
                "Continuous", "Continuous + categorical", "Continuous + categorical", "Continuous", "Continuous", "Continuous"),
  Question = c("Describe samples", "Equal variances?", "Normal distribution?", "Same distribution in all groups?", "Mean differs between 2 groups?",
               "Mean differs from a reference?", "Location differs between 2 groups?", "Distribution differs between 2 groups?", "Linear association?",
               "Location differs between k groups?", "Variance explained / prediction", "Odds of an above-median score", "Odds of a higher ordinal category",
               "Rank association (ties-corrected)", "Rank association (ties ignored)", "Categorical variables associated?", "Do slopes differ between strata?",
               "Indirect (mediated) effect?", "Does a moderator change the slope?", "Are conclusions stable?", "Groups of similar respondents?",
               "Curvature / joint effect of two-three predictors"),
  stringsAsFactors = FALSE)

CMP_GROUPDIFF <- c("Welch t-test", "Mann-Whitney U", "Kolmogorov-Smirnov", "AD k-sample", "Kruskal-Wallis", "One-way ANOVA (Type II)")
CMP_ALL       <- c(CMP_GROUPDIFF, "Levene (variance)")

agreement_label <- function(sig, n) ifelse(n == 0, "no test applicable", ifelse(n == 1, "single test only",
                   ifelse(sig == n, "all agree: significant", ifelse(sig == 0, "all agree: not significant", sprintf("MIXED (%d of %d significant)", sig, n)))))

run_test("90_Summary_and_Comparison", "Summary by test and comparison between tests", function(dir) {
  reg  <- rbind_list(STATE$registry); runs <- rbind_list(STATE$runs)
  runs <- runs[runs$Test_ID != "90_Summary_and_Comparison", ]

  # ---- 0. does the author's class give the same numbers as the base-R code used above? -----------------------------
  a <- analy_BCFA$clone(); chk <- list()
  add_chk <- function(name, cls_p, my_p, cls_s, my_s) chk[[length(chk) + 1]] <<- data.frame(Check = name, Class_Statistic = cls_s, Pipeline_Statistic = my_s,
                Class_P = cls_p, Pipeline_P = my_p, Abs_Diff_P = abs(cls_p - my_p), Match = abs(cls_p - my_p) < 1e-8 & abs(cls_s - my_s) < 1e-6)
  tg  <- two_groups(data_BCFA, "Sensitivity", "Gender")
  tt  <- a$perform_t_test("Sensitivity", "Gender", "independent"); b <- t.test(tg$y1, tg$y2, var.equal = TRUE)
  add_chk("Independent t-test (Student): Sensitivity ~ Gender", tt$p_value, b$p.value, unname(tt$t_statistic), unname(b$statistic))
  mw  <- a$perform_mann_whitney_ks("Sensitivity", "Gender", "mann_whitney"); b <- wilcox.test(tg$y1, tg$y2)
  add_chk("Mann-Whitney U: Sensitivity ~ Gender", mw$p_value, b$p.value, unname(mw$statistic), unname(b$statistic))
  ks  <- a$perform_mann_whitney_ks("Sensitivity", "Gender", "ks"); b <- ks.test(tg$y1, tg$y2)
  add_chk("Kolmogorov-Smirnov: Sensitivity ~ Gender", ks$p_value, b$p.value, unname(ks$statistic), unname(b$statistic))
  lv  <- a$perform_levene_anderson("Sensitivity", "Gender", "levene"); b <- car::leveneTest(tg$y ~ factor(tg$g), center = median)
  add_chk("Levene: Sensitivity ~ Gender", lv$p_value, b$`Pr(>F)`[1], lv$statistic, b$`F value`[1])
  ad  <- a$perform_levene_anderson("Sensitivity", "Gender", "anderson_darling_k"); b <- kSamples::ad.test(tg$y1, tg$y2)$ad
  add_chk("Anderson-Darling k-sample: Sensitivity ~ Gender", ad$p_value, b[1, 3], unname(ad$statistic), b[1, 1])
  kw  <- a$perform_kruskal_wallis("Performance", "Occupation"); b <- kruskal.test(data_BCFA$Performance ~ factor(data_BCFA$Occupation))
  add_chk("Kruskal-Wallis: Performance ~ Occupation", kw$p_value, b$p.value, unname(kw$h_statistic), unname(b$statistic))
  hp  <- perform_kw_then_pairwise_mw(a, "Performance", "Occupation", plot = FALSE); pr1 <- hp$pairs[[1]]
  lvp <- sort(pr1)   # the helper prints the pair in data order, but wilcox.test(formula) returns U of the ALPHABETICALLY first group
  bp  <- wilcox.test(data_BCFA$Performance[data_BCFA$Occupation == lvp[1]], data_BCFA$Performance[data_BCFA$Occupation == lvp[2]])
  add_chk(paste0("Pairwise Mann-Whitney (helper): ", pr1[1], " vs ", pr1[2], " - U refers to '", lvp[1], "'"), hp$pairwise[[1]]$p_value, bp$p.value, unname(hp$pairwise[[1]]$statistic), unname(bp$statistic))
  chk <- rbind_list(chk)
  write_table(chk, "Class_Consistency_Check", "Author's class methods versus the base-R computations used in this pipeline",
              paste("Every row must read Match = TRUE: the two implementations return the same statistic and p-value, so results here are directly comparable with results produced earlier by the classes.",
                    "Note on perform_kw_then_pairwise_mw(): it prints a pair as 'A vs B' in data order, but the U statistic it prints belongs to the alphabetically first group (here Active-work), i.e. it can be the complement n1*n2 - U of what the label suggests; this pipeline always reports U for the explicitly named Group1."))
  stopifnot(all(chk$Match))

  # ---- 1. run status ------------------------------------------------------------------------------------------------
  write_table(runs[, c("Test_ID", "Test", "Status", "Error", "Seconds", "Result_Rows", "Tables", "Figure_Pages", "Warnings")], "Run_Status", "Run status of every test block")

  # ---- 2. SUMMARY BY TEST: one row per test ------------------------------------------------------------------------
  main_reg <- reg[reg$Section != "Pairwise", ]
  ST <- rbind_list(lapply(seq_len(nrow(runs)), function(i) {
    id <- runs$Test_ID[i]; z <- main_reg[main_reg$Test_ID == id, ]
    s <- if (nrow(z)) summarise_registry(z, "Test_ID")[1, ] else NULL
    tr <- TEST_TRAITS[TEST_TRAITS$Prefix == substr(id, 1, 2), ]
    data.frame(Test_ID = id, Test = runs$Test[i], Approach = tr$Approach, Data_Type = tr$Data_Type, Question = tr$Question,
               N_Results = if (is.null(s)) NA_integer_ else s$N_Results, N_Significant_Raw = if (is.null(s)) NA_integer_ else s$N_Sig_Raw,
               N_Significant_Holm = if (is.null(s)) NA_integer_ else s$N_Sig_Holm, Pct_Significant_Raw = if (is.null(s)) NA_real_ else s$Pct_Sig_Raw,
               Pct_Significant_Holm = if (is.null(s)) NA_real_ else s$Pct_Sig_Holm, Smallest_P = if (is.null(s)) NA_real_ else s$Min_P,
               Effect_Size = if (is.null(s)) NA_character_ else s$Effect_Size_Name, Median_Abs_Effect = if (is.null(s)) NA_real_ else s$Median_Abs_Effect,
               Key_Finding = runs$Headline[i], Main_Caveat = runs$Caveat[i], Status = runs$Status[i], stringsAsFactors = FALSE) }))
  write_table(ST, "Summary_By_Test", "Summary table: one row per statistical test",
              paste0("A test is a method (e.g. Kruskal-Wallis), not a variable: all outcome x factor combinations analysed with that method are counted inside its row. ",
                     "Significance at alpha = ", ALPHA, "; 'Holm' = after Holm correction within the test's family of results (post-hoc pairwise rows are reported inside each test folder, not counted here). ",
                     "Effect sizes are on different scales for different tests, so compare Pct_Significant, not Median_Abs_Effect, across rows."))

  # ---- 3. COMPARATIVE TABLES: same question answered by different tests --------------------------------------------------
  A <- reg[reg$Section == "Outcome x Factor" & !is.na(reg$Comp_Col) & reg$Comp_Col %in% CMP_ALL, ]
  A$Key <- paste(A$Dataset, A$Outcome, A$Factor, sep = "||")
  keys <- unique(A[, c("Dataset", "Outcome", "Factor", "Key")])
  keys$o1 <- match(keys$Dataset, DATASET_LABEL); keys$o2 <- ifelse(keys$Dataset == DATASET_LABEL[["BCFA"]], match(keys$Outcome, FACTORS), match(keys$Outcome, RANKED_ITEMS))
  keys$o3 <- match(keys$Factor, ALL_DEMO); keys <- keys[order(keys$o1, keys$o3, keys$o2), ]
  pick <- function(col, what) { z <- A[A$Comp_Col == col, ]; z[[what]][match(keys$Key, z$Key)] }
  P  <- data.frame(keys[, c("Dataset", "Outcome", "Factor")], stringsAsFactors = FALSE)
  SR <- SH <- P
  for (cn in CMP_ALL) { P[[cn]] <- pick(cn, "P_Value"); SR[[cn]] <- pick(cn, "Sig_Raw"); SH[[cn]] <- pick(cn, "Sig_Holm") }
  gd <- CMP_GROUPDIFF
  napp <- rowSums(!is.na(as.matrix(SR[gd]))); nraw <- rowSums(as.matrix(SR[gd]) == TRUE, na.rm = TRUE); nholm <- rowSums(as.matrix(SH[gd]) == TRUE, na.rm = TRUE)
  P$N_GroupDiff_Tests <- napp; P$N_Sig_Raw <- nraw; P$N_Sig_Holm <- nholm
  P$Agreement_Raw <- agreement_label(nraw, napp); P$Agreement_Holm <- agreement_label(nholm, napp)
  P$Smallest_P <- suppressWarnings(apply(P[gd], 1, function(r) if (all(is.na(r))) NA_real_ else min(r, na.rm = TRUE)))
  P$Largest_P  <- suppressWarnings(apply(P[gd], 1, function(r) if (all(is.na(r))) NA_real_ else max(r, na.rm = TRUE)))
  write_table(P, "Comparative_P_Values", "Comparative table: p-values of every test that addresses the same outcome x factor question",
              paste("Blank = the test does not apply to that combination (e.g. t-test needs 2 groups; the ANOVA rows exist only where the regression models included the factor). p-values are UNADJUSTED here;",
                    "N_Sig_Holm counts tests significant after Holm correction within each test's own family (families differ in size, which affects Holm thresholds). Agreement is judged over the group-difference tests (Welch t, Mann-Whitney, Kolmogorov-Smirnov, AD k-sample, Kruskal-Wallis, ANOVA);",
                    "Levene answers a different question (equal spread) and is shown but not counted."))
  DEC <- data.frame(keys[, c("Dataset", "Outcome", "Factor")], stringsAsFactors = FALSE)
  for (cn in CMP_ALL) DEC[[cn]] <- ifelse(is.na(SR[[cn]]), "", ifelse(SH[[cn]] %in% TRUE, "S (Holm)", ifelse(SR[[cn]] %in% TRUE, "S (raw only)", "ns")))
  DEC$Agreement_Raw <- P$Agreement_Raw; DEC$Agreement_Holm <- P$Agreement_Holm
  write_table(DEC, "Comparative_Decisions", "Comparative table: significance decisions of the different tests side by side",
              "S (Holm) = significant after Holm correction; S (raw only) = significant only before correction; ns = not significant; blank = not applicable.")
  # which combinations depend on the test chosen?
  P$Disagreement_Type <- ifelse(grepl("MIXED", P$Agreement_Raw), "Tests disagree on the unadjusted p-value",
                         ifelse(grepl("MIXED", P$Agreement_Holm), "Agree before correction; differ after Holm (family-size effect)", "none"))
  disc <- P[P$Disagreement_Type != "none", c("Dataset", "Outcome", "Factor", gd, "Agreement_Raw", "Agreement_Holm", "Disagreement_Type")]
  disc <- disc[order(disc$Disagreement_Type != "Tests disagree on the unadjusted p-value"), ]
  write_table(disc, "Comparative_Disagreements", "Outcome x factor combinations on which the tests do not reach the same decision",
              paste("Type 1 (top): tests disagree on the unadjusted p-value - the conclusion depends on the test chosen, so report both or justify the choice by the assumption checks (tests 01-02).",
                    "Type 2: all tests agree before correction, but Holm is applied within each test's OWN family (8 t-tests, 21 K-S tests, 28 Anderson-Darling tests ...), so families of different size cross the threshold differently; this is an artefact of family size, not a real disagreement about the data."))

  # numeric pairs: Pearson vs simple regression slope
  B <- reg[reg$Section == "Numeric pair" & !is.na(reg$Comp_Col), ]
  B$Pair <- vapply(seq_len(nrow(B)), function(i) paste(sort(c(B$Outcome[i], B$Factor[i])), collapse = " ~ "), "")
  pairs_u <- unique(B$Pair)
  NP <- rbind_list(lapply(pairs_u, function(pr) { p1 <- B[B$Pair == pr & B$Comp_Col == "Pearson r", ][1, ]; p2 <- B[B$Pair == pr & B$Comp_Col == "Simple regression slope", ]
    data.frame(Pair = pr, Pearson_r = p1$Effect_Size, Pearson_P = p1$P_Value, Pearson_P_Holm = p1$P_Adj_Holm,
               Regression_R2_Direction1 = p2$Effect_Size[1], Regression_P_Direction1 = p2$P_Value[1], Regression_R2_Direction2 = if (nrow(p2) > 1) p2$Effect_Size[2] else NA_real_,
               Regression_P_Direction2 = if (nrow(p2) > 1) p2$P_Value[2] else NA_real_, P_Identical = if (nrow(p2)) isTRUE(all.equal(p1$P_Value, p2$P_Value[1], tolerance = 1e-8)) else NA,
               stringsAsFactors = FALSE) }))
  write_table(NP, "Comparative_Numeric_Pairs", "Comparative table: Pearson correlation versus simple regression for every pair of factor scores",
              "For a single predictor the slope test and the correlation test are the same test, so identical p-values (P_Identical = TRUE) confirm internal consistency; R2 = r^2.")

  # ordinal pairs: Kendall tau-b versus Goodman-Kruskal gamma
  K <- reg[reg$Sub_Test == "Kendall tau-b", ]; G <- reg[reg$Sub_Test == "Goodman-Kruskal gamma", ]
  if (nrow(K) && nrow(G)) {
    kk <- paste(K$Outcome, K$Factor); gk <- paste(G$Outcome, G$Factor); m <- match(kk, gk)
    OP <- data.frame(Item1 = K$Outcome, Item2 = K$Factor, Tau_b = K$Effect_Size, Tau_b_P_Holm = K$P_Adj_Holm, Gamma = G$Effect_Size[m], Gamma_P_Holm = G$P_Adj_Holm[m],
                     Gamma_Minus_Tau_Abs = abs(G$Effect_Size[m]) - abs(K$Effect_Size))
    OP$Both_Significant_Holm <- OP$Tau_b_P_Holm < ALPHA & OP$Gamma_P_Holm < ALPHA
    OP$Decision_Differs <- (OP$Tau_b_P_Holm < ALPHA) != (OP$Gamma_P_Holm < ALPHA)
    write_table(OP, "Comparative_Ordinal_Pairs", "Comparative table: Kendall's tau-b versus Goodman-Kruskal gamma for every pair of ranked items",
                "|gamma| >= |tau-b| always, because gamma ignores ties; the gap (Gamma_Minus_Tau_Abs) shows how much association gamma adds through the tie handling alone.")
  }

  # ---- 4. how often do two tests reach the same decision? ------------------------------------------------------------
  ag <- rbind_list(lapply(seq_along(gd), function(i) rbind_list(lapply(seq_along(gd), function(j) {
    if (j <= i) return(NULL)
    ok <- !is.na(SR[[gd[i]]]) & !is.na(SR[[gd[j]]]); n <- sum(ok); if (n == 0) return(NULL)
    x <- SR[[gd[i]]][ok]; y <- SR[[gd[j]]][ok]; xh <- SH[[gd[i]]][ok]; yh <- SH[[gd[j]]][ok]
    po <- mean(x == y); pe <- mean(x) * mean(y) + (1 - mean(x)) * (1 - mean(y))
    data.frame(Test_A = gd[i], Test_B = gd[j], N_Shared_Comparisons = n, Pct_Same_Decision_Raw = round(100 * po, 1),
               Pct_Same_Decision_Holm = round(100 * mean(xh == yh), 1), Cohen_Kappa_Raw = ifelse(pe == 1, NA, round((po - pe) / (1 - pe), 3)),
               A_Sig_B_Not = sum(x & !y), B_Sig_A_Not = sum(!x & y)) }))))
  write_table(ag, "Test_Agreement", "Agreement between tests: share of shared outcome x factor comparisons with the same significance decision",
              "Only comparisons to which both tests apply are used. Cohen's kappa corrects the agreement for chance (NA when a test is always / never significant). A_Sig_B_Not counts comparisons significant for A but not for B.")

  # ---- 5. figures ------------------------------------------------------------------------------------------------------
  pt <- ST[!is.na(ST$Pct_Significant_Raw), ]
  pl <- rbind(data.frame(Test = paste(pt$Test_ID, "-", pt$Test), Type = "Unadjusted", Pct = pt$Pct_Significant_Raw),
              data.frame(Test = paste(pt$Test_ID, "-", pt$Test), Type = "After Holm", Pct = pt$Pct_Significant_Holm))
  pl$Test <- factor(pl$Test, levels = rev(unique(pl$Test)))
  show(ggplot(pl, aes(Pct, Test, fill = Type)) + geom_col(position = position_dodge(width = .8), width = .75) + scale_fill_manual(values = c("Unadjusted" = PALETTE[6], "After Holm" = PALETTE[1])) +
         labs(title = "Share of significant results per test", subtitle = paste("alpha =", ALPHA, "; each test = all its outcome x factor combinations"), x = "% of results significant", y = NULL, fill = NULL) +
         theme_pub() + theme(legend.position = "bottom", axis.text.y = element_text(size = 7)))
  dl <- reshape(DEC[c("Dataset", "Outcome", "Factor", CMP_ALL)], direction = "long", varying = CMP_ALL, v.names = "Decision", timevar = "Test", times = CMP_ALL, idvar = c("Dataset", "Outcome", "Factor"))
  dl$Row <- paste(dl$Outcome, "|", dl$Factor); dl$Row <- factor(dl$Row, levels = rev(unique(dl$Row))); dl$Test <- factor(dl$Test, levels = CMP_ALL)
  dl$Decision[dl$Decision == ""] <- "n/a"; dl$Decision <- factor(dl$Decision, levels = c("S (Holm)", "S (raw only)", "ns", "n/a"))
  dl_c <- dl[dl$Dataset == DATASET_LABEL[["BCFA"]], ]
  show(ggplot(dl_c, aes(Test, Row, fill = Decision)) + geom_tile(colour = "white") +
         scale_fill_manual(values = c("S (Holm)" = PALETTE[2], "S (raw only)" = PALETTE[5], "ns" = "grey85", "n/a" = "white"), drop = FALSE) +
         labs(title = "Do the tests agree? Factor scores: outcome x factor by test", subtitle = "orange = significant after Holm, yellow = significant before correction only", x = NULL, y = NULL, fill = NULL) +
         theme_pub() + theme(axis.text.x = element_text(angle = 35, hjust = 1), axis.text.y = element_text(size = 6), legend.position = "bottom"))
  if (nrow(ag)) {
    ag2 <- rbind(ag[, c("Test_A", "Test_B", "Pct_Same_Decision_Raw")], setNames(ag[, c("Test_B", "Test_A", "Pct_Same_Decision_Raw")], c("Test_A", "Test_B", "Pct_Same_Decision_Raw")))
    ag2$Test_A <- factor(ag2$Test_A, levels = gd); ag2$Test_B <- factor(ag2$Test_B, levels = rev(gd))
    show(ggplot(ag2, aes(Test_A, Test_B, fill = Pct_Same_Decision_Raw)) + geom_tile(colour = "white") + geom_text(aes(label = sprintf("%.0f%%", Pct_Same_Decision_Raw))) +
           scale_fill_gradient(low = "white", high = PALETTE[3], limits = c(0, 100), name = "% same\ndecision") +
           labs(title = "Agreement between tests (same significance decision)", x = NULL, y = NULL) + theme_pub() + theme(axis.text.x = element_text(angle = 30, hjust = 1)))
  }
  list(headline = sprintf("%d tests run (%d failed); %d outcome x factor questions compared across tests, %d with disagreeing tests",
                          nrow(runs), sum(runs$Status != "OK"), nrow(P), nrow(disc)))
}, purpose = "Cross-test summary and comparison", caveat = "Comparisons count decisions at alpha = 0.05; tests answer slightly different questions (see Question column).")

# ==============================================================================
# STEP 10: index, file manifest and one combined PDF of all figures
# ==============================================================================
if (length(STATE$runs)) {
  runs <- rbind_list(STATE$runs)
  STATE$cur <- list(id = "INDEX", name = "Index", dir = OUT_DIR)
  write_table(rbind_list(STATE$files), "File_Manifest", "Every table written by this run", dir = OUT_DIR)
  if (length(STATE$registry)) write_table(rbind_list(STATE$registry), "All_Registered_Results", "All registered key results of every test (long format)", dir = OUT_DIR)

  pdfs <- sort(Sys.glob(file.path(OUT_DIR, "*", "*_Figures.pdf")))
  combined <- file.path(OUT_DIR, "All_Figures_Combined.pdf")
  if (length(pdfs) && nzchar(Sys.which("qpdf"))) {
    st <- system2("qpdf", c("--empty", "--pages", pdfs, "--", combined), stdout = FALSE, stderr = FALSE)
    if (st > 2 && nzchar(Sys.which("pdfunite"))) system2("pdfunite", c(pdfs, combined))
  } else if (length(pdfs) && nzchar(Sys.which("pdfunite"))) system2("pdfunite", c(pdfs, combined))

  reg_all <- rbind_list(STATE$registry)
  coh <- reg_all[reg_all$Test_ID == "04_Independent_t_Test" & reg_all$Factor == "Cohort", ]
  rowsplit_p <- sapply(FACTORS, function(v) t.test(data_BCFA[[v]] ~ I(seq_len(nrow(data_BCFA)) <= 360))$p.value)
  occ_v <- reg_all[reg_all$Test_ID == "15_Chi_Square_Fisher" & ((reg_all$Outcome == "Occupation" & reg_all$Factor == "Cohort") | (reg_all$Outcome == "Cohort" & reg_all$Factor == "Occupation")), ]
  cohort_line <- if (nrow(coh)) sprintf("- **The two survey waves differ strongly** (test 04, factor Cohort): Hedges g = %s. The original row-based split (rows 1:360 vs 361:572) gave p = %.2f - %.2f for the same variables because the rows are not ordered by wave.",
      paste(sprintf("%.2f (%s)", coh$Effect_Size, coh$Outcome), collapse = "; "), min(rowsplit_p), max(rowsplit_p)) else "- (Cohort comparison not part of this partial run.)"
  conf_line <- if (nrow(occ_v)) sprintf("- **Cohort is strongly associated with Occupation** (Cramer's V = %.2f, p %s; test 15) and with several other demographics, so occupation / location effects on the factor scores are confounded with survey wave. Consider Cohort as a covariate or analysing each wave separately before interpreting them.",
      occ_v$Effect_Size[1], fmt_p(occ_v$P_Value[1])) else "- (Cohort x Occupation association not part of this partial run.)"

  md <- c("# Statistical test results - index", "",
          sprintf("Run: %s | alpha = %.2f | seed = %d | bootstrap replicates = %d", RUN_ID, ALPHA, SEED, N_BOOT),
          sprintf("Data: %d respondents; cohort from timestamp: 2019 = %d, 2025 = %d", nrow(data_BCFA), sum(data_BCFA$Cohort == "2019"), sum(data_BCFA$Cohort == "2025")), "",
          "Every test has its own folder with: `<id>_*.csv | .txt | .md` (each table in three formats), `<id>_Figures.pdf` (all figures of that test), `<id>_Console_Log.txt`.",
          "Start with `90_Summary_and_Comparison/` (summary by test, comparative tables, test agreement). `All_Figures_Combined.pdf` holds every figure in test order.", "",
          "| Folder | Test | Status | Key finding |", "|---|---|---|---|",
          sprintf("| `%s` | %s | %s | %s |", runs$Test_ID, runs$Test, runs$Status, gsub("\\|", "/", ifelse(is.na(runs$Headline), "", runs$Headline))), "",
          "## Differences from the original script (and why)", "",
          sprintf("1. **Cohort is taken from the timestamp**, not from row position. Rows 1:360 are *not* the 2019 wave (%d of them answered in 2025); %d timestamps are stored as Excel serial numbers (all in 2025). Cohort sizes: 2019 = %d, 2025 = %d.",
                  sum(COHORT[1:360] == "2025"), sum(miss), sum(COHORT == "2019"), sum(COHORT == "2025")),
          "2. **The simulated paired t-test was removed.** It added `rnorm()` noise to real scores, so its result describes the simulation, not the data.",
          "3. **The 'paired' 2019 vs 2025 comparison is now an independent-samples comparison** (tests 03, 04, 06, 07 with Cohort as factor): the two waves contain different respondents, so pairing them by random sampling within gender is not a valid design.",
          "4. **One-sample t-tests use mu = 0** (grand mean of the standardised factor scores) instead of 5.0 / 1.0, which are not meaningful values on that scale. Change `MU_REFERENCE` if a substantive benchmark exists.",
          "5. **Ranked file labels were harmonised** (`office-work`/`Office-work`; `Australia` -> `Oceania`) so that the same person groups are compared in both files.",
          "6. **Multiple-comparison control was added** (Holm within each test family; pairwise Mann-Whitney also Bonferroni). Raw p-values are still reported. Post-hoc pairs with a group n < 5 are flagged.",
          "7. **Effect sizes were added** to every test (Hedges g, rank-biserial r, epsilon-squared, Cramer's V, partial eta-squared, R-squared, odds ratios, ...).",
          "8. **The KS test of `Performance.under.AQ` by `age`** in the original would have failed (age has 4 groups; the two-sample KS needs 2) and was dropped.",
          "9. **Goodman-Kruskal gamma p-values** use an asymptotic Wald test; `cor.test(method = 'goodman')` used in the original does not exist in base R.",
          "10. **Response-surface subgroups** use every group with n >= 30 rather than the alphabetically first three groups (which included groups of n = 7 - 16 for a 6-parameter model).",
          "11. **cfTestClass residuals**: the class prints 'standardised residuals' as Pearson residual / sqrt(expected); they are recomputed here with `chisq.test()$stdres`. The class file itself was not modified.",
          "12. **Duplicate calls were merged** (the same simple/multiple regressions were fitted in several original calls; response-surface 'method one' repeated models fitted by 'method two').",
          "",
          "## Points to keep in mind when interpreting", "",
          cohort_line,
          "  Before reading this as real change over time, check that the CFA factor scores are measurement-invariant across waves (same items / wording / scale in 2019 and 2025).",
          conf_line,
          "- All data are cross-sectional and self-reported: read every result as an association.",
          "- Several demographic groups are tiny (Location: Sudan n = 1, Yemen n = 1; Occupation: Lab-Work n = 7). Results for these groups are descriptive only.",
          "- The `Comparative_*` tables show where tests disagree; choose the test by its assumptions (tests 01-02), not by its p-value.")
  writeLines(md, file.path(OUT_DIR, "00_README_Index.md"))
  cat("\n", strrep("=", 78), "\nALL DONE. Results folder:\n  ", normalizePath(OUT_DIR), "\n", strrep("=", 78), "\n", sep = "")
  print(runs[, c("Test_ID", "Status", "Seconds", "Result_Rows", "Tables", "Figure_Pages")], row.names = FALSE)
}
