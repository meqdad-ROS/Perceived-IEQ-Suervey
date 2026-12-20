# =============================================================================
# First_CFA.r
# Exploratory Factor Analysis (EFA) + Confirmatory Factor Analysis (CFA)
# for the FIRST data set (n = 364, 13 five-point Likert items).
#
# Item blocks (theory-driven structure):
#   Sensitivity : AQ sensitivity, TC sensitivity, SQ sensitivity, LQ sensitivity
#   Performance : Performance under AQ / TC / LQ / SQ
#   Effect      : Effect - LQ, Effect - SQ, Effect - AQ, Effect - TC,
#                 Other AQ - conditions
#
# INPUT : Source Data/First Data Set_Cleaned.csv
# OUTPUT: result/CFA_First_result
#
# Run from this folder ("FirstDataSet"):
#   Rscript "SRC Code/First_CFA.r"
# =============================================================================

while (dev.cur() > 1) dev.off()
rm(list = ls())

suppressPackageStartupMessages({
  library(psych)      # EFA, KMO, Bartlett, descriptives
  library(lavaan)     # CFA
  library(semTools)   # reliability (omega) and AVE
  library(semPlot)    # path diagram
})

# -----------------------------------------------------------------------------
# 0. Paths (change here if the project is moved)
# -----------------------------------------------------------------------------
data_path  <- file.path("Source Data", "First Data Set_Cleaned.csv")
output_dir <- file.path("result", "CFA_First_result")

# -----------------------------------------------------------------------------
# Helper functions
# -----------------------------------------------------------------------------
save_csv <- function(x, name) {
  utils::write.csv(x, file.path(output_dir, name), row.names = FALSE)
  invisible(x)
}

save_txt <- function(lines, name) {
  writeLines(lines, file.path(output_dir, name))
  invisible(lines)
}

loadings_table <- function(fit) {
  L <- unclass(fit$loadings)
  out <- data.frame(Item = rownames(L), round(L, 3),
                    check.names = FALSE, row.names = NULL)
  names(out)[-1] <- colnames(L)
  out
}

fit_measure <- function(fm, base) {
  for (nm in c(paste0(base, ".robust"), paste0(base, ".scaled"), base)) {
    if (nm %in% names(fm) && !is.na(fm[[nm]])) return(as.numeric(fm[[nm]]))
  }
  NA_real_
}

cfa_fit_row <- function(fit, label) {
  fm <- lavaan::fitMeasures(fit)
  data.frame(
    Model          = label,
    npar           = as.numeric(fm[["npar"]]),
    chisq          = as.numeric(fm[["chisq"]]),
    chisq_scaled   = if ("chisq.scaled" %in% names(fm)) as.numeric(fm[["chisq.scaled"]]) else NA_real_,
    df             = as.numeric(fm[["df"]]),
    pvalue         = fit_measure(fm, "pvalue"),
    CFI            = fit_measure(fm, "cfi"),
    TLI            = fit_measure(fm, "tli"),
    RMSEA          = fit_measure(fm, "rmsea"),
    RMSEA_CI_lower = fit_measure(fm, "rmsea.ci.lower"),
    RMSEA_CI_upper = fit_measure(fm, "rmsea.ci.upper"),
    SRMR           = as.numeric(fm[["srmr"]]),
    AIC            = as.numeric(fm[["aic"]]),
    BIC            = as.numeric(fm[["bic"]]),
    chisq_df       = as.numeric(fm[["chisq"]]) / as.numeric(fm[["df"]])
  )
}

# -----------------------------------------------------------------------------
# 1. Data preparation
# -----------------------------------------------------------------------------
analysis <- function(data_path, output_dir) {

  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  log_con <- file(file.path(output_dir, "CFA_First_Console_Log.txt"), open = "wt")
  sink(log_con, split = TRUE)
  sink(log_con, type = "message")
  on.exit({
    sink(type = "message")
    sink()
    close(log_con)
  }, add = TRUE)

  cat("=====================================================================\n")
  cat(" EFA + CFA - FIRST DATA SET\n")
  cat(" Started:", format(Sys.time()), "\n")
  cat(" Output :", normalizePath(output_dir, mustWork = FALSE), "\n")
  cat("=====================================================================\n\n")

  ## ---------------------------------------------------------------------------
  ## 1.1 Read and rename the 13 Likert items
  ## ---------------------------------------------------------------------------
  raw <- read.csv(data_path, check.names = FALSE, stringsAsFactors = FALSE)

  item_map <- c(
    "AQ sensitivity"        = "SEN_AQ",
    "TC sensitivity"        = "SEN_TC",
    "SQ sensitivity"        = "SEN_SQ",
    "LQ sensitivity"        = "SEN_LQ",
    "Performance under AQ"  = "PER_AQ",
    "Performance under TC"  = "PER_TC",
    "Performance under LQ"  = "PER_LQ",
    "Performance under SQ"  = "PER_SQ",
    "Effect - LQ"           = "EFF_LQ",
    "Effect - SQ"           = "EFF_SQ",
    "Effect - AQ"           = "EFF_AQ",
    "Effect - TC"           = "EFF_TC",
    "Other AQ - conditions" = "EFF_OTHER"
  )

  missing_items <- setdiff(names(item_map), names(raw))
  if (length(missing_items) > 0) {
    stop("Missing columns in the data file: ",
         paste(missing_items, collapse = ", "))
  }

  items <- raw[, names(item_map), drop = FALSE]
  names(items) <- unname(item_map)
  items[] <- lapply(items, function(z) suppressWarnings(as.numeric(z)))

  n_original <- nrow(items)
  complete_rows <- complete.cases(items)
  n_missing_rows <- sum(!complete_rows)
  items <- items[complete_rows, , drop = FALSE]
  raw_used <- raw[complete_rows, , drop = FALSE]

  out_of_range <- vapply(items, function(z) any(z < 1 | z > 5), logical(1))
  if (any(out_of_range)) {
    stop("Items outside the 1-5 response scale: ",
         paste(names(items)[out_of_range], collapse = ", "))
  }

  screening <- data.frame(
    Check = c("Rows in file", "Rows with missing item responses",
              "Rows used in the analysis", "Number of items",
              "Minimum response", "Maximum response"),
    Value = c(n_original, n_missing_rows, nrow(items), ncol(items),
              min(items), max(items))
  )
  save_csv(screening, "00_Data_Screening.csv")

  ## ---------------------------------------------------------------------------
  ## 1.2 Descriptives and Pearson correlations
  ## ---------------------------------------------------------------------------
  desc <- psych::describe(items)
  desc <- data.frame(Item = rownames(desc), round(desc, 3), row.names = NULL)
  save_csv(desc, "01_Item_Descriptives.csv")

  item_cor <- cor(items)
  cor_out <- data.frame(Item = rownames(item_cor),
                        round(item_cor, 3), check.names = FALSE)
  save_csv(cor_out, "02_Item_Correlation_Matrix.csv")

  cat("Sample used: n =", nrow(items), "| items =", ncol(items), "\n\n")

  ## ---------------------------------------------------------------------------
  ## 2. EXPLORATORY FACTOR ANALYSIS (EFA)
  ## ---------------------------------------------------------------------------
  cat("=====================================================================\n")
  cat(" EFA - assumptions and number of factors\n")
  cat("=====================================================================\n")

  kmo <- psych::KMO(item_cor)
  bart <- psych::cortest.bartlett(item_cor, n = nrow(items))

  assumptions <- data.frame(
    Statistic = c("Kaiser-Meyer-Olkin (KMO) overall",
                  "Bartlett chi-square", "Bartlett df", "Bartlett p-value"),
    Value = c(round(kmo$MSA, 3), round(bart$chisq, 3),
              bart$df, signif(bart$p.value, 4))
  )
  save_csv(assumptions, "03_EFA_Assumptions_KMO_Bartlett.csv")

  kmo_items <- data.frame(Item = names(kmo$MSAi),
                          MSA = round(as.numeric(kmo$MSAi), 3))
  save_csv(kmo_items, "03b_EFA_KMO_per_Item.csv")

  ## Parallel analysis (1000 random data sets, principal-axis extraction)
  set.seed(2019)
  pa <- psych::fa.parallel(items, fa = "fa", fm = "pa", n.iter = 1000,
                           plot = FALSE, show.legend = FALSE)
  pa$nfact  # printed to the console log

  eigenvalues <- data.frame(
    Factor        = seq_along(pa$fa.values),
    Eigenvalue    = round(pa$fa.values, 3),
    Parallel_mean = round(pa$fa.sim, 3),
    Above_parallel = pa$fa.values > pa$fa.sim
  )
  save_csv(eigenvalues, "04_EFA_Eigenvalues_ParallelAnalysis.csv")

  ## Scree plot with parallel-analysis reference line
  grDevices::pdf(file.path(output_dir, "04b_EFA_Scree_Plot.pdf"),
                 width = 7, height = 5)
  plot(seq_along(pa$fa.values), pa$fa.values, type = "b", pch = 19,
       xlab = "Factor number", ylab = "Eigenvalue",
       main = "Scree plot with parallel analysis")
  lines(seq_along(pa$fa.sim), pa$fa.sim, type = "b", pch = 1, lty = 2)
  abline(h = 1, lty = 3)
  legend("topright", c("Observed eigenvalues", "Parallel analysis",
                       "Kaiser criterion (eigenvalue = 1)"),
         pch = c(19, 1, NA), lty = c(1, 2, 3), bty = "n")
  grDevices::dev.off()

  ## Compare 1-5 factor solutions
  efa_compare <- do.call(rbind, lapply(1:5, function(k) {
    fit_k <- psych::fa(items, nfactors = k, fm = "pa",
                       rotate = if (k == 1) "none" else "oblimin")
    L <- unclass(fit_k$loadings)
    cross <- rowSums(abs(L) >= 0.32)
    data.frame(
      Factors               = k,
      ChiSquare             = round(fit_k$STATISTIC, 3),
      df                    = fit_k$dof,
      p_value               = signif(fit_k$PVAL, 4),
      TLI                   = round(fit_k$TLI, 3),
      RMSEA                 = round(fit_k$RMSEA[1], 3),
      BIC                   = round(fit_k$BIC, 3),
      Cumulative_Variance   = round(sum(as.numeric(
        fit_k$Vaccounted["Proportion Var", ])), 3),
      Items_primary_ge_40   = sum(apply(abs(L), 1, max) >= 0.40),
      Items_crossloading_32 = sum(cross > 1)
    )
  }))
  save_csv(efa_compare, "05_EFA_Factor_Number_Comparison.csv")

  cat("\nEFA factor-number comparison\n")
  print(efa_compare, row.names = FALSE)

  ## ---------------------------------------------------------------------------
  ## 2.1 Theory-driven 3-factor EFA
  ## ---------------------------------------------------------------------------
  cat("\n", strrep("-", 69), "\n", sep = "")
  cat(" EFA - 3-factor solution (principal axis, oblimin)\n")
  cat(strrep("-", 69), "\n")

  efa3 <- psych::fa(items, nfactors = 3, fm = "pa", rotate = "oblimin")
  print(efa3, sort = TRUE, cut = 0.30, digits = 3)

  save_csv(loadings_table(efa3), "06_EFA_3Factor_Pattern_Loadings.csv")

  structure3 <- unclass(efa3$Structure)
  structure3 <- data.frame(Item = rownames(structure3),
                           round(structure3, 3), check.names = FALSE)
  save_csv(structure3, "07_EFA_3Factor_Structure_Loadings.csv")

  variance3 <- data.frame(Measure = rownames(efa3$Vaccounted),
                          round(as.data.frame(efa3$Vaccounted), 3),
                          check.names = FALSE, row.names = NULL)
  save_csv(variance3, "08_EFA_3Factor_Variance_Explained.csv")

  communality3 <- data.frame(
    Item         = names(efa3$communality),
    Communality  = round(efa3$communality, 3),
    Uniqueness   = round(efa3$uniquenesses, 3),
    Complexity   = round(efa3$complexity, 3)
  )
  save_csv(communality3, "09_EFA_3Factor_Communalities.csv")

  save_txt(capture.output(print(efa3, sort = TRUE, cut = 0.30, digits = 3)),
           "10_EFA_3Factor_Printout.txt")

  ## ---------------------------------------------------------------------------
  ## 2.2 Empirically suggested 4-factor solution (parallel analysis)
  ## ---------------------------------------------------------------------------
  efa4 <- psych::fa(items, nfactors = 4, fm = "pa", rotate = "oblimin")
  save_csv(loadings_table(efa4), "11_EFA_4Factor_Pattern_Loadings.csv")
  save_txt(capture.output(print(efa4, sort = TRUE, cut = 0.30, digits = 3)),
           "12_EFA_4Factor_Printout.txt")

  ## ---------------------------------------------------------------------------
  ## 2.3 Ordinal (polychoric) EFA as a robustness check
  ## ---------------------------------------------------------------------------
  efa3_poly <- psych::fa(items, nfactors = 3, fm = "pa", rotate = "oblimin",
                         cor = "poly")
  save_csv(loadings_table(efa3_poly), "13_EFA_3Factor_Polychoric_Loadings.csv")
  save_txt(capture.output(print(efa3_poly, sort = TRUE, cut = 0.30,
                                digits = 3)),
           "14_EFA_3Factor_Polychoric_Printout.txt")

  ## ---------------------------------------------------------------------------
  ## 3. CONFIRMATORY FACTOR ANALYSIS (CFA)
  ## ---------------------------------------------------------------------------
  cat("\n=====================================================================\n")
  cat(" CFA - theory-driven models\n")
  cat("=====================================================================\n")

  model_one <- '
    IEQ =~ SEN_AQ + SEN_TC + SEN_SQ + SEN_LQ +
           PER_AQ + PER_TC + PER_LQ + PER_SQ +
           EFF_LQ + EFF_SQ + EFF_AQ + EFF_TC + EFF_OTHER
  '

  model_three <- '
    Sensitivity =~ SEN_AQ + SEN_TC + SEN_SQ + SEN_LQ
    Performance =~ PER_AQ + PER_TC + PER_LQ + PER_SQ
    Effect      =~ EFF_LQ + EFF_SQ + EFF_AQ + EFF_TC + EFF_OTHER
  '
  model_four <- '
    Sensitivity =~ SEN_AQ + SEN_TC + SEN_SQ + SEN_LQ
    Performance =~ PER_AQ + PER_TC + PER_LQ + PER_SQ
    Effect_LQSQ      =~ EFF_LQ + EFF_SQ
    Effect_Other     =~ EFF_AQ + EFF_TC + EFF_OTHER
  '

  save_txt(c("ONE-FACTOR MODEL", model_one,
             "THREE-FACTOR MODEL", model_three,
             "FOUR-FACTOR MODEL", model_four),
           "15_CFA_Model_Syntax.txt")

  fit_one   <- lavaan::cfa(model_one,   data = items, estimator = "MLR")
  fit_three <- lavaan::cfa(model_three, data = items, estimator = "MLR")
  fit_four <- lavaan::cfa(model_four, data = items, estimator = "MLR")

  cfa_fit <- rbind(
    cfa_fit_row(fit_one,   "One-factor"),
    cfa_fit_row(fit_three, "Three-factor (hypothesised)"),
        cfa_fit_row(fit_four,  "Four-factor (hypothesised)")
  )
  save_csv(cfa_fit, "16_CFA_Fit_Measures.csv")

  cat("\nCFA fit measures (MLR estimator; robust indices where available)\n")
  print(cfa_fit[, c("Model", "chisq", "df", "pvalue", "CFI", "TLI",
                    "RMSEA", "SRMR", "AIC", "BIC")], row.names = FALSE)

  ## Nested-model comparison: one factor vs three factors
  lrt <- tryCatch(lavaan::lavTestLRT(fit_one, fit_three),
                  error = function(e) NULL)
  if (!is.null(lrt)) {
    lrt_df  <- as.data.frame(lrt)
    lrt_df  <- lrt_df[order(-lrt_df$Df), , drop = FALSE]
    labels  <- c(fit_one = "One-factor",
                 fit_three = "Three-factor (hypothesised)",
                 fit_four = "Four-factor (hypothesised)")
                 
    lrt_out <- data.frame(Model = unname(labels[rownames(lrt_df)]),
                          lrt_df, row.names = NULL, check.names = FALSE)
    save_csv(lrt_out, "17_CFA_Model_Comparison_LRT.csv")
    cat("\nLikelihood-ratio test (one-factor vs three-factor)\n")
    print(lrt)
  }

  ## Standardized solution of the hypothesised model
  std <- lavaan::standardizedSolution(fit_three)

  std_loadings <- data.frame(
    Factor     = std$lhs[std$op == "=~"],
    Item       = std$rhs[std$op == "=~"],
    StdLoading = round(std$est.std[std$op == "=~"], 3),
    SE         = round(std$se[std$op == "=~"], 3),
    z          = round(std$z[std$op == "=~"], 3),
    p_value    = signif(std$pvalue[std$op == "=~"], 4),
    CI_lower   = round(std$ci.lower[std$op == "=~"], 3),
    CI_upper   = round(std$ci.upper[std$op == "=~"], 3)
  )
  save_csv(std_loadings, "18_CFA_Standardized_Loadings.csv")

  ## Bar plot of the standardized loadings (saved to PDF)
  grDevices::pdf(file.path(output_dir, "18b_CFA_Standardized_Loadings_Plot.pdf"),
                 width = 8, height = 6)
  ord <- order(std_loadings$Factor, std_loadings$StdLoading)
  barplot(std_loadings$StdLoading[ord],
          names.arg = std_loadings$Item[ord],
          col = as.integer(factor(std_loadings$Factor[ord])),
          las = 2, ylab = "Standardized loading",
          main = "CFA standardized loadings (three-factor model)",
          ylim = c(0, 1))
  legend("topright", levels(factor(std_loadings$Factor)),
         fill = seq_along(levels(factor(std_loadings$Factor))), bty = "n")
  grDevices::dev.off()

  latent <- c("Sensitivity", "Performance", "Effect")
  factor_cor <- std[std$op == "~~" & std$lhs %in% latent & std$rhs %in% latent &
                      std$lhs != std$rhs, ]
  factor_cor <- data.frame(
    Factor1     = factor_cor$lhs,
    Factor2     = factor_cor$rhs,
    Correlation = round(factor_cor$est.std, 3),
    SE          = round(factor_cor$se, 3),
    z           = round(factor_cor$z, 3),
    p_value     = signif(factor_cor$pvalue, 4),
    CI_lower    = round(factor_cor$ci.lower, 3),
    CI_upper    = round(factor_cor$ci.upper, 3)
  )
  save_csv(factor_cor, "19_CFA_Factor_Correlations.csv")

  r2 <- lavaan::inspect(fit_three, "r2")
  save_csv(data.frame(Item = names(r2), R2 = round(as.numeric(r2), 3)),
           "20_CFA_R2.csv")

  save_txt(capture.output(summary(fit_three, fit.measures = TRUE,
                                  standardized = TRUE)),
           "21_CFA_Full_Summary.txt")

  ## Reliability and average variance extracted
  omega <- semTools::compRelSEM(fit_three)
  ave   <- semTools::AVE(fit_three)

  factor_items <- list(
    Sensitivity = c("SEN_AQ", "SEN_TC", "SEN_SQ", "SEN_LQ"),
    Performance = c("PER_AQ", "PER_TC", "PER_LQ", "PER_SQ"),
    Effect      = c("EFF_LQ", "EFF_SQ", "EFF_AQ", "EFF_TC", "EFF_OTHER")
  )
  alpha_vals <- vapply(factor_items, function(its) {
    a <- suppressWarnings(psych::alpha(items[, its, drop = FALSE],
                                       warnings = FALSE))
    a$total$raw_alpha
  }, numeric(1))

  reliability <- data.frame(
    Factor       = names(omega),
    Items        = vapply(factor_items[names(omega)], length, integer(1)),
    Alpha        = round(alpha_vals[names(omega)], 3),
    Omega        = round(as.numeric(omega), 3),
    AVE          = round(as.numeric(ave[names(omega)]), 3)
  )
  save_csv(reliability, "22_CFA_Reliability_Alpha_Omega_AVE.csv")

  ## Modification indices (top 30)
  mi <- lavaan::modindices(fit_three, sort. = TRUE, maximum.number = 30)
  if (!is.null(mi)) {
    mi <- mi[, c("lhs", "op", "rhs", "mi", "epc", "sepc.all")]
    mi[, c("mi", "epc", "sepc.all")] <- round(mi[, c("mi", "epc", "sepc.all")], 3)
    save_csv(mi, "23_CFA_Modification_Indices_Top30.csv")
  }

  ## Path diagram of the hypothesised model
  try({
    grDevices::pdf(file.path(output_dir, "24_CFA_Path_Diagram.pdf"),
                   width = 10, height = 8)
    semPlot::semPaths(fit_three, what = "std", whatLabels = "std",
                      layout = "tree2", rotation = 2, nCharEdges = 10,
                      edge.label.cex = 0.8, sizeMan = 6, sizeLat = 10,
                      mar = c(3, 3, 3, 3), title = TRUE)
    grDevices::dev.off()
  }, silent = TRUE)

  ## ---------------------------------------------------------------------------
  ## 3.1 Ordinal CFA (WLSMV) as a robustness check for Likert items
  ## ---------------------------------------------------------------------------
  cat("\n=====================================================================\n")
  cat(" CFA - ordinal (WLSMV) robustness check\n")
  cat("=====================================================================\n")

  fit_ord <- lavaan::cfa(model_three, data = items, ordered = names(items),
                         estimator = "WLSMV")
  fm_ord  <- lavaan::fitMeasures(fit_ord)

  ord_fit <- data.frame(
    Model          = "Three-factor (WLSMV, ordinal)",
    chisq_scaled   = round(as.numeric(fm_ord[["chisq.scaled"]]), 3),
    df_scaled      = as.numeric(fm_ord[["df.scaled"]]),
    pvalue_scaled  = signif(as.numeric(fm_ord[["pvalue.scaled"]]), 4),
    CFI_scaled     = round(as.numeric(fm_ord[["cfi.scaled"]]), 3),
    TLI_scaled     = round(as.numeric(fm_ord[["tli.scaled"]]), 3),
    RMSEA_scaled   = round(as.numeric(fm_ord[["rmsea.scaled"]]), 3),
    SRMR           = round(as.numeric(fm_ord[["srmr"]]), 3)
  )
  save_csv(ord_fit, "25_CFA_Ordinal_WLSMV_Fit.csv")
  print(ord_fit, row.names = FALSE)

  std_ord <- lavaan::standardizedSolution(fit_ord)
  std_ord_out <- data.frame(
    Factor     = std_ord$lhs[std_ord$op == "=~"],
    Item       = std_ord$rhs[std_ord$op == "=~"],
    StdLoading = round(std_ord$est.std[std_ord$op == "=~"], 3),
    SE         = round(std_ord$se[std_ord$op == "=~"], 3),
    z          = round(std_ord$z[std_ord$op == "=~"], 3),
    p_value    = signif(std_ord$pvalue[std_ord$op == "=~"], 4)
  )
  save_csv(std_ord_out, "26_CFA_Ordinal_Standardized_Loadings.csv")

  omega_ord <- semTools::compRelSEM(fit_ord, ord.scale = TRUE)
  reliability_ord <- data.frame(
    Factor = names(omega_ord),
    Omega_ordinal = round(as.numeric(omega_ord), 3)
  )
  save_csv(reliability_ord, "27_CFA_Ordinal_Reliability.csv")

  ## ---------------------------------------------------------------------------
  ## 3.2 CFA factor scores linked to the categorical variables
  ##     (loadings and factor scores are exported together to CFA_loading.csv)
  ## ---------------------------------------------------------------------------
  cfa_scores <- as.data.frame(lavaan::lavPredict(fit_three))
  names(cfa_scores) <- c("Sensitivity", "Performance", "Effect")

  categorical_vars <- c("Language", "Location of Leaving", "Occupation",
                        "age", "Length", "Weight", "Gender")
  categorical_vars <- categorical_vars[categorical_vars %in% names(raw_used)]
  if (length(categorical_vars) == 0) {
    stop("None of the categorical variables were found in the source data.")
  }

  scores_with_demo <- data.frame(
    ID        = seq_len(nrow(items)),
    Timestamp = raw_used$Timestamp,
    raw_used[, categorical_vars, drop = FALSE],
    cfa_scores,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  save_csv(scores_with_demo, "28_CFA_Factor_Scores_with_Demographics.csv")

  ## One combined file: the 13 loading rows followed by the 364 respondent rows.
  ## The RecordType column tells the two blocks apart.
  n_load  <- nrow(std_loadings)
  n_score <- nrow(scores_with_demo)

  loading_block <- data.frame(
    RecordType = rep("CFA_Loading", n_load),
    ID         = rep(NA_integer_, n_load),
    Timestamp  = rep(NA_character_, n_load),
    Language   = rep(NA_character_, n_load),
    `Location of Leaving` = rep(NA_character_, n_load),
    Occupation = rep(NA_character_, n_load),
    age        = rep(NA_character_, n_load),
    Length     = rep(NA_character_, n_load),
    Weight     = rep(NA_character_, n_load),
    Gender     = rep(NA_character_, n_load),
    Factor     = std_loadings$Factor,
    Item       = std_loadings$Item,
    StdLoading = std_loadings$StdLoading,
    SE         = std_loadings$SE,
    z          = std_loadings$z,
    p_value    = std_loadings$p_value,
    CI_lower   = std_loadings$CI_lower,
    CI_upper   = std_loadings$CI_upper,
    Sensitivity = rep(NA_real_, n_load),
    Performance = rep(NA_real_, n_load),
    Effect      = rep(NA_real_, n_load),
    check.names = FALSE,
    stringsAsFactors = FALSE
  )

  score_block <- data.frame(
    RecordType = rep("Factor_Score", n_score),
    scores_with_demo[, c("ID", "Timestamp", categorical_vars), drop = FALSE],
    Factor     = rep(NA_character_, n_score),
    Item       = rep(NA_character_, n_score),
    StdLoading = rep(NA_real_, n_score),
    SE         = rep(NA_real_, n_score),
    z          = rep(NA_real_, n_score),
    p_value    = rep(NA_real_, n_score),
    CI_lower   = rep(NA_real_, n_score),
    CI_upper   = rep(NA_real_, n_score),
    Sensitivity = cfa_scores$Sensitivity,
    Performance = cfa_scores$Performance,
    Effect      = cfa_scores$Effect,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )

  cfa_loading_export <- rbind(loading_block, score_block)
  utils::write.csv(cfa_loading_export,
                   file.path(output_dir, "CFA_loading.csv"),
                   row.names = FALSE, na = "")

  cat("\nCFA_loading.csv written: ",
      nrow(loading_block), " loading rows + ",
      nrow(score_block), " respondent rows\n", sep = "")
  cat("Factor scores linked to: ",
      paste(categorical_vars, collapse = ", "), "\n", sep = "")

  ## ---------------------------------------------------------------------------
  ## 3.3 Save the analysis workspace
  ## ---------------------------------------------------------------------------
  save(items, desc, item_cor, kmo, bart, pa, eigenvalues, efa_compare,
       efa3, efa4, efa3_poly, fit_one, fit_three, fit_ord,
       cfa_fit, std_loadings, factor_cor, reliability, reliability_ord,
       cfa_scores, scores_with_demo, cfa_loading_export,
       file = file.path(output_dir, "CFA_First_Workspace.RData"))

  ## ---------------------------------------------------------------------------
  ## 3.4 Index of output files
  ## ---------------------------------------------------------------------------
  files <- sort(list.files(output_dir))
  save_txt(c(
    "EFA + CFA RESULTS - FIRST DATA SET",
    paste("Generated:", format(Sys.time())),
    paste("Input data:", normalizePath(data_path)),
    paste("Sample size:", nrow(items), "| items:", ncol(items)),
    "",
    "Output files:",
    paste0("  ", files)
  ), "00_README_Output_Files.txt")

  cat("\n=====================================================================\n")
  cat(" DONE\n")
  cat(" All outputs saved to:\n ", normalizePath(output_dir), "\n")
  cat("=====================================================================\n")
}

# -----------------------------------------------------------------------------
# Run the analysis
# -----------------------------------------------------------------------------
analysis(data_path, output_dir)
