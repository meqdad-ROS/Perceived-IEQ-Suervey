###############################################################################
# B5_construct_validity_REAL_DATA.R
# Second survey (2025): measurement repair + common-method-variance (CMV) tests
# Addresses reviewer point B5 (construct validity of MR1-MR6, "productivity",
# and the unsupported "awareness" claim).
#
# HOW TO RUN
#   RStudio : open this file and press Source (or Ctrl+Shift+Enter).
#             A file-chooser window opens: select your Excel/CSV data file.
#   Console : Rscript "Survey factor misinterpretation and CMV.r" "path/to/data.xlsx"
#             If no path is given, the script looks for the cleaned second-survey
#             data file inside this folder and its parent folders.
#   Set SHEET below if the responses are not on the first sheet.
#
# OUTPUT: result/B5_construct_validity/ with CSV tables, a PDF of plots
#         and a full console log (00_console_log.txt).
#
# MAIN REFERENCES
#   Podsakoff et al. (2003) J Appl Psychol 88:879-903
#   Podsakoff, MacKenzie & Podsakoff (2012) Annu Rev Psychol 63:539-569
#   Lindell & Whitney (2001) J Appl Psychol 86:114-121
#   Williams, Hartman & Cavazotte (2010) Organ Res Methods 13:477-514
#   Kock (2015) Int J e-Collaboration 11(4):1-10
#   Fornell & Larcker (1981) J Marketing Res 18:39-50
#   Eisinga, te Grotenhuis & Pelzer (2013) Int J Public Health 58:637-642
###############################################################################

# ---- 0. PACKAGES, SETTINGS, DATA UPLOAD -------------------------------------
need <- c("lavaan", "psych", "readxl")
miss <- need[!vapply(need, requireNamespace, logical(1), quietly = TRUE)]
if (length(miss)) install.packages(miss)
suppressPackageStartupMessages({ library(lavaan); library(psych) })
options(width = 120)

SHEET   <- 1                                           # sheet name or number
OUT_DIR <- file.path("result", "B5_construct_validity")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

# Write everything that is printed to the console to a text file as well
log_con <- file(file.path(OUT_DIR, "00_console_log.txt"), open = "wt")
sink(log_con, split = TRUE)

tryCatch({

cat("Run started:", format(Sys.time()), "\n")
cat("Output dir :", normalizePath(OUT_DIR, mustWork = FALSE), "\n")

get_data_path <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) >= 1 && file.exists(args[1])) return(args[1])
  candidates <- c(
    "SecondDataSet-Cleaned-Final-Analyzed.csv",
    "SecondDataSet-Cleaned-Final-Analyzed.xlsx",
    file.path("..", "SRC_Data", "SecondDataSet-Cleaned-Final-Analyzed.csv"),
    file.path("..", "SRC_Data", "SecondDataSet-Cleaned-Final-Analyzed.xlsx"),
    file.path("..", "SecondDataSet", "SecondDataSet-Cleaned-Final-Analyzed.xlsx"),
    file.path("SRC_Data", "SecondDataSet-Cleaned-Final-Analyzed.csv")
  )
  for (p in candidates) if (file.exists(p)) return(p)
  if (interactive()) {
    message("Select the data file (.xlsx, .xls or .csv) ...")
    return(file.choose())                              # opens the upload dialog
  }
  stop("Pass the data file as an argument: Rscript script.R data.xlsx")
}
read_any <- function(path) {
  ext <- tolower(tools::file_ext(path))
  d <- switch(ext,
              xlsx = , xls = as.data.frame(readxl::read_excel(path, sheet = SHEET)),
              csv  = utils::read.csv(path, check.names = FALSE, stringsAsFactors = FALSE),
              stop("Unsupported file type: ", ext))
  names(d) <- trimws(names(d))
  d[, !(is.na(names(d)) | names(d) == "" | grepl("^\\.\\.\\.", names(d))), drop = FALSE]
}
DATA_PATH <- get_data_path()
raw <- read_any(DATA_PATH)
cat("File :", DATA_PATH, "\nRows :", nrow(raw), " Columns:", ncol(raw), "\n")

# ---- 1. COLUMN MAP (short alias = exact column header in your workbook) -----
COLS <- c(
  # Beliefs about impact on productivity (published label: MR4 "productivity")
  bel_air     = "Do_air_quality_changes_directly_impact_productivity",
  bel_thermal = "Do_thermal_changes_directly_impact_productivity",
  bel_noise   = "Do_noise_changes_directly_impact_productivity",
  bel_light   = "Do_lighting_changes_directly_impact_productivity",
  # "I can work effectively even if ..." (MR2 "Work_effectively")
  res_air     = "Work_effectively_if_only_air_quality_is_not_optimal",
  res_thermal = "Work_effectively_if_only_thermal_comfort_is_not_optimal",
  res_light   = "Work_Effictive_if_high_low_lighting_levels_not_optimal_despite_other_differences",
  res_noise   = "Work_Effective_even_if_noise_sound_isnt_ideal",
  # "I am sensitive to ..." (MR3)
  sen_air     = "Sensitive_to_air_quality_changes",
  sen_thermal = "Sensitive_to_thermal_condition_changes",
  sen_noise   = "Sensitive_to_noise_sound_changes",
  sen_light   = "Sensitive_to_light_level_changes",
  # Performance decrease items (MR1 and MR5)
  dec_air     = "Performance_decrease_if_air_quality_is_poor",
  dec_thermal = "Performance_decrease_if_thermal_conditions_not_in_comfort_range",
  dec_noise   = "Performance_decrease_if_excessive_noise_or_complete_silence",
  dec_light   = "Performance_decrease_if_lighting_not_in_comfort_range",
  # Combined-stressor items (MR6)
  comb_thli   = "When_thermal_lighting_discomfort_combined_how_does_this_impact_work",
  comb_airno  = "How_does_poor_air_quality_noise_impact_work_compared_to_a_single_factor",
  # Items that contaminate factors in the published solution
  informed    = "Informed_about_IEQ_parameters",
  culture     = "Do_cultur_personal_preferences_affect_your_comfort",
  # Post-hoc marker candidate (unrelated item; see caveat in section 4c)
  training    = "If_yes_how_much_does_it_affect_work"
)
bad <- setdiff(COLS, names(raw))
if (length(bad)) {
  for (b in bad) message("Not found: ", b, "  | closest: ",
                         paste(head(agrep(b, names(raw), value = TRUE, max.distance = 0.3), 3), collapse = " ; "))
  stop("Fix COLS: the columns above are missing from the file.")
}
d2 <- as.data.frame(lapply(raw[, COLS], function(x) suppressWarnings(as.numeric(x))))
names(d2) <- names(COLS)

# Construct -> items (published MR code in the comment)
ITEMS <- list(
  Belief_Impact   = c("bel_noise", "bel_light", "bel_thermal", "bel_air"),  # MR4
  Work_Resilience = c("res_air", "res_thermal", "res_light", "res_noise"),  # MR2
  Sensitivity     = c("sen_light", "sen_noise", "sen_thermal", "sen_air"),  # MR3
  Decr_ThermalAir = c("dec_air", "dec_thermal"),                            # MR1 core
  Decr_NoiseLight = c("dec_noise", "dec_light"),                            # MR5
  Combined_Impact = c("comb_thli", "comb_airno")                            # MR6 core
)
SINGLE <- c(Knowledge = "informed", Culture = "culture", Marker = "training")

# Naming utilities for the rest of your pipeline (factor-score files, R6 classes)
RENAME <- c(
  productivity                                = "Belief_Impact",
  Work_effectively                            = "Work_Resilience",
  Resilience                                  = "Work_Resilience",
  Performance                                 = "Work_Resilience",
  performance_decrease_under_thermal_and_Air  = "Decr_ThermalAir",
  performance_decrease_under_noise_and_light  = "Decr_NoiseLight",
  Combined_Effect_of_Air_thermal_noise_light  = "Combined_Impact"
)
apply_rename <- function(df, map = RENAME) {
  hit <- names(df) %in% names(map); names(df)[hit] <- unname(map[names(df)[hit]]); df
}
audit_names <- function(dir = ".", map = RENAME) {     # run manually on your script folder
  files <- list.files(dir, pattern = "\\.[rR]$", recursive = TRUE, full.names = TRUE)
  do.call(rbind, lapply(files, function(f) {
    txt <- readLines(f, warn = FALSE)
    do.call(rbind, lapply(names(map), function(old) {
      i <- grep(paste0("\\b", old, "\\b"), txt)
      if (length(i)) data.frame(file = f, line = i, old = old, new = map[[old]])
    }))
  }))
}

# ---- 1b. DATA QUALITY AND ANALYSIS SAMPLE ----------------------------------
item_cols <- unique(c(unlist(ITEMS), SINGLE[c("Knowledge", "Culture")]))
rng <- sapply(d2[, item_cols], function(x) range(x, na.rm = TRUE))
cat("\nItem range check (expected 1 to 5):\n"); print(t(rng))
cat("\nMissing values per item:\n"); print(colSums(is.na(d2[, c(item_cols, SINGLE[["Marker"]])]))[
  colSums(is.na(d2[, c(item_cols, SINGLE[["Marker"]])])) > 0])
cat("Fully duplicated response rows (flag only, none removed):",
    sum(duplicated(d2[, item_cols])), "\n")

n_raw <- nrow(d2)
d2 <- d2[complete.cases(d2[, c(item_cols, SINGLE[["Marker"]])]), ]
cat(sprintf("\nParticipant flow: %d received -> %d with complete data on all CFA items (used for every model below,\nso that fit indices and chi-square differences are comparable).\n",
            n_raw, nrow(d2)))

desc <- psych::describe(d2[, item_cols])[, c("n", "mean", "sd", "skew", "kurtosis")]
print(round(desc, 2)); write.csv(round(desc, 3), file.path(OUT_DIR, "00_item_descriptives.csv"), row.names = TRUE)

# ---- 2. MEASUREMENT MODELS (ordinal CFA, WLSMV) -----------------------------
lines_of <- function(items)
  vapply(names(items), function(f) paste0(f, " =~ ", paste(items[[f]], collapse = " + ")), character(1))
items_of <- function(items) unique(unlist(items))
I <- ITEMS; S <- SINGLE

I0 <- I                                                  # M0: as published
I0$Decr_ThermalAir <- c(S[["Knowledge"]], I$Decr_ThermalAir)
I0$Combined_Impact <- c(I$Combined_Impact, S[["Culture"]])
M0 <- paste(lines_of(I0), collapse = "\n")
M1 <- paste(lines_of(I), collapse = "\n")                # M1: repaired, 6 factors
I2 <- I; I2$Decr_ThermalAir <- NULL; I2$Decr_NoiseLight <- NULL
I2$Perceived_Decrement <- c(I$Decr_ThermalAir, I$Decr_NoiseLight)
M2 <- paste(lines_of(I2), collapse = "\n")               # M2: repaired, 5 factors

warn_log <- list()
fit_cfa <- function(model, data, items_all, tag = "") {
  withCallingHandlers(
    cfa(model, data = data, ordered = items_all, estimator = "WLSMV", std.lv = TRUE),
    warning = function(w) {
      warn_log[[tag]] <<- c(warn_log[[tag]], gsub("\\s+", " ", conditionMessage(w)))
      invokeRestart("muffleWarning")
    })
}
fit_row <- function(fit) {
  pick <- c("chisq.scaled", "df.scaled", "pvalue.scaled", "cfi.scaled", "tli.scaled",
            "rmsea.scaled", "rmsea.ci.lower.scaled", "rmsea.ci.upper.scaled", "srmr")
  fm <- fitMeasures(fit); out <- setNames(rep(NA_real_, length(pick)), pick)
  ok <- pick[pick %in% names(fm)]; out[ok] <- fm[ok]; round(out, 3)
}
fit0 <- fit_cfa(M0, d2, items_of(I0), "M0")
fit1 <- fit_cfa(M1, d2, items_of(I),  "M1")
fit2 <- fit_cfa(M2, d2, items_of(I2), "M2")

fit_tab <- rbind(`M0 published (6f)` = fit_row(fit0),
                 `M1 repaired (6f)`  = fit_row(fit1),
                 `M2 repaired (5f)`  = fit_row(fit2))
cat("\n== 2a. Fit indices (WLSMV, scaled; N =", nrow(d2), ") ==\n"); print(fit_tab)
write.csv(fit_tab, file.path(OUT_DIR, "01_fit_indices.csv"))
if (length(warn_log)) { cat("\nEstimation warnings (report them; do not ignore):\n"); print(lapply(warn_log, unique)) }

std_load <- function(fit, tag) {
  ss <- standardizedSolution(fit); ss <- ss[ss$op == "=~", c("lhs", "rhs", "est.std", "se", "pvalue")]
  cbind(model = tag, ss, row.names = NULL)
}
loads <- rbind(std_load(fit0, "M0"), std_load(fit1, "M1"), std_load(fit2, "M2"))
loads[, c("est.std", "se", "pvalue")] <- round(loads[, c("est.std", "se", "pvalue")], 3)
cat("\n== 2b. Standardized loadings, M0 (published structure) ==\n"); print(loads[loads$model == "M0", -1], row.names = FALSE)
write.csv(loads, file.path(OUT_DIR, "02_standardized_loadings.csv"), row.names = FALSE)

cr_ave <- function(fit) {
  ss <- standardizedSolution(fit); ld <- ss[ss$op == "=~", c("lhs", "est.std")]
  do.call(rbind, lapply(split(ld, ld$lhs), function(x) {
    l <- x$est.std
    data.frame(factor = x$lhs[1], k = length(l), min_loading = round(min(l), 2),
               CR = round(sum(l)^2 / (sum(l)^2 + sum(1 - l^2)), 3),
               AVE = round(mean(l^2), 3), row.names = NULL)
  }))
}
cat("\n== 2c. CR / AVE, M1 ==\n"); print(cr_ave(fit1), row.names = FALSE)
cat("\n== 2c. CR / AVE, M2 ==\n"); print(cr_ave(fit2), row.names = FALSE)
write.csv(cr_ave(fit1), file.path(OUT_DIR, "03_CR_AVE_M1.csv"), row.names = FALSE)
write.csv(cr_ave(fit2), file.path(OUT_DIR, "03_CR_AVE_M2.csv"), row.names = FALSE)

fl_table <- function(fit) {                                # Fornell-Larcker
  R <- lavInspect(fit, "cor.lv"); ca <- cr_ave(fit); sq <- setNames(sqrt(ca$AVE), ca$factor)
  ix <- which(upper.tri(R), arr.ind = TRUE)
  f1 <- rownames(R)[ix[, 1]]; f2 <- colnames(R)[ix[, 2]]; lim <- pmin(sq[f1], sq[f2])
  data.frame(f1, f2, r = round(R[ix], 3), sqrtAVE_min = round(lim, 3),
             violates = abs(R[ix]) > lim, row.names = NULL)
}
fl1 <- fl_table(fit1)
cat("\n== 2d. Fornell-Larcker, M1 (violates = TRUE: weak discriminant validity) ==\n"); print(fl1)
write.csv(fl1, file.path(OUT_DIR, "04_FornellLarcker_M1.csv"), row.names = FALSE)

cat("\n== 2e. Test rho(ThermalAir, NoiseLight) = 1 versus free (nested, scaled difference) ==\n")
rho1 <- tryCatch({
  fx <- fit_cfa(paste0(M1, "\nDecr_ThermalAir ~~ 1*Decr_NoiseLight"), d2, items_of(I), "rho1")
  lavTestLRT(fit1, fx)
}, error = function(e) conditionMessage(e))
print(rho1)
p_rho <- tryCatch(rho1$`Pr(>Chisq)`[2], error = function(e) NA)
r_dec <- fl1$r[fl1$f1 == "Decr_ThermalAir" & fl1$f2 == "Decr_NoiseLight"]
cat(sprintf("\nInterpretation: p = %.4g; latent r = %.2f. %s\n", p_rho, r_dec,
            if (is.na(p_rho)) "Test not available." else if (p_rho > .05)
              "The two decrement factors are not empirically distinguishable: merge them (M2)."
            else "Statistically distinguishable, but if r is close to the sqrt(AVE) limit (see 2d) the factors overlap heavily; M2 (merged) is the parsimonious alternative. Choose on theory and report both."))

sb2 <- function(d, a, b) {                                 # two-item scale reliability
  r <- polychoric(d[, c(a, b)], correct = 0)$rho[1, 2]
  c(r_polychoric = round(r, 3), Spearman_Brown = round(2 * r / (1 + r), 3))
}
two <- rbind(Decr_ThermalAir = sb2(d2, I$Decr_ThermalAir[1], I$Decr_ThermalAir[2]),
             Decr_NoiseLight = sb2(d2, I$Decr_NoiseLight[1], I$Decr_NoiseLight[2]),
             Combined_Impact = sb2(d2, I$Combined_Impact[1], I$Combined_Impact[2]),
             Perceived_Decrement_4items = c(NA, round(psych::alpha(d2[, c(I$Decr_ThermalAir, I$Decr_NoiseLight)],
                                                                   check.keys = FALSE)$total$raw_alpha, 3)))
cat("\n== 2f. Reliability of short scales (last row: Cronbach alpha, 4 items) ==\n"); print(two)
write.csv(two, file.path(OUT_DIR, "05_short_scale_reliability.csv"))

## 2g. Item-domain effects: the same stressor (air, thermal, noise, light) is asked in
## several constructs, so residuals of same-domain items may correlate (a design effect,
## not a substantive factor). Exploratory model M3 = M2 + same-domain residual covariances.
DOM <- list(air     = c("bel_air", "res_air", "sen_air", "dec_air"),
            thermal = c("bel_thermal", "res_thermal", "sen_thermal", "dec_thermal"),
            noise   = c("bel_noise", "res_noise", "sen_noise", "dec_noise"),
            light   = c("bel_light", "res_light", "sen_light", "dec_light"))
rc <- unlist(lapply(DOM, function(v) apply(combn(v, 2), 2, function(p) paste(p[1], "~~", p[2]))))
fit3 <- fit_cfa(paste0(M2, "\n", paste(rc, collapse = "\n")), d2, items_of(I2), "M3")
fit_tab2 <- rbind(fit_tab, `M3 = M2 + domain residuals (exploratory)` = fit_row(fit3))
cat("\n== 2g. Fit including the domain-residual model ==\n"); print(fit_tab2)
write.csv(fit_tab2, file.path(OUT_DIR, "01b_fit_indices_with_M3.csv"))
mi <- modindices(fit2, sort. = TRUE, minimum.value = 15)
cat("\nLargest modification indices for M2 (exploratory; do not add paths without theory):\n")
print(head(mi[, c("lhs", "op", "rhs", "mi", "epc")], 10), row.names = FALSE)
write.csv(head(mi[, c("lhs", "op", "rhs", "mi", "epc")], 30), file.path(OUT_DIR, "05b_modification_indices_M2.csv"), row.names = FALSE)

# ---- 3. THE BELIEF CONSTRUCT AND THE "PRODUCTIVITY" LABEL --------------------
# Evidence for the manuscript: what the four belief items correlate with.
comp <- data.frame(lapply(I2, function(v) rowMeans(d2[, v, drop = FALSE])))
cat("\n== 3. Correlations (Spearman) among repaired scores ==\n")
print(round(cor(comp, method = "spearman"), 2))
write.csv(round(cor(comp, method = "spearman"), 3), file.path(OUT_DIR, "06_score_correlations.csv"))

# ---- 4. COMMON-METHOD-VARIANCE BATTERY (retained model M2) ------------------
ALL <- items_of(I2); fac2 <- names(I2)

## 4a. Harman screen + single-factor CFA (screen only)
pc <- polychoric(d2[, ALL], correct = 0)$rho; ev <- eigen(pc)$values
cat("\n== 4a. Harman screen ==\n")
cat(sprintf("First eigenvalue share = %.1f%% (above 50%% = concern); eigenvalues > 1: %d\n",
            100 * ev[1] / sum(ev), sum(ev > 1)))
fit_one <- fit_cfa(paste0("G =~ ", paste(ALL, collapse = " + ")), d2, ALL, "one")
cmp <- rbind(`single factor` = fit_row(fit_one), `M2 (5f)` = fit_row(fit2))
print(cmp[, c("cfi.scaled", "tli.scaled", "rmsea.scaled", "srmr")])
write.csv(cmp, file.path(OUT_DIR, "07_harman_singlefactor_cfa.csv"))

## 4b. CFA common latent factor (unmeasured latent method construct)
# (i) Strict version: one method factor, equal loadings, orthogonal to the traits.
#     Starting value 0.3 is supplied so the optimiser does not stay at zero.
clf_model <- paste0(M2, "\nCLF =~ ", paste0("a*", ALL, collapse = " + "), "\n",
                    paste0("CLF ~~ 0*", fac2, collapse = "\n"))
cat("\n== 4b. Common latent factor ==\n")
f0 <- cfa(clf_model, d2, ordered = ALL, estimator = "WLSMV", std.lv = TRUE, do.fit = FALSE)
pt <- parTable(f0); pt$start[pt$lhs == "CLF" & pt$op == "=~"] <- 0.3
fit_clf <- tryCatch(suppressWarnings(lavaan(pt, data = d2, ordered = ALL, estimator = "WLSMV")),
                    error = function(e) e)
if (inherits(fit_clf, "lavaan") && lavInspect(fit_clf, "converged")) {
  sM <- standardizedSolution(fit_clf); sM <- sM[sM$op == "=~" & sM$lhs == "CLF", ]
  cat(sprintf("(i) Equal-loading CLF: average method variance = %.1f%% (standardized loading = %.3f)\n",
              100 * mean(sM$est.std^2), mean(sM$est.std)))
  print(tryCatch(lavTestLRT(fit2, fit_clf), error = function(e) "LRT not computable"))
}
# (ii) Sensitivity version: free CLF loadings. Method bias implies loadings of ONE sign.
#      Mixed signs mean the factor is absorbing item-content structure (e.g. a
#      thermal/air versus noise/light contrast), which is NOT common-method variance.
free_model <- paste0(M2, "\nCLF =~ ", paste0("start(0.3)*", ALL, collapse = " + "), "\n",
                     paste0("CLF ~~ 0*", fac2, collapse = "\n"))
fit_free <- tryCatch(suppressWarnings(cfa(free_model, d2, ordered = ALL, estimator = "WLSMV", std.lv = TRUE)),
                     error = function(e) e)
if (inherits(fit_free, "lavaan") && lavInspect(fit_free, "converged")) {
  sF <- standardizedSolution(fit_free); sF <- sF[sF$op == "=~" & sF$lhs == "CLF", c("rhs", "est.std")]
  sF$est.std <- round(sF$est.std, 3)
  cat(sprintf("\n(ii) Free-loading CLF: %d positive, %d negative loadings; mean squared loading = %.1f%%\n",
              sum(sF$est.std > 0), sum(sF$est.std < 0), 100 * mean(sF$est.std^2)))
  cat(if (sum(sF$est.std > 0) > 0 && sum(sF$est.std < 0) > 0)
    "Mixed signs: do NOT read this factor as method bias (see comment above).\n"
    else "All loadings share one sign: consistent with a method factor.\n")
  print(sF, row.names = FALSE)
  write.csv(sF, file.path(OUT_DIR, "08_CLF_free_loadings.csv"), row.names = FALSE)
}

## 4c. Lindell-Whitney correlation adjustment
# A marker must be theoretically unrelated to the traits. The training-effect item
# is a post-hoc candidate; it is used ONLY if its largest correlation with a
# construct is below .30. Otherwise the script falls back to the second-best rule
# of Lindell & Whitney (2001): rM = the smallest positive correlation among constructs.
mk   <- d2[[S[["Marker"]]]]
r_mk <- sapply(comp, function(x) cor(x, mk, method = "spearman"))
cat("\n== 4c. Marker correlations with the construct scores ==\n"); print(round(r_mk, 3))
Rraw <- cor(comp); ix <- which(upper.tri(Rraw), arr.ind = TRUE); r <- Rraw[ix]
n <- nrow(comp)
if (max(abs(r_mk)) < .30) {
  rM <- max(abs(r_mk)); rule <- "marker item (largest |r|, conservative)"
} else {
  rM <- min(r[r > 0]); rule <- "smallest positive correlation among constructs (marker rejected: it is substantively related)"
}
radj <- (r - rM) / (1 - rM); tval <- radj * sqrt((n - 3) / (1 - radj^2))
lw <- data.frame(pair = paste(rownames(Rraw)[ix[, 1]], colnames(Rraw)[ix[, 2]], sep = " ~ "),
                 r_raw = round(r, 3), r_adj = round(radj, 3),
                 p_raw = signif(2 * pt(-abs(r * sqrt((n - 2) / (1 - r^2))), n - 2), 3),
                 p_adj = signif(2 * pt(-abs(tval), n - 3), 3), row.names = NULL)
cat(sprintf("Lindell-Whitney adjustment: rM = %.3f from the %s; n = %d\n", rM, rule, n)); print(lw)
write.csv(lw, file.path(OUT_DIR, "09_LindellWhitney.csv"), row.names = FALSE)

## 4d. Full-collinearity VIF (Kock, 2015; above 3.3 = concern)
Rc <- cor(comp)
vif <- data.frame(construct = colnames(Rc), VIF = round(diag(solve(Rc)), 2), row.names = NULL)
cat("\n== 4d. Full-collinearity VIF ==\n"); print(vif)
write.csv(vif, file.path(OUT_DIR, "10_full_collinearity_VIF.csv"), row.names = FALSE)

# ---- 4e. PLOTS (one PDF file with all plots) --------------------------------
pdf_file <- file.path(OUT_DIR, "12_plots.pdf")
grDevices::pdf(pdf_file, width = 10, height = 7, onefile = TRUE)

## Eigenvalues (scree) from the polychoric correlation matrix
k_ev <- min(10, length(ev))
barplot(ev[1:k_ev], names.arg = seq_len(k_ev), col = "#4DA6FF",
        main = "Scree plot of polychoric eigenvalues",
        xlab = "Component", ylab = "Eigenvalue")
abline(h = 1, lty = 2, col = "red")

## Fit indices across the models
fi_cols <- c("cfi.scaled", "tli.scaled", "rmsea.scaled", "srmr")
fi <- as.matrix(fit_tab2[, fi_cols])
barplot(t(fi), beside = TRUE, ylim = c(0, 1),
        col = c("#4DA6FF", "#F4A582", "#80CDC1", "#8073AC")[seq_len(nrow(t(fi)))],
        legend.text = rownames(t(fi)),
        args.legend = list(x = "topright", bty = "n", cex = 0.8),
        main = "Model fit indices (WLSMV, scaled)",
        ylab = "Value")

## Standardized loadings for the repaired 5-factor model (M2)
ld <- loads[loads$model == "M2", ]
barplot(ld$est.std, names.arg = ld$rhs, las = 2, cex.names = 0.7,
        col = as.integer(factor(ld$lhs)),
        main = "Standardized loadings, M2 (repaired 5-factor model)",
        ylab = "Standardized loading")
legend("topright", legend = levels(factor(ld$lhs)),
       fill = seq_along(levels(factor(ld$lhs))), bty = "n", cex = 0.7)

## CR and AVE for M2
ca2 <- cr_ave(fit2)
M_ca <- rbind(CR = ca2$CR, AVE = ca2$AVE)
colnames(M_ca) <- ca2$factor
barplot(M_ca, beside = TRUE, legend.text = rownames(M_ca),
        col = c("#4DA6FF", "#F4A582"), las = 2, cex.names = 0.7,
        ylim = c(0, 1), main = "Composite reliability (CR) and AVE, M2",
        ylab = "Value")
abline(h = 0.7, lty = 2, col = "red")
abline(h = 0.5, lty = 3, col = "darkgreen")

## Lindell-Whitney: raw versus adjusted correlations
plot(lw$r_raw, lw$r_adj, pch = 19, col = "#8073AC",
     xlab = "Raw correlation", ylab = "Adjusted correlation",
     main = "Lindell-Whitney adjustment")
abline(0, 1, lty = 2)
abline(h = 0, v = 0, lty = 3)

## Full-collinearity VIF
bp <- barplot(vif$VIF, names.arg = vif$construct, las = 2, cex.names = 0.7,
              col = "#80CDC1", main = "Full-collinearity VIF (threshold = 3.3)",
              ylab = "VIF")
abline(h = 3.3, lty = 2, col = "red")
text(bp, vif$VIF, labels = vif$VIF, pos = 3, cex = 0.8)

## Free-loading common latent factor loadings (if the model converged)
if (exists("sF") && nrow(sF) > 0) {
  barplot(sF$est.std, names.arg = sF$rhs, las = 2, cex.names = 0.7,
          col = ifelse(sF$est.std >= 0, "#4DA6FF", "#F4A582"),
          main = "Free-loading common latent factor (CLF)",
          ylab = "Standardized loading")
  abline(h = 0, lty = 2)
}

grDevices::dev.off()
cat("\nPlots saved to:", pdf_file, "\n")

# ---- 5. REPAIRED SCORES FOR DOWNSTREAM MODELS --------------------------------
# Use these in regression, mediation and clustering instead of the old MR scores.
scores <- cbind(setNames(comp, paste0(names(comp), "_score")),
                Knowledge = d2[[S[["Knowledge"]]]], Culture = d2[[S[["Culture"]]]])
write.csv(cbind(d2, scores), file.path(OUT_DIR, "11_wave2_with_repaired_scores.csv"), row.names = FALSE)

# ---- 6. TEXT SUMMARY ---------------------------------------------------------
save_summary <- c(
  "SECOND SURVEY: MEASUREMENT REPAIR AND CMV TESTS - SUMMARY",
  paste("Generated:", format(Sys.time())),
  paste("Input data:", normalizePath(DATA_PATH)),
  paste("Rows in file:", n_raw, "| Rows used:", nrow(d2)),
  "",
  "Item descriptives:",
  capture.output(print(round(desc, 2))),
  "",
  "Fit indices:",
  capture.output(print(fit_tab2)),
  "",
  "CR / AVE, M2:",
  capture.output(print(cr_ave(fit2), row.names = FALSE)),
  "",
  "Lindell-Whitney:",
  capture.output(print(lw)),
  "",
  "Full-collinearity VIF:",
  capture.output(print(vif))
)
writeLines(save_summary, file.path(OUT_DIR, "12_summary_results.txt"))

cat("\nDone. Outputs in:", normalizePath(OUT_DIR), "\n")

}, error = function(e) {
  cat("\nERROR:", conditionMessage(e), "\n")
}, finally = {
  while (grDevices::dev.cur() > 1) grDevices::dev.off()
  if (sink.number(type = "output") > 0) sink(type = "output")
  if (isOpen(log_con)) close(log_con)
})
