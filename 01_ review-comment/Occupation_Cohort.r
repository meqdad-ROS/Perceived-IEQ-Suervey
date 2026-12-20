# ==============================================================================
# final_cfa_analysis.R  -  CFA factor-score analysis for the reviewer's comment
# Run from this folder ("review-comment"): Rscript "Occupation_Cohort.r"
# Needs: dplyr, car, emmeans (and lavaan if the factor-score file is missing).
# Prints results, saves CSV tables, a PDF of plots and a text console log in
# result/Occupation_Cohort/.
# ==============================================================================
suppressPackageStartupMessages({ library(dplyr); library(car); library(emmeans) })

OUT <- file.path("result", "Occupation_Cohort")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

# Write everything that is printed to the console to a text file as well
log_con <- file(file.path(OUT, "console_log.txt"), open = "wt")
sink(log_con, split = TRUE)

tryCatch({

cat("Run started :", format(Sys.time()), "\n")
cat("Output dir  :", normalizePath(OUT, mustWork = FALSE), "\n\n")

find_existing <- function(paths) {
  for (p in paths) if (file.exists(p)) return(p)
  NULL
}

PATH_RAW <- find_existing(c(
  "BothdataSets/Source_DataSets_/BothDataSetsfull-Cleaned-Cleaned.csv",
  "../BothdataSets/Source_DataSets_/BothDataSetsfull-Cleaned-Cleaned.csv",
  "SRC_Data/BothDataSetsfull-Cleaned-Cleaned.csv",
  "../SRC_Data/BothDataSetsfull-Cleaned-Cleaned.csv"
))
if (is.null(PATH_RAW)) {
  stop("Raw data file not found. Expected BothdataSets/Source_DataSets_/BothDataSetsfull-Cleaned-Cleaned.csv")
}
PATH_FS <- find_existing(c(
  "BothdataSets/Exploratory Factor Analysis/group_BOTH_cfa_factors_input_data.csv",
  "../BothdataSets/Exploratory Factor Analysis/group_BOTH_cfa_factors_input_data.csv"
))
sc <- c("Sensitivity", "Performance", "Th_AQ_Effect", "Li_So_Effect")

# 1. DATA: wave from the Timestamp (two-digit year 19 = Wave 1; everything else = Wave 2)
raw <- read.csv(PATH_RAW, stringsAsFactors = FALSE)

if (!is.null(PATH_FS)) {
  cat("Factor-score file:", PATH_FS, "\n")
  fs <- read.csv(PATH_FS, stringsAsFactors = FALSE)
} else {
  # The factor-score input file is not present in this project copy.
  # Rebuild the same four CFA factor scores from the raw items.
  cat("Factor-score file not found. Rebuilding the four CFA factor scores from raw data...\n")
  if (!requireNamespace("lavaan", quietly = TRUE)) {
    stop("The package 'lavaan' is needed to rebuild the factor scores.")
  }
  suppressPackageStartupMessages(library(lavaan))
  item_cols <- c("AQ.sensitivity", "TC.sensitivity", "SQ.sensitivity", "LQ.sensitivity",
                 "Performance.under.AQ", "Performance.under.TC",
                 "Performance.under.LQ", "Performance.under.SQ",
                 "Effect...AQ", "Effect...TC", "Effect...LQ", "Effect...SQ")
  miss_cols <- setdiff(item_cols, names(raw))
  if (length(miss_cols) > 0) {
    stop("Missing CFA item columns in raw data: ", paste(miss_cols, collapse = ", "))
  }
  cfa_model <- '
    Sensitivity  =~ AQ.sensitivity + TC.sensitivity + SQ.sensitivity + LQ.sensitivity
    Performance  =~ Performance.under.AQ + Performance.under.TC + Performance.under.LQ + Performance.under.SQ
    Th_AQ_Effect =~ Effect...AQ + Effect...TC
    Li_So_Effect =~ Effect...LQ + Effect...SQ
  '
  cfa_fit <- lavaan::cfa(cfa_model, data = raw, estimator = "MLR")
  cat("CFA converged:", lavaan::lavInspect(cfa_fit, "converged"), "\n")
  fs <- as.data.frame(lavaan::lavPredict(cfa_fit))
  fs$Occupation <- raw$Occupation
  fs$Gender     <- raw$Gender
  fs$age        <- raw$age
  fs$Length     <- raw$Length
  fs$Weight     <- raw$Weight
  write.csv(as.data.frame(lavaan::fitMeasures(cfa_fit)),
            file.path(OUT, "cfa_fit_measures.csv"), row.names = TRUE)
}

stopifnot(nrow(raw) == nrow(fs), all(raw$Gender == fs$Gender),
          all(raw$age == fs$age), all(raw$Length == fs$Length))
yr <- sub(".*/(\\d{2}) .*", "\\1", raw$Timestamp)
d <- cbind(fs, wave = factor(ifelse(yr == "19", "Wave 1", "Wave 2")))
d$occ_cat <- tolower(trimws(d$Occupation))
cat("\nWave sizes:\n"); print(table(d$wave))                       # expect 364 and 208
cat("\nOccupation by wave:\n"); tab <- table(d$occ_cat, d$wave); print(tab)   # expect office-work 313 in Wave 1

# 2. COMPOSITION (replaces chi2(5) = 261.6, V = 0.676 in the paper if it differs)
chi <- suppressWarnings(chisq.test(tab))
comp <- data.frame(chi2 = unname(chi$statistic), df = unname(chi$parameter),
                   V = sqrt(unname(chi$statistic) / (sum(tab) * (min(dim(tab)) - 1))))
cat("\nOccupation x wave association:\n"); print(round(comp, 3))
write.csv(as.data.frame(tab), file.path(OUT, "A_occupation_by_wave.csv"), row.names = FALSE)
write.csv(comp, file.path(OUT, "A2_occupation_wave_association.csv"), row.names = FALSE)

# 3. WAVE EFFECTS on the four factor scores (Wave 1 minus Wave 2)  -> paper's t-test paragraph
hedges_g <- function(x, g) {
  x1 <- x[g == "Wave 1"]; x2 <- x[g == "Wave 2"]; n1 <- length(x1); n2 <- length(x2)
  sp <- sqrt(((n1 - 1) * var(x1) + (n2 - 1) * var(x2)) / (n1 + n2 - 2))
  ((mean(x1) - mean(x2)) / sp) * (1 - 3 / (4 * (n1 + n2) - 9))
}
tt <- do.call(rbind, lapply(sc, function(v) {
  tt_v <- t.test(d[[v]] ~ d$wave)
  data.frame(score = v, M_diff = unname(tt_v$estimate[1] - tt_v$estimate[2]),
             t = unname(tt_v$statistic), df = unname(tt_v$parameter),
             p = tt_v$p.value, g = hedges_g(d[[v]], d$wave))
}))
tt$p_holm <- p.adjust(tt$p, "holm")
cat("\nWave effects (Welch t, Hedges g):\n"); print(tt, digits = 3)
write.csv(tt, file.path(OUT, "B_wave_effects.csv"), row.names = FALSE)

# 4. CORE TEST: Office-work vs More-Movement, the two occupations with adequate n in both waves
core <- d %>% filter(occ_cat %in% c("office-work", "more-movement")) %>%
  mutate(occ2 = factor(ifelse(occ_cat == "office-work", "Office", "Mobile"), levels = c("Office", "Mobile")),
         Gender = factor(Gender), age = factor(gsub("[^A-Za-z0-9]+", "_", age)))
cat("\nCore sample:\n"); print(table(core$occ2, core$wave))

core_res <- bind_rows(lapply(sc, function(y) {
  m1 <- lm(as.formula(paste(y, "~ occ2 + wave + Gender + age")), core)
  m2 <- update(m1, . ~ . + occ2:wave)
  t2 <- car::Anova(m1, type = 2); a <- anova(m1, m2)
  pe <- function(k) t2[k, "Sum Sq"] / (t2[k, "Sum Sq"] + t2["Residuals", "Sum Sq"])
  data.frame(outcome = y, occ_F = t2["occ2", "F value"], occ_p = t2["occ2", "Pr(>F)"], occ_pEta2 = pe("occ2"),
             wave_F = t2["wave", "F value"], wave_p = t2["wave", "Pr(>F)"], wave_pEta2 = pe("wave"),
             int_F = a$F[2], int_p = a$`Pr(>F)`[2], df_res = df.residual(m1))
}))
cat("\nOccupation effect adjusted for wave (Office vs Mobile):\n"); print(core_res, digits = 3)
write.csv(core_res, file.path(OUT, "C_core_occupation_adjusted_for_wave.csv"), row.names = FALSE)

contr <- bind_rows(lapply(sc, function(y) {
  m2 <- lm(as.formula(paste(y, "~ occ2 * wave + Gender + age")), core)
  as.data.frame(pairs(emmeans(m2, ~ occ2 | wave))) %>% mutate(outcome = y)
}))
cat("\nOffice minus Mobile within each wave:\n"); print(contr, digits = 3)
write.csv(contr, file.path(OUT, "D_core_contrasts_within_wave.csv"), row.names = FALSE)

# 5. PLOTS (one PDF file with all plots)
pdf_file <- file.path(OUT, "plots.pdf")
grDevices::pdf(pdf_file, width = 9, height = 6, onefile = TRUE)

## 5.1 Wave sizes
wtab <- table(d$wave)
bp <- barplot(as.numeric(wtab), names.arg = names(wtab),
              col = c("#4DA6FF", "#F4A582"), main = "Sample size by wave",
              ylab = "Respondents", ylim = c(0, max(wtab) * 1.15))
text(bp, as.numeric(wtab), labels = as.numeric(wtab), pos = 3)

## 5.2 Occupation by wave (percent within wave)
ptab <- prop.table(tab, margin = 2) * 100
M <- t(ptab)
bp <- barplot(M, beside = TRUE, las = 2, col = c("#4DA6FF", "#F4A582"),
              ylab = "Percent within wave", main = "Occupation by wave",
              args.legend = list(x = "topright", bty = "n", cex = 0.7))
legend("topright", legend = rownames(M), fill = c("#4DA6FF", "#F4A582"), bty = "n", cex = 0.7)

## 5.3 Wave effect sizes (Hedges g)
bp <- barplot(tt$g, names.arg = tt$score, col = "#8073AC",
              main = "Wave 1 minus Wave 2 (Hedges g)", ylab = "Hedges g")
abline(h = 0, lty = 2)
text(bp, tt$g, labels = round(tt$g, 2), pos = ifelse(tt$g >= 0, 3, 1), cex = 0.9)

## 5.4 Occupation and wave effects (partial eta squared)
M2 <- rbind(Occupation = core_res$occ_pEta2, Wave = core_res$wave_pEta2)
colnames(M2) <- core_res$outcome
barplot(M2, beside = TRUE, legend.text = rownames(M2),
        col = c("#4DA6FF", "#F4A582"), ylab = "Partial eta squared",
        main = "Adjusted occupation and wave effects")

## 5.5 Office minus Mobile within each wave with 95% CI
lab <- paste(contr$outcome, contr$wave, sep = " | ")
est <- contr$estimate; se <- contr$SE
lo <- est - stats::qt(0.975, contr$df) * se
hi <- est + stats::qt(0.975, contr$df) * se
bp <- barplot(est, names.arg = lab, las = 2, col = "#80CDC1", cex.names = 0.8,
              ylim = range(c(lo, hi, 0)) * 1.1,
              main = "Office minus Mobile within wave (95% CI)",
              ylab = "Mean difference")
arrows(bp, lo, bp, hi, angle = 90, code = 3, length = 0.05)
abline(h = 0, lty = 2)

grDevices::dev.off()
cat("\nPlots saved to:", pdf_file, "\n")

# 6. TEXT SUMMARY
factor_source <- if (is.null(PATH_FS)) "rebuilt with CFA from raw data" else normalizePath(PATH_FS)
save_summary <- c(
  "OCCUPATION COHORT ANALYSIS - SUMMARY",
  paste("Generated:", format(Sys.time())),
  paste("Raw data:", normalizePath(PATH_RAW)),
  paste("Factor scores:", factor_source),
  "",
  "Wave sizes:",
  capture.output(print(table(d$wave))),
  "",
  "Occupation x wave association:",
  capture.output(print(round(comp, 3))),
  "",
  "Wave effects:",
  capture.output(print(tt, digits = 3)),
  "",
  "Core occupation effects adjusted for wave:",
  capture.output(print(core_res, digits = 3)),
  "",
  "Office minus Mobile within wave:",
  capture.output(print(contr, digits = 3))
)
writeLines(save_summary, file.path(OUT, "summary_results.txt"))
cat("\nDONE. Results saved in", OUT, "\n")

}, error = function(e) {
  cat("\nERROR:", conditionMessage(e), "\n")
}, finally = {
  while (grDevices::dev.cur() > 1) grDevices::dev.off()
  if (sink.number(type = "output") > 0) sink(type = "output")
  if (isOpen(log_con)) close(log_con)
})
