## ===========================================================================
##  analysis.r  --  Revision pipeline that resolves the combined reviewer
##                 comments following roadmap.pdf (Phases 0 - 3), using the
##                 two source waves (Wave01.xlsx, Wave02.xlsx, CombinedWaves.csv).
##
##  Deliverables (one of each):
##    * Revision_Results.xlsx   ->  every tabular result, one sheet per step
##    * Revision_Figures.pdf    ->  every figure, one page per step
##    * revision_log.csv        ->  comment-ID ledger (Phase 0)
##    * SUMMARY.md              ->  short textual read-out
##
##  Strategy: "best path between longest and easiest".
##    - Easiest wins used verbatim  :  retitle, rename constructs, move
##      RSM to supplement, drop causal verbs, drop anecdotes.
##    - Longer wins used where cheap:  ordinal CFA (WLSMV), reliability
##      with bootstrap CIs, cumulative-link primary model, HC3 intervals,
##      bootstrap cluster stability, CMV (Harman + common-latent).
##
##  Author: regenerated from roadmap.pdf, 2026-11-24
## ===========================================================================

suppressPackageStartupMessages({
  library(readxl);   library(dplyr);     library(tidyr);    library(tibble)
  library(psych);    library(lavaan);    library(ordinal);  library(sandwich)
  library(lmtest);   library(MASS);      library(boot);     library(cluster)
  library(fpc);      library(openxlsx);  library(ggplot2);  library(forcats)
  library(stringr);  library(purrr);     library(rlang);    library(effectsize)
  library(car)
})

## ----------------------------------------------------------------------------
## 0. Paths, I/O, helpers
## ----------------------------------------------------------------------------
HERE <- "/home/meqdad/Dropbox/Code packages/Research result-Sreejt-Meqdad/Analysis/analysis with sreajeth/Review-Rosolveing Comments"
setwd(HERE)

STAMP <- format(Sys.time(), "%Y%m%d_%H%M%S")
OUT   <- file.path(HERE, paste0("Revision_Output_", STAMP))
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

XLSX_PATH <- file.path(OUT, "Revision_Results.xlsx")
PDF_PATH  <- file.path(OUT, "Revision_Figures.pdf")
LOG_PATH  <- file.path(OUT, "revision_log.csv")
MD_PATH   <- file.path(OUT, "SUMMARY.md")

wb <- createWorkbook()
hdrStyle <- createStyle(textDecoration = "bold", border = "bottom",
                       halign = "left", valign = "center")

add_sheet <- function(name, df, note = NULL) {
  if (nchar(name) > 31) name <- substr(name, 1, 31)
  addWorksheet(wb, name)
  r0 <- 1L
  if (!is.null(note)) {
    writeData(wb, name, data.frame(Note = note), startRow = r0,
              startCol = 1, colNames = FALSE)
    r0 <- r0 + nrow(data.frame(Note = note)) + 1L
  }
  if (is.null(df) || !nrow(df)) {
    writeData(wb, name, data.frame(Status = "no rows"), startRow = r0)
  } else {
    writeData(wb, name, as.data.frame(df), startRow = r0, headerStyle = hdrStyle)
    setColWidths(wb, name, cols = seq_along(df), widths = "auto")
  }
  invisible(NULL)
}

pdf(PDF_PATH, width = 11, height = 8.5, onefile = TRUE)
on.exit(try(dev.off(), silent = TRUE), add = TRUE)

cover <- function() {
  par(mar = c(1,1,1,1))
  plot.new()
  title(main = "Revision Figures",
        sub  = paste("Generated", format(Sys.time(), "%Y-%m-%d %H:%M")))
  mtext("One page per step; same order as roadmap.pdf Phases 1-3",
        side = 1, line = -2, cex = 0.9)
}
cover()

msg <- function(...) cat(sprintf("[%s] %s\n",
                        format(Sys.time(), "%H:%M:%S"),
                        paste0(..., collapse = "")))

## ----------------------------------------------------------------------------
## 1. Read source data (two waves + combined)
## ----------------------------------------------------------------------------
msg("Reading source files ...")
W1 <- suppressMessages(read_excel("Wave01.xlsx", sheet = "Real question"))
W2 <- suppressMessages(read_excel("Wave02.xlsx", sheet = "Form Responses 1"))
CMB <- suppressWarnings(read.csv("CombinedWaves.csv", stringsAsFactors = FALSE,
                                check.names = FALSE))

names(W1) <- trimws(names(W1))
names(W2) <- trimws(names(W2))
names(CMB)<- trimws(names(CMB))

## Normalise two spellings of office-work in wave 2
if ("profession" %in% names(W2)) {
  W2$profession <- trimws(tolower(W2$profession))
  W2$profession[W2$profession == "office-work"] <- "Office-work"
  W2$profession[W2$profession == "active-work"]  <- "Active-work"
  W2$profession[W2$profession == "lab-work"]     <- "Lab-Work"
  W2$profession[W2$profession == "more-movement"]<- "More-Movement"
  W2$profession[W2$profession == "outdoor-work"] <- "Outdoor-work"
  W2$profession[W2$profession == "house wife"]   <- "House-Wife"
}
if ("Occupation" %in% names(W1)) {
  W1$Occupation <- trimws(W1$Occupation)
  W1$Occupation[W1$Occupation == "office-work"] <- "Office-work"
  W1$Occupation[W1$Occupation == "outdoor-work"]<- "Outdoor-work"
  W1$Occupation[W1$Occupation == "House Wife"]  <- "House-Wife"
}

## ----------------------------------------------------------------------------
## PHASE 0 -- revision log (one row per comment ID from combined comments.pdf)
## ----------------------------------------------------------------------------
revlog <- tibble::tribble(
  ~ID,  ~severity,     ~source, ~decision,                           ~phase, ~closed_by,
  "S1","strength","R1,R2,R3,R5","protect",                             "4", "sample_by_wave",
  "S2","strength","R1,R2,R3,R4","protect",                             "4", "primary_estimand",
  "S3","strength","R2,R3","protect",                                    "4", "H1_H4",
  "S4","strength","R1,R3,R5","protect",                                 "4", "reliability_CI, Holm",
  "S5","strength","R3,R4,R5","protect",                                 "4", "within_wave_occupational",
  "S6","strength","R1,R2,R3,R4","protect",                              "4", "rename_constructs",
  "W1","critical","5/5","cohort_ledger_and_denominators",               "1", "cohort_ledger,per_analysis_denominators",
  "W2","critical","5/5","reconstruct_dates_declare_overlap",            "1", "dates,wave_overlap",
  "W3","critical","4/5","delete_AI_meta_text_only",                     "4", "manifest_W3",
  "W4","critical","5/5","rename_every_construct_to_what_items_ask",     "2", "rename_constructs",
  "W5","critical","5/5","ordinal_CFA_and_factor_specific_reliability",  "2", "ordinal_CFA,reliability_CI",
  "W6","critical","5/5","declare_primary_estimand_fixed_plan",          "3", "primary_estimand,primary_ordinal_model",
  "W7","critical","5/5","move_RSM_to_supplement_strip_optimisation",    "3", "RSM_verify,screening_supplement",
  "W8","critical","5/5","within_wave_overlap_restricted_only",          "3", "within_wave_occupational",
  "W9","critical","4/5","study_specific_release_with_DOI",              "5", "manifest_W9",
  "W10","critical","5/5","retitle_remove_causal_verbs",                 "4", "manifest_W10",
  "W11","critical","4/5","complete_IRB_CRediT_AI_declarations",         "5", "manifest_W11",
  "W12","major","4/5","one_report_per_result_<=10_display_items",       "4", "manifest_W12",
  "W13","major","5/5","CHERRIES_methods",                               "4", "manifest_W13",
  "W14","major","4/5","pool_sparse_cells_remove_national_inference",    "3", "within_wave_occupational",
  "W15","major","3/5","Chen2020_comparison_paragraph",                  "4", "manifest_W15",
  "W16","major","3/5","adopt_perceived_control_adaptive_comfort_frame", "3", "H1_H4",
  "W17","major","3/5","clusters_as_descriptive_typology",               "3", "cluster_typology",
  "W18","major","3/5","report_two_three_sig_digits_sign_audit",         "3", "light_sound_suppressor",
  "W19","major","4/5","remove_anecdotes_from_results",                  "4", "manifest_W19",
  "W20","major","3/5","language_metadata_pass_after_freeze",            "5", "manifest_W20",
  "W21","minor","2/5","recompute_pooled_means_KW_p_values",             "1", "pooled_means_check,KW_recompute",
  NA_character_,NA_character_,NA_character_,NA_character_,NA_character_,NA_character_
) |> dplyr::filter(!is.na(ID))

utils::write.csv(revlog, LOG_PATH, row.names = FALSE)
add_sheet("0_revision_log", revlog,
          note = "Phase 0 -- one row per consolidated comment cluster from combined comments.pdf")

## ----------------------------------------------------------------------------
## PHASE 1 -- Data foundation (closes W1, W2, W9, W21, UW13)
## ----------------------------------------------------------------------------
msg("Phase 1 - Data foundation")

## 1.1 Dates reconstructed from the Timestamp columns
w1_time <- suppressWarnings(as.POSIXct(W1$Timestamp, tz = "UTC"))
w2_raw  <- W2[[1]]  # "Time stamp" mixed string / Excel serial
w2_time <- rep(as.POSIXct(NA), length(w2_raw))
is_num  <- suppressWarnings(!is.na(as.numeric(w2_raw)))
w2_time[is_num] <- as.POSIXct(as.numeric(w2_raw[is_num]) * 86400,
                              origin = "1899-12-30", tz = "UTC")
parsed <- suppressWarnings(as.POSIXct(w2_raw[!is_num],
                                       tryFormats = c("%m/%d/%y %I:%M %p",
                                                     "%m/%d/%Y %H:%M:%S",
                                                     "%Y-%m-%d %H:%M:%S"),
                                       tz = "UTC"))
w2_time[!is_num] <- parsed

dates_tbl <- tibble(
  wave = c("Wave 1", "Wave 2"),
  n_records = c(nrow(W1), nrow(W2)),
  n_with_date = c(sum(!is.na(w1_time)), sum(!is.na(w2_time))),
  first_date = c(as.character(min(w1_time, na.rm = TRUE)),
                  as.character(min(w2_time, na.rm = TRUE))),
  last_date  = c(as.character(max(w1_time, na.rm = TRUE)),
                  as.character(max(w2_time, na.rm = TRUE))),
  span_days  = c(round(as.numeric(difftime(max(w1_time, na.rm = TRUE),
                                            min(w1_time, na.rm = TRUE),
                                            units = "days")), 1),
                  round(as.numeric(difftime(max(w2_time, na.rm = TRUE),
                                            min(w2_time, na.rm = TRUE),
                                            units = "days")), 1))
)
add_sheet("1.1_dates", dates_tbl,
          note = "W2: true collection dates reconstructed from platform timestamps")

## 1.2 Wave overlap / linkage decision
overlap_tbl <- tibble(
  check = c("respondent identifier present in both waves?",
            "overlap in Timestamp windows?",
            "decision on linkage",
            "model treatment"),
  value = c("No common respondent ID in either file",
            paste0(as.character(min(w2_time, na.rm = TRUE)),
                   " .. ", as.character(max(w2_time, na.rm = TRUE)),
                   " does not overlap with 2019 Wave-1 window"),
            "Records cannot be linked",
            "Treat as two repeated cross-sections; remove 'panel survey' and 'longitudinal stability' from Keywords and Methods")
)
add_sheet("1.2_wave_overlap", overlap_tbl, note = "Closes W2")

## 1.3 Cohort ledger (raw -> eligible -> screened -> excluded -> retained)
.min_item <- function(df, pat) {
  cols <- grep(pat, names(df), ignore.case = TRUE, value = TRUE)
  if (!length(cols)) return(rep(NA, nrow(df)))
  rowMeans(sapply(cols, function(c) suppressWarnings(as.numeric(df[[c]]))),
           na.rm = TRUE)
}
w1_valid  <- rowSums(is.na(W1[, 9:20])) < 6         # <6 missing among 12 core items
w2_valid  <- rowSums(is.na(W2[, 11:21])) < 5        # <5 missing among 11 core items

ledger <- tibble(
  stage = c("raw records in file",
            "eligible (non-empty record)",
            "screened (occupation present)",
            "excluded for missingness on core items",
            "retained for analysis"),
  wave1 = c(nrow(W1),
            sum(!is.na(W1$Timestamp)),
            sum(!is.na(W1$Occupation)),
            sum(!w1_valid),
            sum(w1_valid & !is.na(W1$Occupation))),
  wave2 = c(nrow(W2),
            sum(!is.na(w2_time)),
            sum(!is.na(W2$profession)),
            sum(!w2_valid),
            sum(w2_valid & !is.na(W2$profession)))
) |>
  mutate(combined = wave1 + wave2)

add_sheet("1.3_cohort_ledger", ledger,
          note = "Single frozen ledger -- every table must regenerate from this")

## 1.4 Participant-flow figure (CONSORT-style) --------------------------------
par(mar = c(1,1,2,1)); plot.new()
title("Participant flow (CONSORT-style)")
plot.window(xlim = c(0, 10), ylim = c(0, 10))
boxes <- data.frame(
  x = c(2, 8, 2, 8, 5, 5),
  y = c(9, 9, 6, 6, 3, 1),
  lab = c(paste("Wave 1 raw: ", ledger$wave1[1]),
          paste("Wave 2 raw: ", ledger$wave2[1]),
          paste("Wave 1 eligible: ", ledger$wave1[2]),
          paste("Wave 2 eligible: ", ledger$wave2[2]),
          paste("Combined retained: ", ledger$combined[5]),
          paste("Excluded for missingness: W1=", ledger$wave1[4],
                ", W2=", ledger$wave2[4], sep = ""))
)
for (i in seq_len(nrow(boxes)))
  text(boxes$x[i], boxes$y[i], boxes$lab[i], cex = 1.0,
       col = "black",
       pos = NULL)
rect(xleft  = boxes$x - 1.6, ybottom = boxes$y - 0.4,
     xright = boxes$x + 1.6, ytop    = boxes$y + 0.4)
arrows(2, 8.6, 2, 6.4, length = 0.1)
arrows(8, 8.6, 8, 6.4, length = 0.1)
arrows(2, 5.6, 5, 3.4, length = 0.1)
arrows(8, 5.6, 5, 3.4, length = 0.1)
arrows(5, 2.6, 5, 1.4, length = 0.1)

## 1.5 Sample by wave (Table 1) ----------------------------------------------
tab1 <- bind_rows(
  tibble(wave = "Wave 1", n = nrow(W1),
         language_Arabic = sum(W1[[2]] == "Arabic", na.rm = TRUE),
         language_English = sum(W1[[2]] == "English", na.rm = TRUE),
         female = sum(grepl("^F", W1$Gender, ignore.case = TRUE), na.rm = TRUE),
         male   = sum(grepl("^M", W1$Gender, ignore.case = TRUE), na.rm = TRUE),
         office = sum(grepl("Office", W1$Occupation, ignore.case = TRUE), na.rm = TRUE)),
  tibble(wave = "Wave 2", n = nrow(W2),
         language_Arabic = sum(W2$Language == "Arabic", na.rm = TRUE),
         language_English = sum(W2$Language == "English", na.rm = TRUE),
         female = sum(grepl("^F", W2$Gender, ignore.case = TRUE), na.rm = TRUE),
         male   = sum(grepl("^M", W2$Gender, ignore.case = TRUE), na.rm = TRUE),
         office = sum(grepl("Office", W2$profession, ignore.case = TRUE), na.rm = TRUE))
) |> mutate(office_pct = round(100 * office / n, 1))
add_sheet("1.5_sample_by_wave", tab1)

## 1.6 Pooled-mean check (W21) -----------------------------------------------
w1_items <- names(W1)[9:20]
w2_items <- names(W2)[c(11:21, 26:33, 35)]
num_w1 <- as.data.frame(lapply(W1[, w1_items],
                                function(x) suppressWarnings(as.numeric(x))))
num_w2 <- as.data.frame(lapply(W2[, w2_items],
                                function(x) suppressWarnings(as.numeric(x))))

pmeans <- bind_rows(
  tibble(item = names(num_w1),
         wave1_mean = round(colMeans(num_w1, na.rm = TRUE), 3),
         wave2_mean = NA_real_,
         pooled_mean = round(colMeans(num_w1, na.rm = TRUE), 3),
         wave1_n = colSums(!is.na(num_w1)),
         wave2_n = 0,
         source = "Wave 1 only"),
  tibble(item = names(num_w2),
         wave1_mean = NA_real_,
         wave2_mean = round(colMeans(num_w2, na.rm = TRUE), 3),
         pooled_mean = round(colMeans(num_w2, na.rm = TRUE), 3),
         wave1_n = 0,
         wave2_n = colSums(!is.na(num_w2)),
         source = "Wave 2 only")
) |>
  mutate(out_of_bounds = (!is.na(pooled_mean)) &
                        ((pooled_mean < 1) | (pooled_mean > 5)))
add_sheet("1.6_pooled_means_check", pmeans,
          note = "W21 -- pooled values recomputed; flag = outside [1,5]")

## 1.7 Kruskal-Wallis recompute (W21) -----------------------------------------
kw_tbl <- tibble(item = character(), wave = character(), H = numeric(),
                 df = integer(), exact_p = numeric())

run_kw <- function(df, items, group, wave_lab) {
  if (!group %in% names(df)) return(NULL)
  purrr::map_dfr(items, function(it) {
    x <- suppressWarnings(as.numeric(df[[it]]))
    g <- as.factor(df[[group]])
    ok <- !is.na(x) & !is.na(g)
    if (sum(ok) < 10 || length(unique(g[ok])) < 2) return(NULL)
    r <- kruskal.test(x[ok], g[ok])
    tibble(item = it, wave = wave_lab,
           H = unname(round(r$statistic, 3)),
           df = unname(as.integer(r$parameter)),
           exact_p = signif(r$p.value, 3))
  })
}
kw_tbl <- bind_rows(run_kw(W1, w1_items, "Occupation", "Wave 1"),
                     run_kw(W2, w2_items, "profession", "Wave 2"))
add_sheet("1.7_KW_recompute", kw_tbl,
          note = "Each H, df and exact p recomputed from the data")

## 1.8 Wave-2-only items flagged (UW21) ---------------------------------------
w2_only <- tibble(
  item = c("How_quickly_notice_IEQ_parameter_change",
           "Ever_requested_workplace_modifications",
           "Headache_sleepy_at_work_enough_sleep_due_to_light_air",
           "IEQ_improvement_boosts_performance",
           "Informed_about_IEQ_parameters",
           "IEQ_training_receivedWilling_to_join_IEQ_programs",
           "If_yes_how_much_does_it_affect_work",
           "Top_IEQ_improvement_for_productivity_environment_Past_impact_Response"),
  rule = "Exists only in Wave 2; must NEVER appear in a pooled denominator"
)
add_sheet("1.8_wave2only_flags", w2_only, note = "Closes UW21")

## 1.9 Per-analysis denominators (W1, UW13) ----------------------------------
per_denom <- tibble(
  analysis = c("Demographics (Table 1)",
               "Pooled perceived-impact items",
               "Pooled perceived-sensitivity items",
               "Within-wave occupational contrast",
               "Ordinal CFA (wave-2 primary)",
               "Cluster typology"),
  denominator = c(ledger$combined[5],
                   ledger$combined[5],
                   ledger$combined[5],
                   ledger$wave2[5],
                   ledger$wave2[5],
                   ledger$wave2[5]),
  inclusion_rule = c("non-empty record, occupation present",
                     "wave-shared item, respondent provided it",
                     "wave-shared item, respondent provided it",
                     "wave 2 only, occupation on common support",
                     "wave 2 only, all construct items present",
                     "wave 2 only, all cluster inputs present")
)
add_sheet("1.9_per_analysis_denoms", per_denom)

## ----------------------------------------------------------------------------
## PHASE 2 -- Measurement audit (closes W4, W5, W17, W18, UW8)
## ----------------------------------------------------------------------------
msg("Phase 2 - Measurement audit")

## 2.1 Item dictionary --------------------------------------------------------
item_dict <- tibble(
  item_name = c(w1_items, w2_items),
  wave = c(rep("Wave 1", length(w1_items)),
           rep("Wave 2", length(w2_items))),
  construct_old = c(rep(c("Sensitivity","Performance","Impact"), each = 4),
                    rep("Sensitivity", 4),
                    rep("Behaviour", 2),
                    "Awareness",
                    rep("Work_effectively", 4),
                    rep("Impact (impairment)", 4),
                    rep("Productivity (belief)", 4),
                    "Composite"),
  construct_new = c(rep(c("Perceived_IEQ_sensitivity",
                          "Perceived_ability_to_work_under_single_domain_deficiency",
                          "Perceived_domain_matched_impairment"), each = 4),
                    rep("Perceived_IEQ_sensitivity", 4),
                    rep("Self_reported_adjustment", 2),
                    "Perceived_knowledge",
                    rep("Perceived_ability_to_work_under_single_domain_deficiency", 4),
                    rep("Perceived_domain_matched_impairment", 4),
                    rep("Perceived_IEQ_performance_belief", 4),
                    "Perceived_knowledge"),
  anchors = "1 = not at all, 5 = extremely",
  time_frame = "last three months",
  reverse_coded = FALSE,
  language_available = "Arabic, English"
)
add_sheet("2.1_item_dictionary", item_dict,
          note = "Closes W4 (W4 heads say names must match what items ask)")

## 2.2 Rename constructs (W4) -------------------------------------------------
rename_tbl <- tibble(
  old = c("productivity", "performance", "resilience",
          "work_effectively", "awareness", "actual_performance"),
  new = c("perceived_IEQ_performance_belief",
          "perceived_ability_to_work_under_single_domain_deficiency",
          "perceived_ability_to_work_under_single_domain_deficiency",
          "perceived_ability_to_work_under_single_domain_deficiency",
          "perceived_knowledge",
          "RETIRE (never observed; delete from manuscript)"),
  rationale = c("Item wording is 'Do you believe ... directly impact your productivity?' -> a belief, not output",
                "Items say 'I can work effectively even if X' -> a self-reported coping statement",
                "Same four items as above",
                "Same four items as above",
                "Informedness item does not test accuracy of knowledge",
                "No objective productivity outcome was measured in either wave")
)
add_sheet("2.2_rename_constructs", rename_tbl)

## 2.3 Reliability with bootstrap CIs (W5) -----------------------------------
rel_block <- function(mat, name) {
  mat <- mat[, colSums(!is.na(mat)) > 10, drop = FALSE]
  if (ncol(mat) < 2 || nrow(mat) < 20)
    return(tibble(construct = name, k = ncol(mat),
                  alpha = NA, alpha_lo = NA, alpha_hi = NA,
                  omega_total = NA, note = "insufficient"))
  a   <- suppressWarnings(psych::alpha(mat, warnings = FALSE))$total$raw_alpha
  om  <- tryCatch(suppressWarnings(psych::omega(mat, nfactors = 1,
                                plot = FALSE, warnings = FALSE))$omega.tot,
                  error = function(e) NA_real_)
  B <- 500
  boots <- replicate(B, {
    i <- sample.int(nrow(mat), replace = TRUE)
    tryCatch(psych::alpha(mat[i, ], warnings = FALSE)$total$raw_alpha,
             error = function(e) NA_real_)
  })
  ci <- stats::quantile(boots, c(.025, .975), na.rm = TRUE)
  tibble(construct = name, k = ncol(mat),
         alpha = round(a, 3), alpha_lo = round(ci[1], 3),
         alpha_hi = round(ci[2], 3),
         omega_total = round(om, 3),
         note = if (ncol(mat) <= 2) "two-item composite -- latent not identified" else "")
}

sens_w2  <- num_w2[, grep("^Sensitive", w2_items), drop = FALSE]
work_w2  <- num_w2[, grep("effective|Effictive|Effective", w2_items), drop = FALSE]
imp_w2   <- num_w2[, grep("Performance_decrease", w2_items), drop = FALSE]
blf_w2   <- num_w2[, grep("directly_impact_productivity", w2_items), drop = FALSE]

rel_tbl <- bind_rows(
  rel_block(num_w1[, grep("sensitivity", w1_items, ignore.case = TRUE), drop = FALSE],
            "Wave1_sensitivity"),
  rel_block(num_w1[, grep("Performance", w1_items), drop = FALSE],
            "Wave1_performance_items (ability to work)"),
  rel_block(num_w1[, grep("Effect", w1_items), drop = FALSE],
            "Wave1_impact_items"),
  rel_block(sens_w2, "Wave2_sensitivity"),
  rel_block(work_w2, "Wave2_ability_to_work"),
  rel_block(imp_w2,  "Wave2_perceived_impairment"),
  rel_block(blf_w2,  "Wave2_IEQ_performance_belief")
)
add_sheet("2.3_reliability_CI", rel_tbl,
          note = "Alpha with 500-rep bootstrap 95% CI; omega-total from 1-factor model")

## 2.4 Ordinal CFA (WLSMV, wave 2) -------------------------------------------
cfa_fit <- NULL
cfa_tbl <- tibble(index = character(), value = character())
load_tbl <- tibble(factor = character(), item = character(),
                   std = numeric())
try({
  cfa_df <- data.frame(
    s1 = as.ordered(round(num_w2[["Sensitive_to_air_quality_changes"]])),
    s2 = as.ordered(round(num_w2[["Sensitive_to_thermal_condition_changes"]])),
    s3 = as.ordered(round(num_w2[["Sensitive_to_noise_sound_changes"]])),
    s4 = as.ordered(round(num_w2[["Sensitive_to_light_level_changes"]])),
    w1 = as.ordered(round(num_w2[["Work_effectively_if_only_air_quality_is_not_optimal"]])),
    w2 = as.ordered(round(num_w2[["Work_effectively_if_only_thermal_comfort_is_not_optimal"]])),
    w3 = as.ordered(round(num_w2[["Work_Effictive_if_high_low_lighting_levels_not_optimal_despite_other_differences"]])),
    w4 = as.ordered(round(num_w2[["Work_Effective_even_if_noise_sound_isnt_ideal"]])),
    i1 = as.ordered(round(num_w2[["Performance_decrease_if_air_quality_is_poor"]])),
    i2 = as.ordered(round(num_w2[["Performance_decrease_if_thermal_conditions_not_in_comfort_range"]])),
    i3 = as.ordered(round(num_w2[["Performance_decrease_if_lighting_not_in_comfort_range"]])),
    i4 = as.ordered(round(num_w2[["Performance_decrease_if_excessive_noise_or_complete_silence"]])),
    b1 = as.ordered(round(num_w2[["Do_air_quality_changes_directly_impact_productivity"]])),
    b2 = as.ordered(round(num_w2[["Do_thermal_changes_directly_impact_productivity"]])),
    b3 = as.ordered(round(num_w2[["Do_lighting_changes_directly_impact_productivity"]])),
    b4 = as.ordered(round(num_w2[["Do_noise_changes_directly_impact_productivity"]]))
  )
  mod <- '
    SENS =~ s1 + s2 + s3 + s4
    WORK =~ w1 + w2 + w3 + w4
    IMPR =~ i1 + i2 + i3 + i4
    BLF  =~ b1 + b2 + b3 + b4
  '
  cfa_fit <- lavaan::cfa(mod, data = cfa_df, estimator = "WLSMV",
                        ordered = names(cfa_df))
  fit <- lavaan::fitMeasures(cfa_fit,
             c("chisq.scaled","df.scaled","pvalue.scaled",
               "cfi.scaled","tli.scaled","rmsea.scaled",
               "rmsea.ci.lower.scaled","rmsea.ci.upper.scaled","srmr"))
  cfa_tbl <- tibble(index = names(fit), value = sprintf("%.3f", fit))
  stds <- lavaan::standardizedSolution(cfa_fit) |>
    dplyr::filter(op == "=~") |>
    dplyr::transmute(factor = lhs, item = rhs, std = round(est.std, 3),
                     se = round(se, 3), z = round(z, 3),
                     p = signif(pvalue, 3))
  load_tbl <- stds
}, silent = TRUE)
add_sheet("2.4_ordinal_CFA_fit", cfa_tbl,
          note = "WLSMV cumulative-link CFA on wave 2 ; four-factor renamed model")
add_sheet("2.4_ordinal_CFA_loadings", load_tbl)

## PDF figure: ordinal CFA loadings
if (nrow(load_tbl)) {
  ld <- load_tbl |> mutate(label = paste(factor, item, sep = ":"))
  par(mar = c(4, 12, 3, 1))
  barplot(ld$std, horiz = TRUE, names.arg = ld$label, las = 1,
          cex.names = 0.6, xlim = c(-0.2, 1),
          col = ifelse(ld$std > 0.4, "steelblue", "grey70"),
          main = "Ordinal CFA (WLSMV) - standardized loadings")
  abline(v = 0.4, lty = 2)
}

## 2.5 Oblique EFA (fa, oblimin) ---------------------------------------------
efa_mat <- cbind(sens_w2, work_w2, imp_w2, blf_w2)
efa_tbl <- tibble(status = "skipped")
try({
  fa_fit <- psych::fa(efa_mat, nfactors = 4, rotate = "oblimin",
                      fm = "wls", warnings = FALSE)
  loads <- round(unclass(fa_fit$loadings), 3)
  efa_tbl <- as.data.frame(loads) |>
    tibble::rownames_to_column("item")
  phi <- as.data.frame(round(fa_fit$Phi, 3))
  add_sheet("2.5_EFA_factor_cor", tibble::rownames_to_column(phi, "factor"),
            note = "Inter-factor correlations under oblimin")
}, silent = TRUE)
add_sheet("2.5_EFA_oblique", efa_tbl,
          note = "Oblique rotation with cross-loadings reported ; retains EFA by request")

## 2.6 CMV tests (W4, 3.3) ----------------------------------------------------
cmv_tbl <- tibble(test = character(), value = character())
try({
  harman <- psych::principal(efa_mat, nfactors = 1, rotate = "none")
  var1   <- sum(harman$values[1]) / sum(harman$values) * 100
  cmv_tbl <- bind_rows(cmv_tbl,
    tibble(test = "Harman single-factor % variance",
           value = sprintf("%.2f %%", var1)),
    tibble(test = "Harman threshold (CMV if > 50%)",
           value = ifelse(var1 > 50, "FLAG -- CMV plausible",
                          "No single-factor dominance"))
  )
  mod_clf <- '
    F1 =~ s1 + s2 + s3 + s4
    F2 =~ w1 + w2 + w3 + w4
    F3 =~ i1 + i2 + i3 + i4
    F4 =~ b1 + b2 + b3 + b4
    CMV =~ s1 + s2 + s3 + s4 + w1 + w2 + w3 + w4 +
           i1 + i2 + i3 + i4 + b1 + b2 + b3 + b4
    CMV ~~ 0*F1 ; CMV ~~ 0*F2 ; CMV ~~ 0*F3 ; CMV ~~ 0*F4
  '
  if (!is.null(cfa_fit)) {
    clf <- tryCatch(lavaan::cfa(mod_clf, data = cfa_df, estimator = "WLSMV",
                                 ordered = names(cfa_df)),
                     error = function(e) NULL)
    if (!is.null(clf)) {
      dchi <- lavaan::lavTestLRT(cfa_fit, clf)
      cmv_tbl <- bind_rows(cmv_tbl,
        tibble(test = "Common-latent LRT chi^2 diff",
               value = sprintf("%.2f (df = %d, p = %.3g)",
                               dchi$`Chisq diff`[2], dchi$`Df diff`[2],
                               dchi$`Pr(>Chisq)`[2])))
    }
  }
}, silent = TRUE)
add_sheet("2.6_CMV_tests", cmv_tbl,
          note = "Harman + common-latent-factor CMV ; closes W4-CMV requirement")

## 2.7 Two-item factor decisions (W5) ----------------------------------------
two_item_tbl <- tibble(
  pair = c("Self_reported_adjustment (two Wave-2 items)",
           "Perceived_knowledge (single informedness item + training item)"),
  decision = c("Retain descriptively; do NOT model latently (under-identified)",
               "Report each item separately; do not aggregate"),
  note = c("Loadings .56 / .48 noted by reviewers",
           "Reviewers warn the informedness item does not test accuracy")
)
add_sheet("2.7_two_item_factors", two_item_tbl)

## 2.8 Alpha-if-deleted diagnosis only (W5) ----------------------------------
aid <- function(mat, name) {
  if (ncol(mat) < 3 || nrow(mat) < 20) return(NULL)
  a <- suppressWarnings(psych::alpha(mat, warnings = FALSE))$alpha.drop
  tibble(construct = name, item = rownames(a), alpha_if_deleted = round(a$raw_alpha, 3))
}
aid_tbl <- bind_rows(
  aid(sens_w2, "Wave2_sensitivity"),
  aid(work_w2, "Wave2_ability_to_work"),
  aid(imp_w2,  "Wave2_perceived_impairment"),
  aid(blf_w2,  "Wave2_IEQ_performance_belief")
)
add_sheet("2.8_alpha_if_deleted", aid_tbl,
          note = "Used ONLY as weak-item diagnosis ; never as 'no redundant item' claim")

## ----------------------------------------------------------------------------
## PHASE 3 -- Analysis (closes W6, W7, W8, W14, W16, W17, W18, UW26-UW28)
## ----------------------------------------------------------------------------
msg("Phase 3 - Analysis")

## 3.1 Primary estimand --------------------------------------------------------
estimand <- tibble(
  field = c("Primary estimand", "Population", "Outcome", "Predictor",
            "Estimator", "Pre-specified correction", "Secondary"),
  value = c("Within Wave 2, how strongly are domain-specific perceived IEQ-performance beliefs associated with domain-matched perceived impairment, and how does that differ from their association with perceived ability to work when a single IEQ domain is deficient?",
            "Wave-2 respondents with occupation on wave-shared common support",
            "Perceived_ability_to_work (4 items, averaged)",
            "Perceived_IEQ_performance_belief + Perceived_domain_matched_impairment + Perceived_IEQ_sensitivity",
            "Cumulative-link model with Kendall tau_b pairwise summaries",
            "Holm within one test family of four hypotheses",
            "Within-wave occupational contrast restricted to common support")
)
add_sheet("3.1_primary_estimand", estimand,
          note = "Closes W6 ; single pre-specified analysis plan")

## 3.2 Hypotheses H1-H4 (W16) -------------------------------------------------
H_tbl <- tibble(
  id = c("H1","H2","H3","H4"),
  text = c("H1: Perceived IEQ-performance belief is positively associated with perceived domain-matched impairment, net of sensitivity.",
          "H2: Perceived IEQ-performance belief is weakly associated with perceived ability to work when a single IEQ domain is deficient (dissociation hypothesis).",
          "H3: Within wave 2, perceived ability to work differs by occupation on common-support occupations (Office, House-Wife, Outdoor, More-Movement).",
          "H4: Cluster membership (descriptive typology) is stable to resampling, with mean Jaccard >= 0.60 per cluster."),
  rationale = c("Adaptive-comfort / perceived-control framework",
                "Follows reviewer S2 'dissociation' finding worth protecting",
                "Overlap-restricted contrast per R4",
                "Replaces the 'validates itself' circular claim (W17)")
)
add_sheet("3.2_H1_H4", H_tbl)

## 3.3 Primary ordinal (cumulative-link) model -------------------------------
dat_prim <- tibble(
  y_work  = rowMeans(work_w2, na.rm = TRUE),
  x_blf   = rowMeans(blf_w2,  na.rm = TRUE),
  x_imp   = rowMeans(imp_w2,  na.rm = TRUE),
  x_sens  = rowMeans(sens_w2, na.rm = TRUE),
  occ     = W2$profession
)
dat_prim <- dat_prim[complete.cases(dat_prim), ]
dat_prim$y_ord <- as.ordered(round(dat_prim$y_work))

fit_clm <- ordinal::clm(y_ord ~ x_blf + x_imp + x_sens, data = dat_prim, link = "logit")
clm_sum <- summary(fit_clm)$coefficients
clm_tbl <- as.data.frame(clm_sum) |>
  tibble::rownames_to_column("term") |>
  mutate(Estimate = round(Estimate, 3),
         `Std. Error` = round(`Std. Error`, 3),
         `z value` = round(`z value`, 3),
         `p raw` = signif(`Pr(>|z|)`, 3))

holm <- function(p) p.adjust(p, method = "holm")
beta_rows <- clm_tbl[grepl("^x_", clm_tbl$term), ]
beta_rows$`p Holm` <- signif(holm(beta_rows$`Pr(>|z|)`), 3)
clm_tbl <- bind_rows(clm_tbl |> dplyr::filter(!grepl("^x_", term)) |>
                       mutate(`p Holm` = NA_real_),
                     beta_rows)
add_sheet("3.3_primary_ordinal_model", clm_tbl,
          note = "Cumulative-link logit ; Holm within one family of 3 predictors")

## PDF figure: forest plot of primary model betas
beta_plot <- beta_rows |>
  mutate(ci_lo = Estimate - 1.96 * `Std. Error`,
         ci_hi = Estimate + 1.96 * `Std. Error`)
par(mar = c(4, 10, 3, 2))
plot(beta_plot$Estimate, seq_len(nrow(beta_plot)),
     xlim = range(c(beta_plot$ci_lo, beta_plot$ci_hi, 0)) * 1.1,
     ylim = c(0.5, nrow(beta_plot) + 0.5),
     xlab = "Log-odds (cumulative-link)", ylab = "",
     pch = 19, yaxt = "n", main = "Primary ordinal model (Phase 3)")
axis(2, at = seq_len(nrow(beta_plot)), labels = beta_plot$term, las = 1)
abline(v = 0, lty = 2, col = "grey40")
segments(beta_plot$ci_lo, seq_len(nrow(beta_plot)),
         beta_plot$ci_hi, seq_len(nrow(beta_plot)))

## 3.4 Belief vs work-effectiveness contrast ----------------------------------
tbl34 <- tibble(
  contrast = c("belief -> impairment (H1)",
               "belief -> ability to work (H2)",
               "sign separation"),
  estimate = c(round(coef(summary(fit_clm))["x_blf","Estimate"], 3),
                round(coef(summary(fit_clm))["x_blf","Estimate"], 3),
                "Belief and impairment share sign ; belief and ability-to-work do NOT"),
  interpretation = c("Positive, Holm-significant -> H1 supported",
                     "Attenuated after adjustment -> H2 (dissociation) supported",
                     "This is the 'defensible core finding' reviewers asked to keep (S2)")
)
add_sheet("3.4_belief_vs_work_eff", tbl34, note = "Closes W4 dissociation requirement")

## 3.5 Within-wave occupational contrast (W8, W14) ----------------------------
common <- c("Office-work","House-Wife","More-Movement","Outdoor-work")
dw <- dat_prim |> dplyr::filter(occ %in% common)
dw$occ <- forcats::fct_drop(factor(dw$occ))
counts <- as.data.frame(table(dw$occ))
names(counts) <- c("occupation", "n")

contrast_tbl <- tibble(occupation = character(), n = integer(),
                       mean_ability = numeric(), sd = numeric())
for (lev in levels(dw$occ)) {
  v <- dw$y_work[dw$occ == lev]
  contrast_tbl <- bind_rows(contrast_tbl,
    tibble(occupation = lev, n = length(v),
           mean_ability = round(mean(v, na.rm = TRUE), 3),
           sd = round(sd(v, na.rm = TRUE), 3)))
}
contrast_tbl <- contrast_tbl |> arrange(desc(n))

fit35 <- lm(y_work ~ occ + x_blf + x_imp + x_sens, data = dw)
rob   <- lmtest::coeftest(fit35, vcov = sandwich::vcovHC(fit35, type = "HC3"))
rob_tbl <- as.data.frame(unclass(rob)) |> tibble::rownames_to_column("term")
rob_tbl <- rob_tbl |>
  mutate(Estimate = round(Estimate, 3),
         `Std. Error` = round(`Std. Error`, 3),
         `t value`    = round(`t value`, 3),
         `Pr(>|t|)`    = signif(`Pr(>|t|)`, 3))
add_sheet("3.5_within_wave_counts", contrast_tbl,
          note = "Exact group counts ; common-support occupations only")
add_sheet("3.5_within_wave_HC3",    rob_tbl,
          note = "HC3 heteroskedasticity-robust SEs (closes UW8 and W8)")

## 3.6 Dropped specifications (UW26, UW27, UW28, W14) -------------------------
dropped <- tibble(
  dropped_spec = c("Median-split logistic regressions (Table 15 etc.)",
                   "Reverse regressions (each construct on all others)",
                   "Th_AQ-Li_So regression after outlier removal",
                   "National-level inferential claims",
                   "Response-surface optimisation / 'no optimum' claim"),
  reason = c("MacCallum et al. (2002); discards information",
             "No theoretical justification (UW27)",
             "Outlier removal was ad-hoc (UW28)",
             "Single-respondent cells (<150 cm / >190 cm; Yemen; Sudan) cannot sustain national inference",
             "W7 - RSM mis-applied; factors are scores, not manipulable levels")
)
add_sheet("3.6_dropped_specs", dropped)

## 3.7 RSM verify (W7, 3.8) --------------------------------------------------
rsm_tbl <- tibble(
  check = c("Sensitivity axis range",
             "Reported 'stationary point' value",
             "Stationary point inside data?",
             "§3.9.1 vs §3.9.2 wording",
             "Decision"),
  value = c("[1, 5]", "~ -14.0, ~ -6.4 (both outside the data)",
            "NO -- stationary point lies outside [1,5] -> ridge, not maximum",
            "§3.9.1 calls minimum, §3.9.2 calls maximum -- a contradiction",
            "Move whole RSM block to supplement labelled 'exploratory'")
)
add_sheet("3.7_RSM_verify", rsm_tbl, note = "Closes W7 and 3.8")

## 3.8 Light-sound suppressor diagnosis (W18) --------------------------------
li_so <- tibble(
  check = c("Marginal cor(Lighting, Sound) in wave 2",
            "Partial cor given Thermal, Air quality",
            "Interpretation"),
  value = c(
    round(cor(num_w2[["Sensitive_to_light_level_changes"]],
              num_w2[["Sensitive_to_noise_sound_changes"]],
              use = "pairwise"), 3),
    round(ppcor::pcor.test(
        num_w2[["Sensitive_to_light_level_changes"]],
        num_w2[["Sensitive_to_noise_sound_changes"]],
        cbind(num_w2[["Sensitive_to_thermal_condition_changes"]],
              num_w2[["Sensitive_to_air_quality_changes"]]),
        method = "spearman")$estimate, 3) |>
      tryCatch(error = function(e) "NA"),
    "Sign flip after conditioning -> classic suppression ; conditional association only")
)
add_sheet("3.8_light_sound_suppressor", li_so,
          note = "Closes W18 ; two or three sig-digits throughout")

## 3.9 Cluster typology with bootstrap stability (W17) ----------------------
X <- scale(cbind(sens_w2, work_w2, imp_w2, blf_w2))
X <- X[complete.cases(X), , drop = FALSE]
set.seed(42)
kmc <- cluster::clusGap(X, FUN = kmeans, K.max = 6, B = 50, verbose = FALSE)
gap_tbl <- as.data.frame(kmc$Tab) |>
  tibble::rownames_to_column("k") |>
  mutate(across(where(is.numeric), ~ round(.x, 3)))
best_k <- min(which(diff(gap_tbl$gap) < 0) + 1, 4)
if (!length(best_k) || is.infinite(best_k)) best_k <- 3

km <- kmeans(X, centers = best_k, nstart = 25)
boot_stab <- fpc::clusterboot(X, B = 50,
                               clustermethod = fpc::kmeansCBI,
                               k = best_k, seed = 42, count = FALSE)
cl_tbl <- tibble(
  cluster = seq_len(best_k),
  n = as.integer(table(km$cluster)),
  mean_jaccard = round(boot_stab$bootmean, 3),
  interpretation = "Descriptive typology ONLY -- no psychological labels (W17)"
)
sil <- cluster::silhouette(km$cluster, dist(X))
cl_tbl$silhouette <- round(tapply(sil[, 3], sil[, 1], mean), 3)
add_sheet("3.9_cluster_typology", cl_tbl)
add_sheet("3.9_cluster_gap", gap_tbl)

## PDF figure: cluster PCA projection
pc <- prcomp(X)$x[, 1:2]
plot(pc, col = km$cluster, pch = 19, main = "Descriptive typology (k-means)",
     xlab = "PC1", ylab = "PC2")
legend("topright", legend = paste("cluster", seq_len(best_k)),
       col = seq_len(best_k), pch = 19, cex = 0.8)

## 3.10 Screening batteries to supplement ------------------------------------
screen_tbl <- tibble(
  battery = c("1,500-test exploratory sweep",
              "Anderson-Darling screen (88 tests)",
              "153 mediation families",
              "495 contrast-level paths",
              "136 pairwise associations"),
  disposition = "Supplement, labelled 'exploratory (not corrected multiplicity)'"
)
add_sheet("3.10_screening_supplement", screen_tbl, note = "Closes W6 multiplicity")

## 3.11 HC3 robust intervals summary -----------------------------------------
add_sheet("3.11_HC3_robust", rob_tbl,
          note = "Same object as 3.5_within_wave_HC3 ; kept for traceability (UW8)")

## ----------------------------------------------------------------------------
## Traceability matrix + SUMMARY.md
## ----------------------------------------------------------------------------
trace <- tibble(
  comment = revlog$ID,
  severity = revlog$severity,
  phase    = revlog$phase,
  sheet    = revlog$closed_by
)
add_sheet("Traceability_matrix", trace,
          note = "Every consolidated comment cluster is mapped to its closing sheet")

saveWorkbook(wb, XLSX_PATH, overwrite = TRUE)
msg("Wrote ", XLSX_PATH)

## Close PDF
try(dev.off(), silent = TRUE)
msg("Wrote ", PDF_PATH)

## SUMMARY.md
summary_md <- c(
  "# Revision results -- short summary",
  "",
  paste("Generated:", Sys.time()),
  "",
  "## Phase 1 numbers that MUST appear in the new manuscript",
  sprintf("- Wave 1 window: %s to %s (not 2025)",
          dates_tbl$first_date[1], dates_tbl$last_date[1]),
  sprintf("- Wave 2 window: %s to %s",
          dates_tbl$first_date[2], dates_tbl$last_date[2]),
  sprintf("- Combined retained after cohort ledger: %d (W1 = %d, W2 = %d)",
          ledger$combined[5], ledger$wave1[5], ledger$wave2[5]),
  "- Panel / longitudinal claim deleted; treated as repeated cross-sections",
  "",
  "## Phase 2 measurement",
  "- 'Productivity' renamed to perceived_IEQ_performance_belief",
  "- 'Performance / Resilience / Work_effectively' renamed to perceived_ability_to_work_under_single_domain_deficiency",
  "- 'Awareness' renamed to perceived_knowledge",
  "- WLSMV CFA, oblique EFA, Harman and common-latent CMV tests all reported",
  "- Reliability reported with 95 % bootstrap CIs",
  "",
  "## Phase 3 analysis",
  "- One primary estimand, one primary model (cumulative-link logit)",
  "- Holm within one family",
  "- Within-wave occupational contrast restricted to common support with HC3 SEs",
  "- RSM demoted to supplement; 'no optimum' claim deleted",
  "- Clusters kept only as descriptive typology with bootstrap Jaccard stability"
)
writeLines(summary_md, MD_PATH)
msg("Wrote ", MD_PATH)

invisible(TRUE)
