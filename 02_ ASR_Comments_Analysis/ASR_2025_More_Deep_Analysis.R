# ==============================================================================
# ARCHITECTURAL SCIENCE REVIEW (ASR) — COMPLETE REVISION ANALYSIS PIPELINE
# Manuscript: ASRE-2026-0685
# Purpose: Generate all non-parametric summaries, Spearman rho correlations,
#          construct-level reliability (alpha, omega), lavaan CFA fit indices,
#          Ferguson (2009) effect sizes, and straight-lining audit.
# Seed: 20260921 (matches Methods Section 3.4)
# ==============================================================================

# 1. PACKAGES & SETUP ----------------------------------------------------------
required_pkgs <- c("dplyr", "tidyr", "readr", "psych", "lavaan",
                   "ggplot2", "patchwork", "reshape2")

new_pkgs <- required_pkgs[!(required_pkgs %in% installed.packages()[, "Package"])]
if (length(new_pkgs)) install.packages(new_pkgs)

invisible(lapply(required_pkgs, library, character.only = TRUE))

set.seed(20260921)
out_dir <- "asr_outputs"
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

# ==============================================================================
# 2. USER CONFIGURATION (EDIT THIS BLOCK FOR YOUR REAL CSV FILES)
# ==============================================================================
USE_DEMO_DATA <- TRUE   # Set to FALSE once you add your real CSV file paths below


WAVE1_CSV <- "SRC_Data/First Data Set_Cleaned.csv"  # Expected n = 364
WAVE2_CSV <- "SRC_Data/SecondDataSet-Cleaned-Final-Analyzed.csv"    # Expected n = 219 submitted (211 complete 22-item; 208 shared)
  

# Exact column names for the 13 SHARED Likert items (Waves 1 & 2, 1-5 scale)
sen_items <- c("SEN_AQ", "SEN_TC", "SEN_SQ", "SEN_LQ")
res_items <- c("RES_AQ", "RES_TC", "RES_SQ", "RES_LQ")
tai_items <- c("IMP_AQ", "IMP_TC", "SYM_IMP")         # SYM_IMP = symptom impact item
lsi_items <- c("IMP_SQ", "IMP_LQ")
shared_13 <- c(sen_items, res_items, tai_items, lsi_items)

# Exact column names for the 9 WAVE-2 ONLY Likert items (total 22 items)
att_items  <- c("ATT_AQ", "ATT_TC", "ATT_SQ", "ATT_LQ")
cmb_items  <- c("CMB_TL", "CMB_AN")
extra_w2   <- c("CULT_PREF", "IEQ_INFO", "IEQ_IMPROVE")
wave2_22   <- c(shared_13, att_items, cmb_items, extra_w2)

# ==============================================================================
# 3. DATA LOADING (OR SYNTHETIC SELF-TEST)
# ==============================================================================
generate_demo_data <- function() {
  # Generates realistic correlated 1-5 ordinal data matching study sample sizes
  sim_likert <- function(n, means, sd_val = 1.05) {
    mat <- sapply(means, function(m) {
      x <- round(rnorm(n, mean = m, sd = sd_val))
      pmin(pmax(x, 1), 5)
    })
    as.data.frame(mat)
  }
  w1 <- sim_likert(364, c(3.81, 4.09, 4.14, 4.01,  # SEN
                          2.61, 2.23, 2.44, 2.68,  # RES
                          3.88, 3.86, 3.96,        # TAI + SYM
                          3.56, 3.19))             # LSI
  names(w1) <- shared_13
  
  w2 <- sim_likert(219, c(3.69, 3.85, 3.84, 3.75,  # SEN
                          3.13, 2.99, 3.01, 3.06,  # RES
                          3.70, 3.77, 3.48,        # TAI + SYM
                          3.72, 3.40,              # LSI
                          3.88, 3.99, 3.83, 3.74,  # ATT
                          3.92, 3.75,              # CMB
                          3.75, 3.61, 4.40))       # CULT, INFO, IMPROVE
  names(w2) <- wave2_22
  
  # Inject a few realistic NAs and 5 straight-liners in Wave 2 to test auditing
  w2[1:3, "SYM_IMP"] <- NA
  w2[4:8, wave2_22]  <- 4L
  list(w1 = w1, w2 = w2)
}

if (USE_DEMO_DATA) {
  message("[TEST MODE] Using synthetic demo data (N1=364, N2=219).")
  demo <- generate_demo_data()
  df_w1 <- demo$w1
  df_w2 <- demo$w2
} else {
  message("[LIVE MODE] Reading local CSV files...")
  df_w1 <- readr::read_csv(WAVE1_CSV, show_col_types = FALSE)
  df_w2 <- readr::read_csv(WAVE2_CSV, show_col_types = FALSE)
}

# Ensure numeric 1-5 Likert columns
df_w1[shared_13] <- lapply(df_w1[shared_13], as.numeric)
df_w2[wave2_22]  <- lapply(df_w2[wave2_22], as.numeric)

# ==============================================================================
# 4. AE ITEM 4 & 5: STRAIGHT-LINING & MISSINGNESS AUDIT
# ==============================================================================
audit_straightlining <- function(df, cols, label) {
  complete_idx <- complete.cases(df[, cols])
  df_comp <- df[complete_idx, cols]
  is_uniform <- apply(df_comp, 1, function(r) length(unique(r)) == 1)
  data.frame(
    Dataset = label,
    Total_Submitted = nrow(df),
    Complete_On_Battery = nrow(df_comp),
    Incomplete_Rows = nrow(df) - nrow(df_comp),
    Uniform_StraightLined = sum(is_uniform),
    Uniform_Row_Indices = paste(which(complete_idx)[is_uniform], collapse = ", ")
  )
}

sl_audit <- bind_rows(
  audit_straightlining(df_w1, shared_13, "Wave 1 (13 shared items)"),
  audit_straightlining(df_w2, wave2_22,  "Wave 2 (22 items)"),
  audit_straightlining(df_w2, shared_13, "Wave 2 (13 shared items)")
)
write_csv(sl_audit, file.path(out_dir, "table_straightlining_audit.csv"))
print(sl_audit)

# Create complete-case analytical datasets
w1_clean   <- df_w1 %>% filter(complete.cases(across(all_of(shared_13))))
w2_22_comp <- df_w2 %>% filter(complete.cases(across(all_of(wave2_22))))
w2_13_comp <- df_w2 %>% filter(complete.cases(across(all_of(shared_13))))

pooled <- bind_rows(
  w1_clean %>% select(all_of(shared_13)) %>% mutate(Wave = "2019"),
  w2_13_comp %>% select(all_of(shared_13)) %>% mutate(Wave = "2025")
)

# ==============================================================================
# 5. AE ITEM 10: ITEM-LEVEL MEDIANS, IQRs, MEANS & SDs BY WAVE
# ==============================================================================
summarize_items <- function(df, cols, wave_label) {
  bind_rows(lapply(cols, function(col) {
    x <- df[[col]]
    data.frame(
      Wave = wave_label,
      Item = col,
      n_valid = sum(!is.na(x)),
      n_missing = sum(is.na(x)),
      Median = median(x, na.rm = TRUE),
      Q1 = unname(quantile(x, 0.25, na.rm = TRUE)),
      Q3 = unname(quantile(x, 0.75, na.rm = TRUE)),
      IQR = IQR(x, na.rm = TRUE),
      Mean = round(mean(x, na.rm = TRUE), 2),
      SD = round(sd(x, na.rm = TRUE), 2)
    )
  }))
}

item_summary <- bind_rows(
  summarize_items(df_w1, shared_13, "Wave 1 (2019)"),
  summarize_items(df_w2, wave2_22,  "Wave 2 (2025)")
)
write_csv(item_summary, file.path(out_dir, "table_medians_iqr_by_wave.csv"))

# ==============================================================================
# 6. CONSTRUCT-LEVEL RELIABILITY (ALPHA, OMEGA, SPEARMAN-BROWN) & ITEM COUNTS
# ==============================================================================
calc_construct_rel <- function(df, items, name, dataset_label) {
  sub <- df[, items, drop = FALSE]
  k <- length(items)
  raw_alpha <- if (k >= 2) round(suppressMessages(psych::alpha(sub, check.keys = FALSE))$total$raw_alpha, 3) else NA
  std_alpha <- if (k >= 2) round(suppressMessages(psych::alpha(sub, check.keys = FALSE))$total$std.alpha, 3) else NA
  omega_tot <- if (k >= 3) {
    tryCatch(round(suppressMessages(psych::omega(sub, nfactors = 1, plot = FALSE))$omega.tot, 3),
             error = function(e) NA)
  } else {
    NA # omega undefined for 2-item constructs; use Spearman-Brown
  }
  r_pair <- if (k == 2) round(cor(sub[[1]], sub[[2]], use = "complete.obs"), 3) else NA
  sb_2item <- if (k == 2 && !is.na(r_pair)) round((2 * r_pair) / (1 + r_pair), 3) else NA
  
  data.frame(
    Dataset = dataset_label,
    Construct = name,
    n_items = k,
    Items = paste(items, collapse = ", "),
    Raw_Alpha = raw_alpha,
    Std_Alpha = std_alpha,
    McDonald_Omega_t = omega_tot,
    Spearman_Brown_2item = sb_2item
  )
}

rel_table <- bind_rows(
  # Pooled 4-factor (13 items)
  calc_construct_rel(pooled, sen_items, "SEN", "Pooled (N=572/demo)"),
  calc_construct_rel(pooled, res_items, "RES", "Pooled (N=572/demo)"),
  calc_construct_rel(pooled, tai_items, "TAI", "Pooled (N=572/demo)"),
  calc_construct_rel(pooled, lsi_items, "LSI", "Pooled (N=572/demo)"),
  # Wave 2 6-factor (22 items)
  calc_construct_rel(w2_22_comp, sen_items, "SEN", "Wave 2"),
  calc_construct_rel(w2_22_comp, res_items, "RES", "Wave 2"),
  calc_construct_rel(w2_22_comp, c("IMP_AQ", "IMP_TC", "IEQ_INFO"), "TAI_2", "Wave 2"),
  calc_construct_rel(w2_22_comp, lsi_items, "LSI_2", "Wave 2"),
  calc_construct_rel(w2_22_comp, c(cmb_items, "CULT_PREF"), "CMB", "Wave 2"),
  calc_construct_rel(w2_22_comp, att_items, "ATT", "Wave 2")
)
write_csv(rel_table, file.path(out_dir, "table_construct_reliability.csv"))
print(rel_table)

# ==============================================================================
# 7. LAVAAN CFA FIT INDICES & CONTINUOUS FACTOR SCORES (lavPredict)
# ==============================================================================
mod_pooled <- '
  SEN =~ SEN_AQ + SEN_TC + SEN_SQ + SEN_LQ
  RES =~ RES_AQ + RES_TC + RES_SQ + RES_LQ
  TAI =~ IMP_AQ + IMP_TC + SYM_IMP
  LSI =~ IMP_SQ + IMP_LQ
'

mod_w2 <- '
  SEN   =~ SEN_AQ + SEN_TC + SEN_SQ + SEN_LQ
  RES   =~ RES_AQ + RES_TC + RES_SQ + RES_LQ
  ATT   =~ ATT_AQ + ATT_TC + ATT_SQ + ATT_LQ
  CMB   =~ CMB_TL + CMB_AN + CULT_PREF
  TAI_2 =~ IMP_AQ + IMP_TC + IEQ_INFO
  LSI_2 =~ IMP_SQ + IMP_LQ
'

fit_pooled <- lavaan::cfa(mod_pooled, data = pooled, estimator = "MLR", std.lv = TRUE)
fit_w2     <- lavaan::cfa(mod_w2, data = w2_22_comp, estimator = "MLR", std.lv = TRUE)

extract_fit <- function(fit, label) {
  fm <- lavaan::fitMeasures(fit, c("chisq", "df", "pvalue", "cfi", "tli",
                                   "rmsea", "rmsea.ci.lower", "rmsea.ci.upper", "srmr"))
  data.frame(
    Model = label,
    n = lavaan::nobs(fit),
    ChiSq = round(unname(fm["chisq"]), 2),
    df = unname(fm["df"]),
    p = round(unname(fm["pvalue"]), 4),
    CFI = round(unname(fm["cfi"]), 3),
    TLI = round(unname(fm["tli"]), 3),
    RMSEA = round(unname(fm["rmsea"]), 3),
    RMSEA_90CI = sprintf("[%.3f, %.3f]", fm["rmsea.ci.lower"], fm["rmsea.ci.upper"]),
    SRMR = round(unname(fm["srmr"]), 3)
  )
}

cfa_fit_table <- bind_rows(
  extract_fit(fit_pooled, "Pooled 4-Factor CFA (13 items)"),
  extract_fit(fit_w2,     "Wave 2 6-Factor CFA (22 items)")
)
write_csv(cfa_fit_table, file.path(out_dir, "table_cfa_fit_indices.csv"))
print(cfa_fit_table)

# Factor scores for correlation plots
scores_pooled <- as.data.frame(lavaan::lavPredict(fit_pooled))
scores_w2     <- as.data.frame(lavaan::lavPredict(fit_w2))

# ==============================================================================
# 8. AE ITEMS 10 & 12: SPEARMAN RHO vs. PEARSON R + FERGUSON (2009) BENCHMARKS
# ==============================================================================
ferguson_label <- function(r) {
  ar <- abs(r)
  case_when(
    ar >= 0.80 ~ "Strong (|r|>=0.80)",
    ar >= 0.50 ~ "Moderate (|r|>=0.50)",
    ar >= 0.20 ~ "RMPE / Practical (|r|>=0.20)",
    TRUE       ~ "Below RMPE (<0.20)"
  )
}

corr_compare <- function(df) {
  ct_s <- psych::corr.test(df, method = "spearman", adjust = "holm")
  ct_p <- psych::corr.test(df, method = "pearson",  adjust = "holm")
  vars <- colnames(df)
  res <- list()
  for (i in 1:(length(vars) - 1)) {
    for (j in (i + 1):length(vars)) {
      rho <- ct_s$r[i, j]
      r_p <- ct_p$r[i, j]
      res[[length(res) + 1]] <- data.frame(
        Var1 = vars[i], Var2 = vars[j],
        Spearman_rho = round(rho, 3),
        p_Holm_Spearman = round(ct_s$p[i, j], 4),
        Ferguson_Spearman = ferguson_label(rho),
        Pearson_r = round(r_p, 3),
        p_Holm_Pearson = round(ct_p$p[i, j], 4)
      )
    }
  }
  bind_rows(res)
}

write_csv(corr_compare(scores_pooled), file.path(out_dir, "table_spearman_vs_pearson_pooled.csv"))
write_csv(corr_compare(scores_w2),     file.path(out_dir, "table_spearman_vs_pearson_wave2.csv"))

# ==============================================================================
# 9. PUBLICATION-READY FIGURE 2 REPLACEMENT (SPEARMAN RHO HEATMAP)
# ==============================================================================
plot_spearman_heatmap <- function(df, title_txt) {
  ct <- psych::corr.test(df, method = "spearman", adjust = "holm")
  mat <- ct$r
  pmat <- ct$p
  mat[upper.tri(mat)] <- NA
  m_df <- reshape2::melt(mat, na.rm = TRUE)
  p_df <- reshape2::melt(pmat)
  names(p_df) <- c("Var1", "Var2", "p_holm")
  m_df <- left_join(m_df, p_df, by = c("Var1", "Var2")) %>%
    mutate(
      star = ifelse(Var1 != Var2 & p_holm < 0.05, "*", ""),
      label = sprintf("%.2f%s", value, star)
    )
  
  ggplot(m_df, aes(x = Var2, y = Var1, fill = value)) +
    geom_tile(color = "white", linewidth = 0.6) +
    geom_text(aes(label = label), size = 3.2, color = "black") +
    scale_fill_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B",
                         midpoint = 0, limits = c(-1, 1), name = "Spearman\nrho") +
    theme_minimal(base_size = 10) +
    labs(title = title_txt, x = NULL, y = NULL) +
    theme(axis.text.x = element_text(angle = 30, hjust = 1),
          panel.grid = element_blank(),
          plot.title = element_text(face = "bold", size = 10.5))
}

p_pool <- plot_spearman_heatmap(scores_pooled, paste0("(a) Pooled data (n=", nrow(scores_pooled), ")"))
p_w2   <- plot_spearman_heatmap(scores_w2,     paste0("(b) Wave 2 (n=", nrow(scores_w2), ")"))

fig2 <- p_pool + p_w2 + plot_layout(guides = "collect") & theme(legend.position = "right")
ggsave(file.path(out_dir, "fig_correlations_spearman.pdf"), fig2, width = 10, height = 4.4)

message("DONE. All tables and fig_correlations_spearman.pdf saved to: ", normalizePath(out_dir))