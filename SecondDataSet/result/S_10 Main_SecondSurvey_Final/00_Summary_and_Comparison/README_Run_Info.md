# Second survey - consolidated statistical results

Generated: 2026-12-20 02:07:33  |  R 4.5.2  |  x86_64-pc-linux-gnu
Script: `main_SecondSurvey_Final.r`   |   Mode: FULL

## Data

* **Continuous dataset** (CFA factor scores): N = 9, 6 numeric scores, 17 categorical variables.
* **Ranked dataset** (Likert items): N = 219, 22 numeric items, 17 categorical variables.
* Significance level alpha = 0.05. Holm adjustment is applied within each test family (test x dataset). Seed = 20260921.

## What is in each folder

Every test folder `Txx_<name>/` contains its tables as `.csv` + `.txt` + `.md`, one `*_figures.pdf` with all of that test's figures, `Txx_summary.*` (headline numbers) and `Txx_log.txt`.
This folder (`00_Summary_and_Comparison/`) holds the cross-test tables and `All_Figures_Combined.pdf`.

| Test | Name | Family | Status | Tables | Figure pages | Runtime (s) | Folder |
|---|---|---|---|---|---|---|---|
| T01 | Descriptive statistics | Description | OK | 6 | 264 | 272.3 | `T01_Descriptive_statistics` |
| T02 | Pearson correlation | Association (continuous) | OK | 6 | 2 | 2.5 | `T02_Pearson_correlation` |
| T03 | Multiple linear regression | Regression / model fit | OK | 6 | 23 | 20 | `T03_Multiple_linear_regression` |
| T04 | ANCOVA demographic covariates | Regression / adjusted group effect | OK | 4 | 6 | 10.1 | `T04_ANCOVA_demographic_covariates` |
| T05 | Independent t-test | Group difference (means) | FAILED | 0 | 0 | 1.7 | `T05_Independent_t_test` |
| T06 | Mann-Whitney U | Group difference (ranks / location) | OK | 3 | 88 | 57 | `T06_Mann_Whitney_U` |
| T07 | Kolmogorov-Smirnov two-sample | Group difference (whole distribution) | OK | 3 | 87 | 49.7 | `T07_Kolmogorov_Smirnov_two_sample` |
| T08 | Kruskal-Wallis with post hoc | Group difference (ranks / location, 3+ groups) | OK | 5 | 82 | 92.7 | `T08_Kruskal_Wallis_with_post_hoc` |
| T09 | Levene variance homogeneity | Group difference (variance) | OK | 3 | 36 | 40 | `T09_Levene_variance_homogeneity` |
| T10 | Anderson-Darling k-sample | Group difference (whole distribution) | OK | 3 | 82 | 67.5 | `T10_Anderson_Darling_k_sample` |
| T11 | Chi-square with Fisher fallback | Association (categorical) | OK | 5 | 6 | 8.1 | `T11_Chi_square_with_Fisher_fallback` |
| T12 | Kendall tau-b | Association (ordinal) | OK | 4 | 2 | 4.4 | `T12_Kendall_tau_b` |
| T13 | Goodman-Kruskal gamma | Association (ordinal) | OK | 4 | 2 | 5.3 | `T13_Goodman_Kruskal_gamma` |
| T14 | Ordinal logistic regression | Regression / model fit (ordinal) | OK | 6 | 24 | 64.6 | `T14_Ordinal_logistic_regression` |
| T15 | Stratified regression | Regression / heterogeneity across strata | FAILED | 1 | 0 | 2 | `T15_Stratified_regression` |
| T16 | Response surface methodology | Response surface (model fit) | FAILED | 0 | 0 | 1.9 | `T16_Response_surface_methodology` |
| T17 | K-means cluster analysis | Clustering / structure | FAILED | 0 | 0 | 1.2 | `T17_K_means_cluster_analysis` |
| T18 | Mediation lavaan demographic X | Mediation | OK | 5 | 3 | 451.7 | `T18_Mediation_lavaan_demographic_X` |
| T19 | Mediation numeric X bootstrap | Mediation | FAILED | 0 | 0 | 18 | `T19_Mediation_numeric_X_bootstrap` |
| T20 | Moderation interaction | Moderation (interaction) | OK | 4 | 5 | 13.3 | `T20_Moderation_interaction` |
| T21 | Sensitivity robustness analysis | Robustness | OK | 6 | 9 | 8.8 | `T21_Sensitivity_robustness_analysis` |
| T22 | Thematic analysis | Latent structure | OK | 10 | 7 | 51.3 | `T22_Thematic_analysis` |

## Cross-test tables (this folder)

* `00_Master_Summary_All_Tests` - one row per test and dataset: analyses run, significant (raw / Holm), effect-size metric and its median magnitude, strongest result.
* `00_Comparison_1_Test_Level` - tests side by side, grouped by the kind of question they answer; shows how many findings survive Holm correction.
* `00_Comparison_2_Concordance_<dataset>` - for every outcome x factor: the p-value of every group test (t-test, Mann-Whitney, Kruskal-Wallis, ANCOVA, KS, Anderson-Darling, Levene) with a verdict on whether they agree.
* `00_Comparison_3_*` - test x test agreement (% same decision, Cohen's kappa, Spearman correlation of -log10 p).
* `00_Data_Quality_Flags` - blank strings, label variants and tiny groups that affect interpretation.

## Changes relative to `main_SecondSurvey_Edited_First.r`

1. Ranked sheet: `na.omit()` on every column cut N from 219 to 112 (one free-text column has 103 blanks). Free-text columns are now dropped and each test uses its own complete cases (`RANKED_COMPLETE_CASES_ORIGINAL` restores the old behaviour).
2. Blank strings in the demographic columns are treated as missing (the R6 classes did this silently before; the rewrite makes it explicit).
3. Stratified regression: the outcome was among its own predictors (R2 = 1 by construction). Fixed.
4. Pairwise Mann-Whitney post hoc: the original read a list element that did not exist (table always empty). Now computed, Holm- and Bonferroni-adjusted within each omnibus test.
5. Multiple regression: the column named `R_Squared` held the SSE. Now proper R2 / adjusted R2 / F / p / eta2 / omega2 / AIC / BIC / VIF / residual checks for every outcome x predictor set.
6. t-test: Welch is primary (the original ran a pooled test but described Welch); Student is shown; Cohen's d / Hedges g keep their sign.
7. Sensitivity analysis: `Sensitivity` was both outcome and predictor, and the report referenced an undefined object. Fixed.
8. RSM: canonical eigenvalues were read from a non-existent element (surface type was always N/A). Fixed; stationary points outside the observed range are flagged as extrapolation.
9. Chi-square: adjusted standardized residuals from `chisq.test()$stdres`; the primary p switches to Fisher (Monte-Carlo, B = 10,000) when any expected count < 5; bias-corrected Cramer's V added.
10. Cluster analysis: k-means is fitted once (same seed and algorithm as before: 69 / 81 / 61) and every demographic is compared against the same clusters.
11. Moderation: one interaction model per outcome x predictor x moderator with an omnibus F test (the original repeated each once per mediator and dropped any model that raised a warning).
12. Gamma: the original reported Kendall's p under the name `Gamma_P_Value`; gamma now has its own CI-based z-test.
13. Mann-Whitney, KS, Kruskal-Wallis, Levene and Anderson-Darling now run on both datasets so the comparison tables are like for like.

## Reading the results

* A *test* here is a procedure (Kruskal-Wallis, chi-square, ...). Each block runs every outcome x factor combination of that procedure and reports the whole family together.
* `Significant_Means` in the summaries states what a significant result means for that test (a group difference, a non-zero association, a violated assumption, ...).
* Effect-size metrics differ between tests (d, r, epsilon2, V, R2, ...) and are **not** interchangeable; the master table therefore labels each median effect with that test's own convention (rules of thumb).
* The data are cross-sectional self-reports: associations, mediation and moderation results are statistical, not causal.
* Many demographic groups are tiny (see `00_Data_Quality_Flags` and the `Small_Group_Flag` columns). Results that rest on a group with n < 5 are fragile.
* The T14 items + demographics model, the T15 strata and the T18 contrasts are heavily over-parameterised for their sample sizes; the flags in their tables say so.

