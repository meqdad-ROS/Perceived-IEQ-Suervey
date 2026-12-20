### 00 - Master summary (compact view)

| Test_ID | Test_Name | Dataset | Component | N_Analyses | N_Significant_Raw | N_Significant_Holm | Pct_Significant_Raw | Pct_Significant_Holm | Effect_Size_Metric | Median_Abs_Effect | Median_Effect_Magnitude | Status |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| T01 | Descriptive statistics | Continuous | Univariate description and Shapiro-Wilk normality test of every numer… |     6 |     1 | 0 |  16.7 | 0 | \|Skewness\| | 0.7418 | Moderate skew | OK |
| T01 | Descriptive statistics | Ranked | Univariate description and Shapiro-Wilk normality test of every numer… |    22 |    22 |    22 |   100 |   100 | \|Skewness\| | 0.5824 | Moderate skew | OK |
| T02 | Pearson correlation | Continuous | Linear association between every pair of continuous factor scores |    15 |     9 |     6 |    60 |    40 | r (Pearson) | 0.6922 | Large | OK |
| T03 | Multiple linear regression | Continuous | Overall F-test of every OLS model (simple, 2-, 3-predictor and full) |   156 |   109 |    23 |  69.9 |  14.7 | R2 (= eta2) | 0.8917 | Large | OK |
| T04 | ANCOVA demographic covariates | Continuous | Adjusted main effect of each demographic covariate (nested F-test) |   102 |     2 | 0 |     2 | 0 | partial eta2 | 0.7776 | Large | OK |
| T04 | ANCOVA demographic covariates | Continuous | Predictor x demographic interaction (nested F-test) |    12 | 0 | 0 | 0 | 0 | Delta R2 (interaction) | 0.0005 | Negligible | OK |
| T05 | Independent t-test | NA | NA | NA | NA | NA | NA | NA | NA | NA | NA | FAILED |
| T06 | Mann-Whitney U | Continuous | Distribution shift between two groups (rank-based) |    42 |     1 | 0 |   2.4 | 0 | Rank-biserial r (signed; abs. value summarised) |   0.5 | Large | OK |
| T06 | Mann-Whitney U | Ranked | Distribution shift between two groups (rank-based) |    44 |     6 |     2 |  13.6 |   4.5 | Rank-biserial r (signed; abs. value summarised) | 0.0895 | Negligible | OK |
| T07 | Kolmogorov-Smirnov two-sample | Continuous | Whole-distribution difference between two groups |    42 |     1 | 0 |   2.4 | 0 | KS D (0-1) | 0.6667 | NA | OK |
| T07 | Kolmogorov-Smirnov two-sample | Ranked | Whole-distribution difference between two groups |    44 |     8 |     3 |  18.2 |   6.8 | KS D (0-1) | 0.0955 | NA | OK |
| T08 | Kruskal-Wallis with post hoc | Continuous | Omnibus difference across >= 3 groups |    60 |     3 | 0 |     5 | 0 | epsilon-squared | 0.4568 | Large | OK |
| T08 | Kruskal-Wallis with post hoc | Ranked | Omnibus difference across >= 3 groups |   330 |    82 |     7 |  24.8 |   2.1 | epsilon-squared | 0.0238 | Small | OK |
| T08 | Kruskal-Wallis with post hoc | Continuous | Pairwise Mann-Whitney post hoc |     9 | 0 | 0 | 0 | 0 | Rank-biserial r (abs.) |     1 | Large | OK |
| T08 | Kruskal-Wallis with post hoc | Ranked | Pairwise Mann-Whitney post hoc |   462 |   177 |    92 |  38.3 |  19.9 | Rank-biserial r (abs.) | 0.2356 | Small | OK |
| T09 | Levene variance homogeneity | Continuous | Equality of variances across groups |   102 |     5 | 0 |   4.9 | 0 | Max/min group SD ratio | NA | NA | OK |
| T09 | Levene variance homogeneity | Ranked | Equality of variances across groups |   374 |    29 | 0 |   7.8 | 0 | Max/min group SD ratio | 1.269 | NA | OK |
| T10 | Anderson-Darling k-sample | Continuous | Equality of whole distributions across groups |    84 |    10 | 0 |  11.9 | 0 | Standardized AD statistic (T.AD) | 0.7632 | NA | OK |
| T10 | Anderson-Darling k-sample | Ranked | Equality of whole distributions across groups |   374 |   136 |    22 |  36.4 |   5.9 | Standardized AD statistic (T.AD) |  1.31 | NA | OK |
| T11 | Chi-square with Fisher fallback | Continuous | Association between every pair of categorical variables |   136 |     4 | 0 |   2.9 | 0 | Cramer's V |   0.5 | Strong | OK |
| T12 | Kendall tau-b | Ranked | Monotone association between every pair of ranked items |   231 |   165 |   134 |  71.4 |    58 | Kendall tau-b | 0.2376 | Weak | OK |
| T13 | Goodman-Kruskal gamma | Ranked | Ordinal association (gamma) between every pair of ranked items |   231 |   164 |   134 |    71 |    58 | Goodman-Kruskal gamma | 0.3235 | Moderate | OK |
| T14 | Ordinal logistic regression | Ranked | Likelihood-ratio test of each single predictor on each ranked item (p… |   668 |   327 |   172 |    49 |  25.7 | McFadden R2 | 0.0121 | Negligible | OK |
| T14 | Ordinal logistic regression | Ranked | Global likelihood-ratio test of the multivariable model (screened num… |    22 |    21 |    21 |  95.5 |  95.5 | McFadden R2 | 0.251 | Medium | OK |
| T14 | Ordinal logistic regression | Ranked | Global likelihood-ratio test of the multivariable model (items + demo… |     2 |     2 |     2 |   100 |   100 | McFadden R2 | 0.2318 | Medium | OK |
| T15 | Stratified regression | NA | NA | NA | NA | NA | NA | NA | NA | NA | NA | FAILED |
| T16 | Response surface methodology | NA | NA | NA | NA | NA | NA | NA | NA | NA | NA | FAILED |
| T17 | K-means cluster analysis | NA | NA | NA | NA | NA | NA | NA | NA | NA | NA | FAILED |
| T18 | Mediation lavaan demographic X | Continuous | Indirect effect (demographic -> mediator -> outcome), bootstrap CI (r… |   297 |    46 |     1 |  15.5 |   0.3 | Indirect effect a*b (z-score units) | 0.5497 | NA | OK |
| T19 | Mediation numeric X bootstrap | NA | NA | NA | NA | NA | NA | NA | NA | NA | NA | FAILED |
| T20 | Moderation interaction | Continuous | Predictor x moderator interaction (nested F-test) |    88 |     4 | 0 |   4.5 | 0 | Delta R2 (interaction) | 0.0228 | Small | OK |
| T21 | Sensitivity robustness analysis | Continuous | Does any alternative scenario (outlier removal / missing-data method)… |     9 |     3 | NA |  33.3 | NA | \|Delta R2\| vs original model | 0 | Negligible | OK |
| T21 | Sensitivity robustness analysis | Continuous | Regression assumption checks (normality of residuals, homoscedasticit… |     6 |     1 | NA |  16.7 | NA | NA | NA | NA | OK |
| T22 | Thematic analysis | Continuous | Suitability for factor analysis (Bartlett) and agreement between EFA … |     1 |     1 | NA |   100 | NA | Adjusted Rand Index (EFA vs clustering) | 0 | NA | OK |
| T22 | Thematic analysis | Ranked | Suitability for factor analysis (Bartlett) and agreement between EFA … |     1 |     1 | NA |   100 | NA | Adjusted Rand Index (EFA vs clustering) | 0.8972 | NA | OK |

