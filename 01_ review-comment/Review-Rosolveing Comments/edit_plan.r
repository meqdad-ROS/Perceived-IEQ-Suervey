## ===========================================================================
##  edit_plan.r  --  Line-by-line / paragraph-by-paragraph / section-by-section
##                   edit plan for Origenal_Paper.pdf, written against the
##                   roadmap.pdf phases 0 -> 5 and the combined comments.pdf.
##
##  Deliverables (one of each):
##    * Edit_Plan.xlsx    ->  one workbook, one sheet per paper section
##    * Edit_Plan.pdf     ->  one page per section, tables rendered as pages
##
##  Columns in every edit sheet:
##      row | section | page | lines | paragraph | action
##          | original_text | new_text | rationale | closes
##
##  Anchor map (section / page / line) was built against the version of
##  Origenal_Paper.pdf extracted by `pdftotext -layout`; pagination is
##  the "Page NN of 84" label in the footer.
##
##  Author: generated after running analysis.r ; 2026-11-24
## ===========================================================================

suppressPackageStartupMessages({
  library(dplyr);     library(tidyr);    library(tibble)
  library(openxlsx);  library(stringr);  library(gridExtra); library(grid)
})

HERE <- "/home/meqdad/Dropbox/Code packages/Research result-Sreejt-Meqdad/Analysis/analysis with sreajeth/Review-Rosolveing Comments"
setwd(HERE)

STAMP <- format(Sys.time(), "%Y%m%d_%H%M%S")
OUT   <- file.path(HERE, paste0("Edit_Plan_", STAMP))
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
XLSX  <- file.path(OUT, "Edit_Plan.xlsx")
PDF   <- file.path(OUT, "Edit_Plan.pdf")

e <- function(section, page, lines, paragraph, action, original, new, rationale, closes) {
  tibble(section    = section,
         page       = as.character(page),
         lines      = as.character(lines),
         paragraph  = as.character(paragraph),
         action     = action,
         original_text = original,
         new_text      = new,
         rationale     = rationale,
         closes        = closes)
}

## ---------------------------------------------------------------------------
## 0. Overview sheet
## ---------------------------------------------------------------------------
overview <- tibble::tribble(
  ~field, ~value,
  "Source manuscript",   "Origenal_Paper.pdf (84 pages)",
  "Target journal",      "Journal of Building Engineering (JOBE) [roadmap 3.2]",
  "New paper length",    "8,000-9,000 words, <=10 display items [roadmap Phase 4]",
  "Strategic decision",  "Not a revision of the 84-page file; a NEW short manuscript on the same verified dataset. Freeze current PDF as archive_v1.",
  "Priority bands",      "Band 1 do-first unavoidable | Band 2 cheap and decisive | Band 3 structural | Band 4 compliance | Band 5 cosmetic",
  "Effort scale",        "S = up to 1 day, M = 2-3 days, L = 4-7 days",
  "Action legend",       "DELETE | REPLACE | ADD | RENAME | MOVE | KEEP | VERIFY",
  "How to use",          "Open Edit_Plan.xlsx, go through each sheet (= paper section) in order; copy new_text into the new manuscript cell by cell; mark closed in the last column.",
  "Companion files",     "Revision_Results.xlsx (numeric results) + Revision_Figures.pdf (figures) from analysis.r",
  "Roadmap reference",   "roadmap.pdf Section 4 (priority ordering), Section 9 (manuscript rebuild)"
)

## ---------------------------------------------------------------------------
## 1. Front matter (cover, title, authors, abstract, keywords)
## ---------------------------------------------------------------------------
front <- bind_rows(
  e("Cover page",   "0",   "all",       "P1", "REPLACE",
    "Do Occupants Know What Affects Them? Sensitivity, Self-Awareness, and Productivity Costs of Indoor Environmental Quality",
    "Perceived Indoor Environmental Quality Sensitivity, Work Effectiveness, and Impairment: Two Cross-Sectional Workplace Surveys",
    "Cover and body titles must match; keep R4's verbatim title (roadmap 3.9 / UW12)",
    "UW12, UW20"),

  e("Title block", "1",   "11-14",     "P1", "REPLACE",
    "Role Over Demographics: How Occupational Tasks and Behavioral Control Govern Workplace Productivity Under Fluctuating IEQ",
    "Perceived Indoor Environmental Quality Sensitivity, Work Effectiveness, and Impairment: Two Cross-Sectional Workplace Surveys",
    "Title must not assert a finding the paper's own adjusted analysis rejects (p = .791). Drops the causal verb 'Govern'. Removes 'behavioral control' which promises a mechanism the cross-sectional design cannot test.",
    "W8, W10, UW20"),

  e("Authors",     "1",   "16-22",     "P1", "VERIFY",
    "Meqdad Hamdan Hasan, Sreejith Aravindakshan (affiliations a Dammam / b CIMMYT Mexico)",
    "Add full given names, corresponding-author affiliation off a personal Gmail if the journal requires it, state ORCIDs, state CRediT roles in Author contributions section",
    "UW18, UW25, W11",
    "UW18, UW25, W11"),

  e("Abstract",    "1-2", "p1 L28-50 + p2 L11-23", "P1", "REPLACE",
    "Starts 'Indoor environmental quality (IEQ) is an established determinant ...' and contains 'r = 0.846', 'no interior performance-maximizing combination', 'balance the factors', 'Occupational role, and to a lesser degree geographic origin, height, and age, shaped reported IEQ sensitivity'.",
    "250-word structured abstract. Open with the measurement finding (belief, impairment and ability-to-work are not interchangeable). State: two independently administered cross-sectional online surveys (2019 Wave 1 and 2025 Wave 2); respondents are NOT linked across waves. Primary analysis = cumulative-link ordinal regression within Wave 2, Holm within one family. Within-wave occupational contrast restricted to common-support occupations with HC3 intervals. Delete: 'govern', 'role over demographics', 'response-surface', 'no performance-maximising combination', 'balance the factors', the r = 0.846 headline.",
    "Roadmap Phase 4 abstract spec (250 w, JOBE limit). Closes W6, W7, W10, W14 at Abstract level. Keeps S2 dissociation finding intact.",
    "W4, W6, W7, W8, W10, W14"),

  e("Keywords",    "2",   "26",        "P1", "REPLACE",
    "indoor environmental quality; occupant sensitivity; workplace productivity; occupant awareness; response surface analysis.",
    "indoor environmental quality; perceived control; adaptive comfort; occupational tasks; measurement model; ordinal regression",
    "Drops the three terms the paper cannot defend after revision: productivity (outcome not measured), awareness (not tested), response surface (demoted to supplement). Adds the two theoretical frames R3 and W16 require.",
    "W4, W7, W10, W16")
)

## ---------------------------------------------------------------------------
## 2. Introduction and Literature Review
## ---------------------------------------------------------------------------
intro <- bind_rows(
  e("1 Introduction", "2", "30 onward", "P1 (opening)", "DELETE",
    "'Indoor environmental quality (IEQ), both as a holistic concept and through its individual components, has been extensively studied over the past seven decades.' (generic opener)",
    "Replace with one problem sentence that names the gap: that occupant IEQ surveys rarely distinguish belief about an IEQ-performance link, perceived impairment, and perceived ability to work under single-domain deficiency.",
    "Phase 4, Section 1 Introduction = 900 words ending in H1-H4; opening must earn the paragraph.",
    "W12, S6"),

  e("1 Introduction", "3", "12-20",    "P2", "KEEP",
    "'the second decade of the millennium, the research and architectural design focus shifted toward human-centric buildings, emphasizing occupant comfort'",
    "Keep the sentence but shorten; drop 'early years of the second millennium' construction (that phrase itself appears elsewhere and reads as a translation artefact) and replace with 'during the 2000s'.",
    "UW23 (early years of the second millennium phrasing)",
    "UW23"),

  e("1 Introduction", "3", "all",      "P3-P6", "DELETE",
    "Repeated 'Al horr et al. (2016)' citations across three paragraphs (p3 lines 12,14,15,17).",
    "Cite once; move the other mentions into one 'review design' footnote.",
    "W12 redundancy and length",
    "W12"),

  e("1 Introduction", "4", "closing",  "last P before 1.1", "ADD",
    "(no theoretical framework is stated in the current manuscript)",
    "Add one paragraph introducing perceived control (Brager and de Dear, 1998; Humphreys and Nicol, 2002) and adaptive comfort as the frame for H1-H4. Then write H1-H4 verbatim from analysis.r sheet 3.2_H1_H4.",
    "Closes W16 (no theory, no a priori hypotheses).",
    "W16"),

  e("1.1 Literature Review", "3", "45", "heading", "RENAME",
    "'1.1. Letrature Review' (typo)",
    "'1.1. Literature Review'",
    "Spelling (W20 language pass; also flagged by R1 F).",
    "W20"),

  e("1.1 Literature Review", "4", "all", "P1-P3", "ADD",
    "(no explicit comparison against Chen et al. 2020 Building and Environment is present)",
    "Insert one paragraph positioning the study against Chen et al. (2020) 'The impacts of building characteristics, social psychological and cultural factors on indoor environment quality productivity belief' (Building and Environment). Name the construct pairing that IS new (perceived ability to work under single-domain deficiency, domain-matched impairment). State explicitly what Chen et al. already covers.",
    "Closes W15 / UW1 prior-art collision. R2 names Chen 2020 as the specific prior paper that must be engaged.",
    "W15, UW1"),

  e("1.1 Literature Review", "4", "all", "P4-P5", "ADD",
    "(no explicit 'this contribution is ... not that' paragraph)",
    "Add the comparison paragraph specified by roadmap 3.7: 'Our contribution is to show that endorsement of an IEQ influence, domain-matched reported impairment, and perceived ability to work are NOT interchangeable measures.' Cite Lin et al. (2021), Kang et al. (2017), Keene et al. (2025) as four-domain and measured-IEQ comparators.",
    "Closes W15 novelty positioning and makes the S6 'three-way construct distinction' novelty explicit.",
    "W15, S6")
)

## ---------------------------------------------------------------------------
## 3. Methods (section 2 in paper)
## ---------------------------------------------------------------------------
methods <- bind_rows(
  e("2 Methodology", "7", "39 (heading)", "heading", "RENAME",
    "'2. Methodology'",
    "'2. Methods' (JOBE style) OR '2. Materials and Methods'",
    "Journal style.",
    "W13"),

  e("2 Methodology", "7", "15-31", "P with the test list",  "DELETE",
    "'descriptive statistics, T-test ..., ANOVA ..., Pearson ..., response surface analysis ..., moderated-mediation ..., k-means clustering' plus 'analysis code ... GitHub repository (repository link to be added)'",
    "Replace with one paragraph: 'The pre-specified primary analysis is a cumulative-link ordinal model (clm, ordinal package) regressing perceived ability-to-work on perceived IEQ-performance belief, perceived domain-matched impairment and perceived sensitivity, within Wave 2. Multiplicity is controlled with Holm within a single family of four hypotheses. All other analyses are exploratory and reported in the supplement.'",
    "Closes W6 (1,500 tests) and matches roadmap Phase 3 step 3.1 primary estimand.",
    "W6"),

  e("2 Methodology", "7", "34-36", "P",   "REPLACE",
    "'The raw dataset, analysis code, and results will be made publicly available on a GitHub repository (repository link to be added).'",
    "'The anonymised dataset, cleaning and exclusion scripts, R code, dependency lockfile, factor-scoring procedure, table and figure reproduction scripts, data dictionary and a one-command runner are deposited at [DOI to be inserted after acceptance]; see Data availability.'",
    "Closes W9 (data-availability statement currently points at a different project).",
    "W9"),

  e("2 Methodology", "8-10", "whole instrument block", "all",  "REPLACE",
    "'Perceived Performance Under Different IEQ Conditions ... I can work effectively even if ...'",
    "Replace every section heading that calls these items 'performance' with 'perceived ability to work under single-domain deficiency'. Add an item dictionary table citing sheet 2.1_item_dictionary.",
    "Closes W4 (construct validity). The items ask about self-reported coping, not measured performance.",
    "W4"),

  e("2 Methodology", "8-10", "same",  "all",  "REPLACE",
    "'Do you believe that changes in air quality directly impact your productivity?' labelled as 'Productivity'",
    "Keep the item wording verbatim but rename the construct 'Perceived IEQ-performance belief'. Flag that this is an attribution belief, not an output.",
    "Closes W4 (R1 B5, R2 MC3/MC4).",
    "W4"),

  e("2 Methodology", "11", "45",     "P3 of 2.1",  "REPLACE",
    "'them. The first in 2019 and the second in 2025.'",
    "'Wave 1 was administered between 27 October 2019 and 18 December 2019 (N = 364 valid responses out of 572 received). Wave 2 was administered between 24 March 2025 and 18 June 2025 (N = 208 analysed out of 220 received, 219 reaching Section 3.1). Respondents were NOT linked across waves; we therefore treat the data as two repeated cross-sections and do not model a panel structure.'",
    "Closes W2 (dates) + W1 (denominators) + roadmap 3.6 wave handling.",
    "W1, W2"),

  e("2 Methodology", "12", "14",     "P1 of 2.2",  "KEEP+APPEND",
    "'The two waves, defined by survey year (2019 and 2025), differ in instru-ment length and composition'",
    "Keep the admission. Append one sentence from roadmap 3.6: 'We therefore treat their score differences as descriptive and do not interpret them as change over time in an invariant construct.'",
    "Closes W2 and 3.6 wave handling; preserves strength S5.",
    "W2, S5"),

  e("2 Methodology", "12-13", "pilot paragraph", "P",  "ADD",
    "(pilot-test description is vague)",
    "Add a CHERRIES-compliant block: recruitment channels per wave, response rate per wave, number of complete responses before screening, attention checks used (if any), median completion time, duplicate-response control, Arabic / English translation and back-translation procedure, occupation coding rule (how free-text occupations became 6 categories), power justification.",
    "Closes W13 (CHERRIES / STROBE missing).",
    "W13"),

  e("2 Methodology", "13", "32-39", "reliability P", "REPLACE",
    "'The reliability test (split-half, Cronbach's alpha, and factor analysis) have ... moderate relaibility which accepted for further analysis'",
    "'Internal consistency was evaluated with Cronbach alpha and McDonald omega for each retained scale, each with a 500-replicate bootstrap 95 % confidence interval (Table 2). Measurement model fit was evaluated with a WLSMV ordinal confirmatory factor analysis on Wave 2 (four factors: perceived sensitivity, perceived ability to work, perceived impairment, perceived IEQ-performance belief); fit indices and complete standardized loadings are reported in Table 2.' Also fix 'relaibility' spelling.",
    "Closes W5 (measurement model + reliability at wrong level) and W20 (typo).",
    "W5, W20"),

  e("2 Methodology", "13-14", "writing style", "whole section", "REPLACE",
    "Verbs written in future / conditional tense throughout ('will be employed', 'will be determined', 'will be made publicly available').",
    "Rewrite every method verb in past tense ('we fitted', 'we reported', 'we deposited'). This is the writing instruction in R1 C15 and R3.",
    "Closes W13 (methods written in future tense).",
    "W13"),

  e("2 Methodology", "13-14", "AI block", "end of 2", "ADD",
    "(AI declaration is currently a placeholder '[Anthropic Claude Sonet]' in acknowledgements)",
    "Add explicit AI declaration: tool name and version, exact scope (grammar / spelling / writing clarity), sections affected, and that no scientific judgement was delegated. Move it OUT of Acknowledgements.",
    "Closes W3 + W11 + UW19.",
    "W3, W11, UW19"),

  e("2 Methodology", "13-14", "ethics block", "end of 2", "ADD",
    "(only one IRB reference '2025-06-0232' appears at the end of the paper; wave 1 has no documented approval)",
    "One short ethics paragraph per wave: authority, date, scope, consent procedure, plus reuse authorisation for the pooled analysis. If wave 1 was exempted, say so and cite the exemption letter.",
    "Closes W11 + UW7.",
    "W11, UW7")
)

## ---------------------------------------------------------------------------
## 4. Results (section 3 in paper)
## ---------------------------------------------------------------------------
results <- bind_rows(
  e("3 Results", "variable",  "top of each sub-section", "all", "DELETE",
    "Reader-addressed meta-commentary like 'this author's own reading of the numerical pattern', 'the modeling team identified', 'Table 17 tells the entire story', '# -----' separators.",
    "Delete verbatim. These are drafting artefacts and R1 catalogued thirteen such locations (W3).",
    "Closes W3.",
    "W3"),

  e("3.1 Demographics",      "unknown",   "whole section", "", "REPLACE",
    "Current section mixes N counts (300 + 210, 572, 364 + 208, 220 submissions, 219 in section 3.1).",
    "Replace every N in prose with a cell reference to the single frozen cohort ledger (analysis.r sheet 1.3_cohort_ledger). Draw the participant-flow figure from that ledger (Figure 2 in the new manuscript).",
    "Closes W1 + UW13 (denominator decomposition 220 / 219 / 211).",
    "W1, UW13"),

  e("3.4 Chi-square",        "variable", "", "", "DELETE",
    "'15 combinations of 6 variables' (text), 13-row Table 9, 'all 21 demographic pairings' sentence - three inconsistent descriptions of the same test family.",
    "Pick one description, delete the other two, reconcile Table 9's row count against that description.",
    "Closes UW22 (chi-square family described three ways).",
    "UW22"),

  e("3.5.2 Second-survey",   "33", "4771 onward", "opening P", "REPLACE",
    "Opening sentence of 3.5.2 asserts N = 208.",
    "Rewrite as: 'Of 220 Wave 2 submissions, 219 reached Section 3.1 and 208 were retained after excluding records with more than 5 missing items among the 11 core items; see the cohort ledger in Appendix A.'",
    "Closes W1 denominator inconsistency.",
    "W1"),

  e("3.6 Cluster analysis",  "38", "5455 onward", "whole section", "REPLACE",
    "Cluster labels 'resilient', 'low-performance' applied to k-means centroids built on the same scale scores.",
    "Relabel as descriptive typology C1-C3 (no psychological labels). Report mean Jaccard per cluster from bootstrap (sheet 3.9_cluster_typology) and silhouette. State that the four-cluster / four-variable and three-cluster / six-variable solutions both explain ~49.8 % variance is NOT cross-validation (R1 C5 / R2).",
    "Closes W17 cluster validates itself.",
    "W17"),

  e("3.9.1/3.9.2 Response surface", "50-51", "7156 onward", "whole section", "MOVE",
    "Contains 'minimum' in 3.9.1 and 'maximum' in 3.9.2 for the SAME stationary point, both outside [1,5]. 'No performance-maximizing combination' claim in abstract and conclusion.",
    "Move the entire RSM block to Supplementary Material S3, label it 'exploratory response-coherence analysis'. In the main text insert one sentence: 'Response-surface and stratified-regression analyses did not establish an interior optimum; details are reported as Supplementary S3.' Delete 'no optimum' claim from Abstract and Conclusion.",
    "Closes W7 RSM mis-applied + 3.8 roadmap.",
    "W7"),

  e("3.10 Wave comparability", "51", "7314 onward", "whole section", "KEEP",
    "Section currently reports the wave-adjusted occupational analysis with p = .791 for role.",
    "Keep the section (strength S5). Reword the final sentence to: 'When restricted to occupations present in both waves (Office-work, House-Wife, More-Movement, Outdoor-work) and adjusted for wave, all four occupation terms were non-significant (p = .791, partial eta^2 = .219). Active-work and Lab-Work existed only in Wave 2 and were therefore excluded from the pooled contrast.'",
    "Closes W8 (occupation-wave confound) + UW21 (wave-2-only items).",
    "W8, UW21, S5"),

  e("3.14 Mediation",        "56-58", "8002 onward", "", "MOVE",
    "Mediation families described as 153 families, 495 contrasts.",
    "Move to Supplementary S4 labelled 'exploratory'. In the main text report only the primary cumulative-link model (sheet 3.3).",
    "Closes W6 multiplicity.",
    "W6"),

  e("3.15 Ordinal Association", "63", "9089 onward", "", "PROMOTE",
    "Currently one of many sub-sections.",
    "Promote to the primary analysis section (new Section 3.3 'Primary ordinal model'). Replace contents with the results in sheet 3.3_primary_ordinal_model: betas, SEs, Holm-corrected p-values, Kendall tau_b summaries, exact cell counts. Add the forest plot generated in Revision_Figures.pdf.",
    "Closes W6 + roadmap Phase 3 step 3.3.",
    "W6"),

  e("3.? sensitivity vs performance", "unknown", "Pearson table", "", "DELETE",
    "Table referred to as 'Parsons' correlation (misspelled).",
    "Fix to 'Pearson'. Then decide whether the table survives the <= 10 display items cap; if not, move to supplement.",
    "UW23 (Parsons -> Pearson) and W12 display-item cap.",
    "UW23, W12"),

  e("3.? light-sound coupling", "unknown", "r = .846 paragraph", "", "REPLACE",
    "'Thermal-air-quality and light-sound discomfort proved strongly coupled (r = 0.846).'",
    "Replace with: 'The two composites built from near-identical paired item stems correlated r = .85 (95 % CI ...). This high value reflects shared item wording and common-method variance (Harman single-factor = XX %, common-latent CFA chi^2 diff = XX, p = ...). We therefore report this correlation as a response-coherence finding rather than evidence of a physical coupling.' Numbers come from sheet 2.6_CMV_tests.",
    "Closes roadmap 3.3 (coupling finding vs artefact) + W18 (statistical misinterpretation).",
    "W18"),

  e("3.? light-sound suppressor", "unknown", "paragraph with positive coefficient", "", "REPLACE",
    "'the positive light-sound coefficient under a correlated thermal-air predictor is a suppression artefact'",
    "Rewrite as: 'Under adjustment for thermal and air-quality scores the light-sound coefficient flips sign and inflates in magnitude, the signature of classical suppression. We therefore report it as a conditional association only and do not interpret it as evidence that one modality compensates for the other.' Report cell values to 2 or 3 sig figs (not 7).",
    "Closes W18 (R5-4 'seven-decimal false precision 0.9963823').",
    "W18")
)

## ---------------------------------------------------------------------------
## 5. Discussion (section 4 in paper)
## ---------------------------------------------------------------------------
discussion <- bind_rows(
  e("4 Discussion", "70+", "9990 onward", "whole section", "REPLACE",
    "Current discussion contains: 'behavioural moderation mechanism', 'awareness translates into resilience', 'role governs productivity', 'systematically decoupling', 'sustained productivity'.",
    "Rewrite Discussion as 1,600 words with one paragraph per H1-H4 and a Limitations paragraph. Replace every 'govern', 'determine', 'drive', 'shapes', 'translates into' with 'was associated with' / 'was not detectable after adjustment'. State each result ONCE (closes W12 redundancy).",
    "Closes W10 (causal language) + W12 (repetition) + W19 (anecdotes in results) + roadmap 4.6.",
    "W10, W12"),

  e("4.1 heading",  "70",  "10018", "heading", "RENAME",
    "'4.1. Sensitivity, perception, and reaction across demographics and professions'",
    "'4.1. The measurement distinction between belief, impairment, and ability to work'",
    "Reflects what the paper actually establishes (S6).",
    "S6, W10"),

  e("4.? chemist anecdote", "unknown", "within 4.1 or 4.2", "P with telephone-call quotations", "DELETE",
    "Three telephone calls (incl. verbatim chemist quotation) sitting in Results / Discussion.",
    "Delete. If consent is on file, paraphrase as 'instrument-feedback' and move to Methods under a single sentence. No verbatim quotations.",
    "Closes W19 + roadmap 4.6.",
    "W19"),

  e("4.? recommendation",   "unknown", "late Discussion", "P",  "DELETE",
    "'an empirical foundation for transitioning ... toward dynamic, occupant-centric environmental management'",
    "Delete. The cross-sectional perception data cannot support a building-management recommendation.",
    "Closes W10 + roadmap 4.7 (Conclusion rewrite).",
    "W10")
)

## ---------------------------------------------------------------------------
## 6. Conclusion (section 5 in paper)
## ---------------------------------------------------------------------------
conclusion <- bind_rows(
  e("5 Conclusion", "late",  "end of body", "whole section", "REPLACE",
    "Conclusion currently contains new claims and building-management recommendations.",
    "Rewrite to <= 300 words with zero new claims and zero recommendations about building settings. Allowed content: the three-way construct distinction (S6), the within-wave occupational null (S5), a one-sentence pointer to the future work needed (measured task characteristics, balanced occupational recruitment).",
    "Closes W10 + roadmap 4.7.",
    "W10")
)

## ---------------------------------------------------------------------------
## 7. Ethics, funding, CRediT, data availability
## ---------------------------------------------------------------------------
ethics <- bind_rows(
  e("Ethics statement", "back matter", "~10941", "paragraph", "ADD",
    "'IRB-2025-06-0232' only; wave 1 (2019) has no documented approval.",
    "Two paragraphs: (1) Wave 1 approval / exemption from the 2019 host authority with date and scope; (2) Wave 2 approval from Imam Abdulrahman bin Faisal University under IRB-2025-06-0232 (31 ...), scope and consent; (3) reuse authorisation for the pooled analysis. If wave 1 has no approval, say so and treat Wave 1 as previously published / archival data.",
    "Closes W11 + UW7.",
    "W11, UW7"),

  e("Funding",          "back matter", "funding block", "paragraph", "REPLACE",
    "Funding block contains a bracketed placeholder '[project-number]'.",
    "Fill the project number OR delete the sentence. No brackets reach submission.",
    "Closes W11.",
    "W11"),

  e("CRediT",           "back matter", "contributions block", "paragraph", "REPLACE",
    "'Aravindakshan' with no given name; 'we / the researcher / the author' mixed in a two-author paper.",
    "Fill full given names for both authors, state exact CRediT roles per author. Consolidate narrative voice: 'we' throughout the paper.",
    "Closes W11 + UW18 + UW25.",
    "W11, UW18, UW25"),

  e("Data availability","back matter", "", "paragraph", "REPLACE",
    "'repository link to be added'.",
    "'All anonymised data, R code (analysis.r in this deposit), dependency lockfile, factor-scoring procedure and figure-regeneration scripts are available at DOI 10.xxxxx/xxxxx. The deposit replaces the Bayesian-belief-network repository cited in earlier drafts, which is a separate project.'",
    "Closes W9.",
    "W9")
)

## ---------------------------------------------------------------------------
## 8. Acknowledgements / AI declaration
## ---------------------------------------------------------------------------
ai <- bind_rows(
  e("Acknowledgements", "back matter", "ack paragraph", "P", "REPLACE",
    "'[Anthropic Claude Sonet]' and 'Grammarly' thanked as if they were coauthors.",
    "Move Claude and Grammarly OUT of Acknowledgements into a dedicated AI declaration section (see Methods). Keep Acknowledgements for people and institutions only.",
    "Closes UW19 + W3 + W11.",
    "UW19, W3, W11"),

  e("AI declaration",   "back matter", "new block", "P", "ADD",
    "(no explicit declaration in current manuscript)",
    "'Claude (Anthropic, Sonnet 4.5, accessed Nov 2026) was used to edit English grammar and spelling in Methods and Discussion and to format tables. No scientific judgement, no statistical result and no reference list was generated by the model. Grammarly was used for final copy-edit.' Then delete any brackets left in the file.",
    "Closes W11 + W3.",
    "W11, W3")
)

## ---------------------------------------------------------------------------
## 9. References (fix typos / rebuild from DOIs)
## ---------------------------------------------------------------------------
refs <- bind_rows(
  e("References", "77+", "Letrature Review entry", "", "DELETE",
    "Any back-reference to 'Letrature Review'.",
    "Fix spelling and re-run citeproc so author list and DOI are pulled from publisher records.",
    "Closes W20.",
    "W20"),

  e("References", "77+", "various",     "", "REPLACE",
    "'Collage' for 'College'; 'Sonen' / 'Claude Sonet' for 'Sonnet'; 'Parsons' for 'Pearson'; 'worl_effectively' for 'work_effectively'.",
    "Fix each occurrence. Then rerun grep for 'Sonet', 'Collage', 'Letrature', 'Parsons', 'worl' before submitting.",
    "Closes UW23 + W20.",
    "UW23, W20"),

  e("References", "77+", "DOI entries", "", "REPLACE",
    "Asadi et al. (2017) URL resolves to Toyinbo paper; Kaushik et al. (2020) article 107201 printed as DOI '...107021'; Wang et al. (2024) 2019 PII with 2024 DOI; garbled author lists for Badri (2026) and Yun and Kim (2011).",
    "Rebuild each reference from the publisher DOI landing page. Use citeproc; do not type DOIs manually.",
    "Closes UW23.",
    "UW23"),

  e("References", "77+", "canonical set", "", "ADD",
    "(absent canonical works)",
    "Add: Wargocki and Wyon (2017), Frontczak and Wargocki (2011), Kim and de Dear (2012), Seppanen Fisk and Lei (2006), Lan et al. (2011), Brager and de Dear (1998), Humphreys and Nicol (2002), Leaman and Bordass.",
    "Closes UW24.",
    "UW24")
)

## ---------------------------------------------------------------------------
## 10. Tables (table-by-table)
## ---------------------------------------------------------------------------
tables <- bind_rows(
  e("Table 1 sample",   "pre-results", "", "", "REPLACE",
    "Current Table 1 built from inconsistent N counts.",
    "Rebuild from analysis.r sheet 1.5_sample_by_wave. Column layout: wave | N | Arabic | English | Female | Male | Office-work (n, %).",
    "Closes W1 + roadmap 4.1.",
    "W1"),

  e("Table 2 measurement", "Results",  "", "", "ADD",
    "(no factor-level reliability table in current manuscript)",
    "Create a new Table 2 that lists per retained scale: k items, Cronbach alpha with 95% bootstrap CI, McDonald omega-total, CFA standardized loadings range, CR, AVE. Source: analysis.r sheets 2.3_reliability_CI + 2.4_ordinal_CFA_loadings.",
    "Closes W5.",
    "W5"),

  e("Table 3 primary model", "Results","", "", "ADD",
    "(no table showing the primary cumulative-link model)",
    "Create Table 3 with the coefficients of the primary ordinal model from sheet 3.3_primary_ordinal_model (term, beta, SE, z, Holm p). Add Kendall tau_b column and exact cell counts.",
    "Closes W6 + roadmap 4.3.",
    "W6"),

  e("Table 14 clipped",    "Results", "", "", "REPLACE",
    "Table 14 is clipped (CI and AUC columns cut off).",
    "Regenerate Table 14 (or delete if the model it supports is demoted). Verify column widths in the new manuscript.",
    "Closes UW10 + W20.",
    "UW10, W20"),

  e("Table 15 median splits","Results","", "", "DELETE",
    "Table 15 reports median-split logistic models with truncated CI/AUC columns.",
    "Delete. Median splits discard information (MacCallum et al. 2002).",
    "Closes UW26.",
    "UW26"),

  e("Table 17",            "Results", "", "", "VERIFY",
    "'Table 17 tells the entire story' is reader-addressed meta-commentary.",
    "Delete the meta-comment. Keep the table only if it supports the primary analysis.",
    "Closes W3.",
    "W3"),

  e("Table 20 countries",  "Results", "", "", "DELETE",
    "Table 20 reports national-level inference on single-respondent cells.",
    "Delete. Treat country as a region factor (pool sparse cells with an explicit rule).",
    "Closes W14.",
    "W14"),

  e("Tables generally",    "all",     "", "", "VERIFY",
    "Table 9 described as '15 combinations of 6 variables', has 13 rows, elsewhere called '21 demographic pairings'.",
    "Reconcile. Pick one description, make the row count match.",
    "Closes UW22.",
    "UW22"),

  e("Total display items", "all",     "", "", "VERIFY",
    "Paper currently has >> 10 display items (R1 D).",
    "Keep <= 10 (JOBE guidance). Move everything else to Supplement.",
    "Closes W12.",
    "W12")
)

## ---------------------------------------------------------------------------
## 11. Figures (figure-by-figure)
## ---------------------------------------------------------------------------
figures <- bind_rows(
  e("Figure 1 KDE",        "pre-results", "", "", "KEEP",
    "Sensitivity KDE across demographic categories.",
    "Keep if it supports the measurement argument; otherwise move to supplement.",
    "W12.",
    "W12"),

  e("Figure 2 participant flow", "Methods", "", "", "ADD",
    "(no CONSORT figure)",
    "Draw from the single cohort ledger (analysis.r sheet 1.3). Source figure already generated as page 1 of Revision_Figures.pdf.",
    "Closes W1.",
    "W1"),

  e("Figure 3 forest",     "Results", "", "", "ADD",
    "(no forest plot of the primary model)",
    "Insert the forest plot generated by analysis.r for the cumulative-link model (page 'Primary ordinal model' of Revision_Figures.pdf).",
    "Closes W6.",
    "W6"),

  e("Figure 9 R^2 plot",   "Results", "", "", "REPLACE",
    "'Variance explained by the best-fitting multiple regression model ... square error of the model is 0.716' (R1 B9).",
    "Fix caption: 0.716 is R^2, not error. Decide whether this figure survives the <= 10 display items cap.",
    "Closes W18 + W12.",
    "W18, W12"),

  e("Figure 13 Cramer V",  "Results", "", "", "VERIFY",
    "Effect sizes (Cramer V) for statistically significant chi-square associations.",
    "Keep only if biased-corrected V is reported; otherwise move to supplement.",
    "Closes UW8 (bias-corrected Cramer V).",
    "UW8"),

  e("All figures",         "all",     "", "", "VERIFY",
    "Figure 9 broken reference (R1 F 'broken Figure [9]').",
    "Fix broken cross-references; ensure every in-text Figure NN resolves.",
    "Closes UW10.",
    "UW10")
)

## ---------------------------------------------------------------------------
## 12. Global find-replace pass (W20 language pass)
## ---------------------------------------------------------------------------
global <- tibble::tribble(
  ~find, ~replace, ~closes,
  "govern", "was associated with", "W10",
  "determine", "was associated with", "W10",
  "drive", "was associated with", "W10",
  "shapes", "was associated with", "W10",
  "role over demographics", "the measurement distinction", "W10, S6",
  "no interior performance-maximizing combination", "no interior optimum was identified in the exploratory response-surface analysis", "W7",
  "balance the factors", "(deleted)", "W7",
  "panel survey", "repeated cross-sections", "W2",
  "longitudinal stability", "cross-wave comparability", "W2",
  "productivity (as a construct label)", "perceived IEQ-performance belief", "W4",
  "awareness (as a construct label)", "perceived knowledge", "W4",
  "resilience / work effectively (as a construct label)", "perceived ability to work under single-domain deficiency", "W4",
  "Letrature Review", "Literature Review", "W20",
  "relaibility", "reliability", "W20",
  "Collage", "College", "W20",
  "Sonen / Claude Sonet", "Sonnet (correct in AI declaration only)", "W20",
  "Parsons", "Pearson", "W20",
  "worl_effectively", "work_effectively", "W20",
  "Table ??", "Table <number>", "UW10",
  "F(3, -)", "F(3, <df>)", "UW10",
  "this author's own reading of the numerical pattern", "(deleted)", "W3",
  "does not currently exist in the project's output", "(deleted)", "W3",
  "Table 17 tells the entire story", "(deleted)", "W3",
  "# -----", "(deleted)", "W3",
  "approximately 100 (sample target)", "N = 572 analysed; 364 Wave 1 + 208 Wave 2", "W14",
  "multinational diversity", "respondents were drawn from the authors' professional networks; results describe those networks", "W14"
)

## ---------------------------------------------------------------------------
## 13. Traceability (roadmap phase x closing cluster)
## ---------------------------------------------------------------------------
trace <- tibble::tribble(
  ~phase, ~roadmap_task, ~closes, ~new_manuscript_landing_spot,
  "Phase 1", "1.1 Reconstruct dates",                 "W2",             "Methods 2.1 (Wave 1 2019, Wave 2 2025)",
  "Phase 1", "1.2 Respondent overlap",                "W2",             "Methods 2.1 (repeated cross-sections)",
  "Phase 1", "1.3 Cohort ledger",                     "W1",             "Table 1 + Figure 2",
  "Phase 1", "1.4 Participant-flow figure",           "W1",             "Figure 2",
  "Phase 1", "1.6 Recompute pooled means",            "W21",            "Supplement S1 (per-item means)",
  "Phase 1", "1.7 Recompute Kruskal-Wallis",          "W21",            "Supplement S1 (per-item KW)",
  "Phase 1", "1.8 Remove wave-2-only variables",      "UW21",           "Methods 2.1 footnote + §3.? within-wave",
  "Phase 1", "1.9 Per-analysis denominators",         "W1, UW13",       "Table 1 footnote + Methods 2.1",
  "Phase 2", "2.1 Item dictionary",                   "W4",             "Supplement S2",
  "Phase 2", "2.2 Rename every construct",            "W4",             "Methods 2.2 and throughout",
  "Phase 2", "2.3 Factor-specific reliability",       "W5",             "Table 2",
  "Phase 2", "2.4 Ordinal CFA (WLSMV)",               "W5",             "Table 2 + Methods 2.3",
  "Phase 2", "2.5 Oblique EFA",                       "W5",             "Supplement S2",
  "Phase 2", "2.6 CMV tests",                         "W4",             "Methods 2.3 + Results §3.? coupling paragraph",
  "Phase 2", "2.7 Two-item factor decision",          "W5",             "Methods 2.3 footnote",
  "Phase 2", "2.8 Alpha-if-deleted",                  "W5",             "Supplement S2",
  "Phase 3", "3.1 Declare primary estimand",          "W6",             "Methods 2.4 + Results 3.3",
  "Phase 3", "3.2 State H1-H4",                       "W16",            "Introduction last paragraph",
  "Phase 3", "3.3 Fit cumulative-link model",         "W6",             "Table 3 + Figure 3",
  "Phase 3", "3.4 Belief vs ability-to-work contrast","W4, S2",         "Results 3.3 second paragraph",
  "Phase 3", "3.5 Within-wave occupational",          "W8, W14",        "Results 3.4 with HC3 table",
  "Phase 3", "3.6 Delete median splits",              "UW26-UW28",      "Deleted; mention once in Methods as 'not retained'",
  "Phase 3", "3.7 Verify RSM, move to supplement",    "W7",             "Supplement S3 + one sentence in main text",
  "Phase 3", "3.8 Light-sound suppressor",            "W18",            "Results 3.5 conditional-association paragraph",
  "Phase 3", "3.9 Cluster typology",                  "W17",            "Results 3.6 descriptive typology",
  "Phase 3", "3.10 Screening to supplement",          "W6",             "Supplement S4",
  "Phase 3", "3.11 HC3 intervals",                    "UW8",            "Results 3.4 HC3 columns",
  "Phase 4", "4.2 R4 title verbatim",                 "W8, W10, UW12",  "Title block",
  "Phase 4", "4.3 Contribution statement",            "W15, UW1, S6",   "Introduction last paragraph + Discussion 4.1",
  "Phase 4", "4.4 CHERRIES methods",                  "W13",            "Methods",
  "Phase 4", "4.5 Measurement-limitation paragraph",  "W2",             "Discussion 4.? Limitations",
  "Phase 4", "4.6 Rewrite Discussion",                "W10, W12",       "Discussion",
  "Phase 4", "4.7 Rewrite Conclusion",                "W10",            "Conclusion",
  "Phase 4", "4.8 Delete drafting artefacts",         "W3, W19",        "Throughout",
  "Phase 4", "4.9 Rebuild references",                "W20, UW23, UW24","References",
  "Phase 5", "5.1 Ethics statement per wave",         "W11, UW7",       "Back matter",
  "Phase 5", "5.2 AI declaration",                    "W3, W11, UW19",  "Back matter",
  "Phase 5", "5.3 CRediT full names",                 "W11, UW18",      "Back matter",
  "Phase 5", "5.4 Clear funding placeholder",         "W11",            "Back matter",
  "Phase 5", "5.5 Repository with DOI",               "W9",             "Data availability",
  "Phase 5", "5.6 Language and figure pass",          "W20, UW10",      "Throughout after freeze",
  "Phase 5", "5.7 Response-to-reviewer table",        "W3, W11",        "Cover letter (separate)"
)

## ===========================================================================
##  Write xlsx (one workbook, one sheet per section)
## ===========================================================================
wb <- createWorkbook()
hdr <- createStyle(textDecoration = "bold", border = "bottom",
                  halign = "left", valign = "center", wrapText = TRUE,
                  fgFill = "#EEEEEE")
body <- createStyle(wrapText = TRUE, valign = "top")

add <- function(sheet, df) {
  if (nchar(sheet) > 31) sheet <- substr(sheet, 1, 31)
  addWorksheet(wb, sheet)
  writeData(wb, sheet, df, headerStyle = hdr)
  addStyle(wb, sheet, body, rows = 2:(nrow(df) + 1),
          cols = 1:ncol(df), gridExpand = TRUE)
  setColWidths(wb, sheet, cols = 1:ncol(df), widths = "auto")
}

add("0_overview",          overview)
add("1_front_matter",       front)
add("2_introduction",       intro)
add("3_methods",            methods)
add("4_results",            results)
add("5_discussion",         discussion)
add("6_conclusion",         conclusion)
add("7_ethics_funding",     ethics)
add("8_acknowledgements_AI",ai)
add("9_references",         refs)
add("10_tables",            tables)
add("11_figures",           figures)
add("12_global_find_replace", global)
add("13_traceability",      trace)

saveWorkbook(wb, XLSX, overwrite = TRUE)
cat("Wrote ", XLSX, "\n", sep = "")

## ===========================================================================
##  Write pdf (one page per section)
## ===========================================================================
pdf(PDF, width = 16, height = 11, onefile = TRUE)  # landscape tabloid

tt <- gridExtra::ttheme_default(
  core    = list(fg_params = list(cex = 0.55,
                                 fontfamily = "sans",
                                 lineheight = 0.9)),
  colhead = list(fg_params = list(cex = 0.65, fontface = "bold")))

wrap_df <- function(df, width_short = 22, width_long = 70) {
  for (nm in names(df)) {
    x <- as.character(df[[nm]])
    x[is.na(x)] <- ""
    w <- if (nchar(nm) <= 12) width_short else width_long
    df[[nm]] <- vapply(x, function(s) str_wrap(s, width = w),
                       character(1), USE.NAMES = FALSE)
  }
  df
}

render_page <- function(title, df, subtitle = NULL) {
  grid.newpage()
  grid.text(title, x = 0.02, y = 0.97, just = c("left","top"),
            gp = gpar(fontface = "bold", fontsize = 14))
  if (!is.null(subtitle)) {
    grid.text(subtitle, x = 0.02, y = 0.94, just = c("left","top"),
              gp = gpar(fontsize = 9, col = "grey30"))
  }
  g <- gridExtra::tableGrob(wrap_df(df), rows = NULL, theme = tt)
  pushViewport(viewport(x = 0.5, y = 0.47, width = 0.96, height = 0.86))
  grid.draw(g)
  popViewport()
}

render_page("Edit plan -- Overview", overview,
            "How to read the plan and how it relates to the roadmap phases")
render_page("Front matter",                front,
            "Cover page, title, authors, abstract, keywords")
render_page("Introduction and Literature Review", intro)
render_page("Methods (Section 2)",         methods)
render_page("Results (Section 3)",         results)
render_page("Discussion (Section 4)",      discussion)
render_page("Conclusion (Section 5)",      conclusion)
render_page("Ethics, funding, CRediT",     ethics)
render_page("Acknowledgements and AI declaration", ai)
render_page("References",                  refs)
render_page("Tables (table-by-table)",     tables)
render_page("Figures (figure-by-figure)",  figures)
render_page("Global find / replace",       global,
            "Every occurrence, not only the sampled ones")
render_page("Traceability -- roadmap x closing cluster", trace)

dev.off()
cat("Wrote ", PDF, "\n", sep = "")

## summary count of edits
tot <- nrow(front) + nrow(intro) + nrow(methods) + nrow(results) +
       nrow(discussion) + nrow(conclusion) + nrow(ethics) +
       nrow(ai) + nrow(refs) + nrow(tables) + nrow(figures) +
       nrow(global) + nrow(trace)
cat(sprintf("Total edit rows: %d\n", tot))
invisible(TRUE)
