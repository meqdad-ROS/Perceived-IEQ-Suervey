ASR ADDITIONAL ANALYSIS: RETURN THESE RESULTS FOR MANUSCRIPT REVISION
Primary sample: strict_2025 N = 206
Original inputs unchanged. Historical 208 is not considered reproduced unless three documented original row IDs are supplied.
1. Review 02_sample_accounting, 02_record_audit_2025 and 02_straightline_candidates.
2. Review 03_efa_fit_summary, loadings and reliability. Pearson and ordinal estimates are separate. Do not choose factors because fit is favourable.
3. Review 04_core_spearman, Pearson, OLS, wave contrasts and all-possible-208 core results.
4. Review 05_primary_focal_odds_ratios, 05_primary_global_tests, all_model_diagnostics, and the PO nominal/scale files. Positive OR means higher response.
   A PO violation, sparse outcome threshold, convergence warning or very wide CI requires qualified interpretation. Inspect the domain-item sensitivity results.
   Holm-adjusted global tests are separate from adjusted focal coefficient contrasts. Model adjustment covariates are not a discovery family.
5. Review 06_symptom_skip_logic. Severity is restricted to affirmative symptom responders; unsure excluded from primary occurrence.
6. Review 07_knowledge_matched_contrast: a paired bootstrap CI for rho(KNOW,ATT) minus rho(KNOW,RES). A null association alone does not establish equivalence.
7. Review 07_supplementary_spearman for BOOST and CULT. These are observed beliefs, not objective knowledge, productivity, or actual culture.
8. Review 08 training indicators: denominators are valid, untrained and trained respectively; perceived benefit does not imply training efficacy.
9. Review 09_qualitative_status. Coder A is provisional and requires human review. Give the BLIND template to an independent coder.
   Fill 09_coder_B.csv with 0/1 for every code and row; rerun. Review 09_independent_coder_agreement; complete 09_adjudicated.csv for disagreements, then rerun.
   If the template was created before a coding change, update the adjudication file deliberately; the script never overwrites editable coding files.
   Keep qualitative raw text, local excerpts and RDS files private; share only aggregate tables unless appropriate consent and de-identification are established.
10. Send aggregate CSVs, run_log.txt and sessionInfo.txt. The full fitted-model objects are available locally in 05_fitted_models.rds.
Limitations: all self-report, cross-sectional, exploratory. Association does not establish actual productivity, measured exposure, adaptive opportunity or effects of certification.
Multiple-testing families are specified by section, model specification and sample. Sensitivity analyses are not independent replications.
The original 2019 file is already cleaned; raw pre-cleaning counts and original historic exclusion IDs are unavailable.
We intentionally do not reconstruct all previous mediation, moderation or clustering analyses; these supplementary models and principal measurement/association results are the scope.
