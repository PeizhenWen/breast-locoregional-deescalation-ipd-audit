# Locoregional De-escalation and Competing Mortality in Early Breast Cancer (v3.2.2)

Reproducible Python and R verification pipeline accompanying manuscript **BJS-2776-Dec-26** (*Ten-Year Recurrence and Competing Mortality After Locoregional De-escalation in Early Breast Cancer*).

## Pipeline Architecture (v3.2.2 — Published-CI REML/HKSJ & Nonparametric RMTL)

### Randomized Trial Synthesis & Horizon-Matched Non-Inferiority Audit
- `code/v32_01_curate_and_model_23rcts.py`: Curates all 23 phase 3 randomized trials (49,674 published randomized; 39,869 primary pairwise analyzed; single-arm LUMINA quarantined; interim-HRQOL-only EUROPA excluded), performs track-stratified published-CI REML and modified Hartung–Knapp–Sidik–Jonkman (HKSJ) meta-analyses across Tracks 1, 2, 3A (EBRT/brachytherapy PBI and hypofractionated WBI), and 3B (single-dose IORT), computes monotonic 5-to-10-year `Δ_late` correlation-sensitivity intervals (`ρ ∈ {0.0, 0.5, 0.8, 1.0}`), and executes the horizon-matched 13-trial oncologic non-inferiority calibration audit.
- `code/v32_02_r_verification_and_rmtl.R`: Independent R (`4.5.3`) cross-verification of all 9 primary REML/HKSJ pools (maximum absolute discrepancy `1.67 × 10⁻⁹`), exact patient-level nonparametric Aalen–Johansen competing-risk RMTL (500-replicate bootstrap in `cmprsk`, including BCS-restricted `PRIME_II_BCS n = 121` sensitivity) in METABRIC, and exact Kaplan–Meier RFi RMTL (`survival`) plus exact conditional 5–10 yr vs unconditional 0–5 yr Poisson rate ratios (`poisson.test`) in SCAN-B.

### Real-World External Cohort Alignment & Competing-Risk Prep
- `code/02_realworld_scanb_metabric.py`: Builds surgery-agnostic clinicopathologic trial-alignment cascades (reconciling 100.0% of SCAN-B `N = 6,660`: `86.71%` broad + `9.38%` ineligible + `3.90%` incomplete covariates) and exports de-identified analytic tables for R competing-risk verification.
- `code/03_metabric_competing_risks.R`: Computes 10- and 20-year Aalen–Johansen cumulative incidences, Gray's tests, and Fine–Gray subdistribution hazard ratios in METABRIC (`N = 1,980` vital status; `n = 686` low-risk ER+, node-negative, `≤30 mm`).

### Vector Figures & Forensic Document Audit
- `code/v32_03_generate_figures.py`: Generates 3 A4-portrait-framed main vector PDFs (`Figure_1..3.pdf`, 100% embedded CID TrueType Times New Roman, zero Type 3 fonts) and 2 supplementary figures (`Figure_S1..S2.png`).
- `code/v32_04_build_v32_documents.py`: Compiles A4 portrait manuscript (`2,882` main-text words; `244`-word structured abstract; `57` verified contiguous references), `Supplementary_Material.docx` (`Tables S1–S6`), item-level PRISMA 2020 + STROBE checklists, and `results/v32_stats_ledger.json`.

## Key Output Artifacts (`results/`)
- `v32_trials_23rcts_master.csv`: Complete 23-RCT master ledger (registry, randomized, and analyzed denominators; published 5-yr and 8/10-yr LRR/OS endpoints).
- `v32_ni_durability_audit.csv`: Horizon-matched planned vs observed control-arm event rates and 5-yr vs 10-yr non-inferiority outcomes.
- `v32_module1to3_rcts_meta_ni.json`: Full track-stratified REML/HKSJ synthesis, `Δ_late` correlation-sensitivity bounds, and censoring-envelope sensitivities.
- `v32_r_verification_and_rmtl.json`: Parallel R REML/HKSJ parity ledger (`9/9` pools `< 2 × 10⁻⁹`), METABRIC Aalen–Johansen RMTL (incl. BCS-only), and SCAN-B exact Poisson rate ratios.
- `v32_reml_inputs_for_r.json`, `v32_scanb_rfi_for_r.csv`, `metabric_competing_risk_analytic.csv`, `module4_realworld_tef.json`, `module5_metabric_competing_risks.json`, `references_verified.csv`, `v32_stats_ledger.json`, `raw_data_sha256.json`: Complete reproducible inputs, ledgers, and checksums.

## Environment Specifications (`environment/`)
- `environment/python_requirements.lock`
- `environment/r_session_info.txt`
- `environment/raw_data_sha256.json`

*(Repository slug `breast-locoregional-deescalation-ipd-audit` is retained for continuity; all randomized trial syntheses use published aggregate endpoints without Kaplan–Meier curve digitization, and external individual-patient cohorts derive exclusively from open-access SCAN-B and cBioPortal METABRIC.)*
