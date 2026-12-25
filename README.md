# Locoregional De-escalation and Competing Mortality in Early Breast Cancer (v3.2.1)

Reproducible Python and R verification pipeline accompanying manuscript **BJS-2776-Dec-26** (*Ten-Year Recurrence and Competing Mortality After Locoregional De-escalation in Early Breast Cancer*).

## Pipeline Architecture (v3.2.1 — Published-CI REML/HKSJ & Nonparametric RMTL)
- `code/v32_01_curate_and_model_23rcts.py`: Curates all 23 phase 3 randomized trials (49,674 published randomized; 39,869 primary pairwise analyzed; single-arm LUMINA quarantined), performs track-stratified published-CI REML/HKSJ meta-analyses (zero imputed effective-sample-size multipliers), computes correlation-sensitivity 5-to-10-year `Δ_late` intervals (`ρ ∈ {0.0, 0.5, 0.8, 1.0}`), and executes the horizon-matched 13-trial oncologic non-inferiority calibration audit.
- `code/v32_02_r_verification_and_rmtl.R`: Parallel R (`4.5.3`) verification of all 9 primary REML/HKSJ pools (maximum absolute discrepancy `< 1.7 × 10⁻⁹`), exact nonparametric Aalen–Johansen competing-risk RMTL (500-replicate bootstrap in `cmprsk`, including BCS-only `PRIME_II_BCS n = 121` sensitivity) in METABRIC, exact Kaplan–Meier RFi RMTL (`survival`) and conditional 5–10 yr vs unconditional 0–5 yr Poisson rate ratios (`poisson.test`) in SCAN-B.
- `code/v32_03_generate_figures.py`: Generates 3 main vector PDFs (`Figure_1..3.pdf`, embedded TrueType Times New Roman, zero Type 3 fonts) and 2 supplementary figures (`Figure_S1..S2.png`).
- `code/v32_04_build_v32_documents.py`: Builds A4 portrait manuscript, supplementary material (`Tables S1–S6`), item-level PRISMA 2020 + STROBE checklist, cover letter, and forensic `v32_stats_ledger.json`.

*(Legacy v2.2 scripts are retained in `code/` solely for historical diff provenance; all v3.2.1 manuscript statistics derive exclusively from the `v32_*` scripts and `results/v32_*` artifacts. Repository slug retained for continuity; randomized synthesis uses published aggregate outcomes without Kaplan–Meier digitization.)*
