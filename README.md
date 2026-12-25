# Ten-Year Recurrence and Competing Mortality After Locoregional De-escalation in Early Breast Cancer

Reproducible Python and R meta-analysis, nonparametric competing-risk restricted mean time lost (RMTL) estimation, independent R 4.5.3 REML/HKSJ cross-verification suite, vector figure scripts, and frozen aggregate summary tables evaluating 10-year recurrence and competing mortality after locoregional de-escalation in early breast cancer. All analyses rely exclusively on published randomized trial summary data (23 locoregional de-escalation trials) and open-access SCAN-B and METABRIC cohorts.

> **Versioning note:** The immutable `v1.0-submitted` tag preserves the initial submission snapshot, while the `main` branch provides the updated reproducible analysis suite and frozen aggregate results.

## Contents

### `code/`
- `code/01_curate_and_model_23rcts.py`
- `code/02_realworld_scanb_metabric.py`
- `code/03_metabric_competing_risks.R`
- `code/04_r_verification_and_rmtl.R`
- `code/05_generate_figures.py`

### `results/`
- `results/module1to3_rcts_meta_ni.json`
- `results/module4_realworld_tef.json`
- `results/module5_metabric_competing_risks.json`
- `results/ni_durability_audit.csv`
- `results/r_verification_and_rmtl.json`
- `results/reml_inputs_for_r.json`
- `results/trials_23rcts_master.csv`

### `environment/`
- `environment/python_environment.txt`
- `environment/r_session_info.txt`
- `environment/manifest_sha256.json`

## Reproduction

1. Install the Python (3.10) and R (4.5.3) package dependencies recorded in `environment/python_environment.txt` and `environment/r_session_info.txt`.
2. Obtain the open-access public datasets from their upstream repositories as documented in the data-preparation scripts inside `code/`.
3. Execute the primary Python analytical scripts and the independent R 4.5.3 cross-verification scripts inside `code/` to regenerate the aggregate outputs in `results/`.
4. Execute the figure-generation script(s) inside `code/` to reproduce the publication vector figures.
5. Verify file integrity of all scripts and frozen aggregate outputs against `environment/manifest_sha256.json`.
