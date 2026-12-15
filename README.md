# Ten-Year Recurrence and Competing Mortality After Locoregional De-escalation in Early Breast Cancer

Analysis scripts, figure-generation code, and aggregate summary outputs supporting the study above. All inputs derive exclusively from publicly available, de-identified datasets.

## Contents

### `code/`
- `code/01_curate_and_model_23rcts.py`
- `code/02_realworld_scanb_metabric.py`
- `code/03_metabric_competing_risks.R`
- `code/04_assemble_master_results.py`
- `code/06_generate_all_figures.py`
- `code/tnr_nogrid_mpl.py`

### `results/`
- `results/master_results.json`
- `results/metabric_competing_risk_analytic.csv`
- `results/module1to3_rcts_meta_ni.json`
- `results/module4_realworld_tef.json`
- `results/module5_metabric_competing_risks.json`
- `results/ni_margin_fragility_audit.csv`
- `results/raw_data_sha256.json`
- `results/trials_23rcts_verified_master.csv`

### `environment/`
- `environment/raw_data_sha256.json`
- `environment/python_requirements.lock`
- `environment/r_session_info.txt`

## Reproduction

1. Install the Python and/or R dependencies listed in `environment/`.
2. Retrieve the public source datasets using the acquisition scripts in `code/`.
3. Execute the analytical and statistical scripts in `code/` to regenerate `results/master_results.json` and derived summary tables.
4. Run the figure-generation script(s) in `code/` to reproduce the publication figures in `figures/`.
