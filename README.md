# Regulatory divergence in breast cancer drug approvals, prescribing eligibility, safety labeling, and postmarketing studies across the FDA, EMA, and PMDA

Reproducible tri-agency regulatory data-harvesting scripts, approval-lag and safety-labeling divergence analyses, exhaustive paginated ClinicalTrials.gov postmarketing study completion competing-risks models in Python and R, figure-generation code, and frozen summary tables accompanying the study above. All inputs derive exclusively from open-access US FDA, EMA, Japan PMDA, and ClinicalTrials.gov public records.

## Contents

### `code/`
- `code/01_download_full_data.py`
- `code/01b_refetch_ctgov_v2_paginated.py`
- `code/02_analyze_b20.py`
- `code/02b_r_b20_surv_cmprsk.R`
- `code/04_make_figures.py`

### `results/`
- `results/b20_biomarker_discordance_26nmes.csv`
- `results/b20_ctgov_postmarketing_studies.csv`
- `results/b20_dated_label_divergence_26nmes.csv`
- `results/b20_fda_approval_letter_pmr_pmc_26nmes.csv`
- `results/b20_master_26nmes.csv`
- `results/b20_multiverse_16_specs.csv`
- `results/b20_pmda_precautions_revisions.csv`
- `results/ema_smpc_24_parsed.json`
- `results/master_results.json`
- `results/r_b20_exact_stats.json`

### `environment/`
- `environment/manifest_sha256.json`
- `environment/python_environment.txt`
- `environment/r_session_info.txt`

## Reproduction

1. Install the Python and R dependencies recorded in `environment/python_environment.txt` and `environment/r_session_info.txt`.
2. Verify file integrity against `environment/manifest_sha256.json`.
3. Execute the data-acquisition, statistical analysis, cross-verification, and figure-generation scripts in order:

```bash
python3 code/01_download_full_data.py && python3 code/01b_refetch_ctgov_v2_paginated.py
python3 code/02_analyze_b20.py
Rscript code/02b_r_b20_surv_cmprsk.R results environment
python3 code/04_make_figures.py
```

## License

Released under the MIT License. See `LICENSE` for details.
