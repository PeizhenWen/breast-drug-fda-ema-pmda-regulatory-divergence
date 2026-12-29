# Regulatory divergence in breast cancer drug approvals, prescribing eligibility, safety labeling, and postmarketing studies across the FDA, EMA, and PMDA

Reproducible tri-agency regulatory data-harvesting scripts, approval-lag and safety-labeling divergence analyses, exhaustive paginated ClinicalTrials.gov postmarketing study completion competing-risks models (including 2,000-replicate whole-drug-cluster Fine–Gray bootstrapping and timely results-posting models) in Python and R, vector figure-generation code, and frozen derived analytic tables accompanying the study above. All inputs derive exclusively from open-access US FDA, EU EMA, Japan PMDA, UK MHRA, and ClinicalTrials.gov public records.

## Contents

### `code/`
- `code/01_download_full_data.py` — Harvests openFDA Drugs@FDA, openFDA SPL, DailyMed v2, EMA EPAR/SmPC PDFs, PMDA approvals & safety notices, and UK MHRA Drug Safety Updates into `raw_data/`.
- `code/01b_refetch_ctgov_v2_paginated.py` — Exhaustively paginates ClinicalTrials.gov REST API v2 records across all 26 cohort drugs into `raw_data/validation/`.
- `code/02_analyze_b20.py` — Parses raw regulatory archives, builds all derived CSV/JSON ledgers in `results/`, invokes `code/02b_r_b20_surv_cmprsk.R`, and compiles `results/master_results.json`.
- `code/02b_r_b20_surv_cmprsk.R` — Standalone R 4.5.3 statistical verification engine (signed paired lags, agency-specific cumulative authorization, disjoint 53-cluster Boxed Warning bootstrapping, approval-age-adjusted revision velocity, Cox labeling vs CMC models, Fine–Gray competing risks + 2,000-replicate whole-drug-cluster bootstrap + explicit Phase 4 sensitivity, and eventual / ≤365-day drug-clustered results-posting models).
- `code/04_make_figures.py` — Generates all five pure-vector publication figures (`figures/Figure_1.pdf`–`Figure_3.pdf`, `Figure_S1.pdf`–`Figure_S2.pdf`) and 300-dpi PNG previews directly from `results/`.

### `results/`
- `results/b20_master_26nmes.csv`
- `results/b20_dated_label_divergence_26nmes.csv`
- `results/b20_biomarker_discordance_26nmes.csv`
- `results/b20_fda_approval_letter_pmr_pmc_26nmes.csv`
- `results/b20_pmda_precautions_revisions.csv`
- `results/b20_ctgov_postmarketing_studies.csv`
- `results/b20_multiverse_16_specs.csv`
- `results/ema_smpc_24_parsed.json`
- `results/openfda_spl_per_nme_26.json`
- `results/openfda_spl_generic_clusters.json`
- `results/r_b20_exact_stats.json`
- `results/master_results.json`

### `environment/`
- `environment/manifest_sha256.json`
- `environment/python_environment.txt`
- `environment/r_session_info.txt`

## Reproduction

All scripts resolve paths automatically relative to the repository root (no hardcoded directory paths).

### Quick Offline Verification (Statistical Models & Vector Figures from Bundled `results/`)

1. Install the Python and R dependencies recorded in `environment/python_environment.txt` and `environment/r_session_info.txt` (`R`: `jsonlite`, `survival`, `cmprsk`, `sandwich`, `lmtest`; `Python`: `numpy`, `pandas`, `matplotlib`).
2. Run the standalone R verification engine and vector figure generator from the repository root:

```bash
Rscript code/02b_r_b20_surv_cmprsk.R
python3 code/04_make_figures.py
```

Outputs are written to `results/r_b20_exact_stats.json`, `environment/r_session_info.txt`, and `figures/Figure_*.pdf`.

### Full End-to-End Raw Archive Re-Harvesting (Optional)

To re-download primary public regulatory archives from live government endpoints before rebuilding `results/`:

```bash
python3 code/01_download_full_data.py && python3 code/01b_refetch_ctgov_v2_paginated.py
python3 code/02_analyze_b20.py
python3 code/04_make_figures.py
```

## License

Released under the MIT License. See `LICENSE` for details.
