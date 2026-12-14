# Molecular context-aware survival modeling — ML4FG final research package

This directory contains the core Cox estimator and the molecular-context analysis. The original external tables reflect the eligibility definition before sex-label whitespace correction. The updated external tables are in `../current/results/`.

## Contents
- `inputs/`: processed expression/clinical/molecular/QC inputs and the exact CGGA325 raw ZIP. `results/input_hashes.csv` records fingerprints. 
- `cox_core.py`, `extension.py`, `audit.py`, `calibration.py`, `supplemental_audit.py`: complete executable modeling and validation code.
- `results/`: saved outer predictions, coefficients, hyperparameter search, external metrics/paired bootstrap, calibration, numerical checks, and clean replay comparison.
- `figures/`: original analysis figures and paper figures (PNG, SVG and PDF).
- `prior_reference/`: unchanged previous verified course package (run separately for the original 300 outer fits).

## Replay
Extract this ZIP. In this directory, install the pinned Python 3.13 requirements in an appropriate virtual environment (`pip install -r requirements.txt`). Run `python run_all.py`; this creates a fresh `replay/` directory, never overwriting the reference results. If a replay directory already exists, rename it first. The separate prior ZIP contains its own README and reproducible script. To regenerate the paper figures from the reference tables, run `python make_final_figures.py`. 

The prior and expanded modeling pipelines were both replayed from empty result directories in the current environment. 22 prior and 24 expanded result tables were compared successfully. Supplemental time-horizon audit was run separately. Upstream preprocessing of the entire lab data pipeline was not repeated from all raw sources; the course modeling package starts with verified processed data plus raw CGGA325. These are retrospective research results, not a clinical prediction tool.