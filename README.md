# ECBME 4060 — Final project: glioma survival prediction
Yitong Yang (yy3684), Columbia College

## Research question
Can a literature-informed neuronal-interaction expression panel add prognostic information beyond clinical and molecular glioma predictors? The study compares equal-weight, ridge, group-penalized and context-interaction Cox models; evaluates clinical and molecular baselines with matched nested CV; and tests frozen cross-cohort discrimination and probability calibration. The 14-, 11- and 53-gene representations are retrospective sensitivity analyses, not an optimized panel-size study.

## Contents and execution
- `ECBME4060_Final_Analysis.ipynb`: course-specific notebook with problem description, code, archived model outputs, and molecular-context exploration. Open locally or in Colab. Keep the exact upstream ZIP beside the notebook (or set `ARCHIVE_PATH`). The notebook checks the pinned SHA-256 before extracting.
- `ML4FG_Consolidated_Final.zip`: original, unchanged shared research archive (SHA-256 `531603bec0ae74a8dde0fb70063c6c3fb9017b2d631f7ccd894505a01af68645`).
- `ML4FG_Consolidated_Final/`: unpacked source code, processed inputs, figures, reference tables, validation records, and original analysis documentation. The core Cox estimator is `legacy_week5/cox_core.py`. Corrected external and expanded panel results are under `current/results/`.
- `exploratory/`: InfoSci molecular context and Kaplan–Meier scripts, original CSVs and figures.
- `requirements.txt`: archived modeling environment; see upstream `documentation/environment.json` for Python and optional validation packages.

Run from this directory in a compatible Python environment (archived Python 3.13):

```bash
python -m pip install -r requirements.txt
python exploratory/biological_eda.py --root ML4FG_Consolidated_Final --out replay_eda
python exploratory/kaplan_meier.py --root ML4FG_Consolidated_Final --out replay_eda
python ML4FG_Consolidated_Final/run_current.py --workers 4
```

The last command is optional and computationally more expensive; it replays 180 matched panel/control fits and corrected external evaluation, not all upstream laboratory analyses. It writes a separate replay directory. See upstream READMEs for earlier model fits and raw-source manifests; raw reconstruction requires separately obtained raw data. Independent execution of the two exploratory scripts confirmed that all seven CSVs matched the archived tables within numerical tolerance. The notebook presents archived model results by default, with optional computational replay. Original library-check evidence and limitations are preserved.

## Main findings
In the 478 WHO-matched TCGA cases, clinical-only C-index rises from 0.796 to 0.823 after gene-level ridge, but clinical plus WHO (0.8352) is not clearly improved by gene models. The expanded 53-gene comparison likewise does not establish an incremental advantage. Frozen external risk ranking is more robust than absolute survival probability; target gene-mean centering is a transductive proof of concept, not validated patient-level calibration. Findings are retrospective and do not establish causal neural signaling or treatment-response prediction.

## Data and code availability

The analyses use publicly available TCGA expression and clinical data accessed through UCSC Xena, CGGA mRNAseq 693 and mRNAseq 325 datasets, and published molecular annotations.

This repository contains the processed analysis inputs, Jupyter notebook, custom survival-model implementation, exploratory analysis scripts, reference results, figures, and reproducibility documentation.

Original data sources, input checksums, and methodological limitations are documented in the [research archive](ML4FG_Consolidated_Final/README.md) and [raw-source manifest](ML4FG_Consolidated_Final/documentation/raw_source_manifest.csv). Original datasets remain subject to their respective terms of use.
