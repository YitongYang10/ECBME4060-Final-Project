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

The last command is optional and computationally more expensive; it replays 180 matched panel/control fits and corrected external evaluation, not all upstream laboratory analyses. It writes a separate replay directory. See upstream READMEs for earlier model fits and raw-source manifests; raw reconstruction requires separately obtained raw data. The two exploratory scripts were replayed during final report preparation; all seven CSVs matched the archived tables within numerical tolerance. Full model retraining was not repeated during this revision. Original library-check evidence and limitations are preserved.

## Main findings
In the 478 WHO-matched TCGA cases, clinical-only C-index rises from 0.796 to 0.823 after gene-level ridge, but clinical plus WHO (0.8352) is not clearly improved by gene models. The expanded 53-gene comparison likewise does not establish an incremental advantage. Frozen external risk ranking is more robust than absolute survival probability; target gene-mean centering is a transductive proof of concept, not validated patient-level calibration. Findings are retrospective and do not establish causal neural signaling or treatment-response prediction.

## Data and sharing
The shared research archive originates from public TCGA, UCSC Xena, CGGA and published annotations, but the archive also includes lab-derived processed data and historical materials. Use a **private repository** and grant the course instructor access unless redistribution permissions for all contents are confirmed. No public redistribution or license is asserted here. Raw-source availability and original data limitations are recorded in the upstream README and manifest. Preserve the archive layout and checksums for reproduction.
