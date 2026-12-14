# ECBME 4060 — Final Project: Glioma Survival Prediction

Yitong Yang (yy3684), Columbia College

## Research question

Can a literature-informed neuronal-interaction expression panel add prognostic information beyond established clinical and molecular predictors in glioma?

This study compares equal-weight expression scores, ridge Cox regression, mechanism-based group regularization, and molecular-context interactions using matched nested cross-validation. External cohort evaluation examines both risk discrimination and survival probability calibration.

Alternative 11- and 53-gene panels assess sensitivity to gene selection and composition rather than establishing an optimal panel size.

## Repository contents

- [`ECBME4060_Final_Analysis.ipynb`](ECBME4060_Final_Analysis.ipynb): Research question, computational methods, genomic analyses, model results, and scientific interpretation.
- `ML4FG_Consolidated_Final.zip`: Original research archive with verified SHA-256 checksum.
- `ML4FG_Consolidated_Final/`: Model implementation, processed datasets, reference results, figures, and numerical validation records.
- `exploratory/`: Molecular-subtype expression analyses and Kaplan–Meier survival analyses.
- `requirements.txt`: Computational dependencies.

Historical directory names are retained for reproducibility and compatibility with the original analysis pipeline.

## Reproducibility

The analysis notebook supports local Jupyter and Google Colab execution. The accompanying research archive contains the processed inputs and reference results, with integrity verified using SHA-256.

The following commands reproduce the exploratory analyses and optionally replay supplementary survival-model experiments from the repository root in a compatible Python environment.

```bash
python -m pip install -r requirements.txt
python exploratory/biological_eda.py --root ML4FG_Consolidated_Final --out replay_eda
python exploratory/kaplan_meier.py --root ML4FG_Consolidated_Final --out replay_eda
python ML4FG_Consolidated_Final/run_current.py --workers 4
```

The optional final command regenerates 180 matched panel and control model fits and the corrected external evaluations in a separate output directory.

Independent execution of the two exploratory scripts reproduced all seven reference CSV tables within numerical tolerance. The notebook displays archived model results by default. Original numerical validation records and methodological limitations are included in the research archive.

Full upstream raw-data preprocessing and complete model retraining are outside the scope of this replay.

## Main findings

Among 478 WHO-matched TCGA patients, gene-level ridge regression increased the clinical-only C-index from 0.796 to 0.823. However, adding gene expression did not consistently improve the clinical-plus-WHO baseline of 0.8352.

Expanding the primary panel from 14 to 53 genes likewise did not establish a clear incremental advantage after molecular adjustment.

External evaluation demonstrated that risk discrimination was more robust than absolute survival probability calibration. Target gene-mean centering improved population-level probability agreement without changing risk ranking.

These retrospective findings do not establish causal neuronal signaling, clinical validity, or treatment-response prediction.

## Data and code availability

The analyses use publicly available TCGA expression and clinical data accessed through UCSC Xena, CGGA mRNAseq 693 and mRNAseq 325 datasets, and published molecular annotations.

The repository contains the processed analysis inputs, Jupyter notebook, custom survival-model implementation, exploratory analysis scripts, reference results, figures, and reproducibility documentation.

Original data sources and input checksums are documented in the [research archive](ML4FG_Consolidated_Final/README.md) and [raw-source manifest](ML4FG_Consolidated_Final/documentation/raw_source_manifest.csv). Original datasets remain subject to their respective terms of use.

## Contribution

Yitong Yang (yy3684), sole student contributor (100%): research design, genomic and survival analyses, model implementation and evaluation, interpretation, and presentation.

The associated research at the Rabadan Lab at Columbia University provided the literature-informed gene signature, harmonized cohorts, and initial association analyses.
