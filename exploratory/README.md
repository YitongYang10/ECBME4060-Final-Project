# Molecular Context and Survival Analysis

This component examines neuronal-interaction gene expression across molecular glioma subtypes and its association with patient survival.

The exploratory analyses complement the supervised survival models presented in the [final analysis notebook](https://github.com/YitongYang10/ECBME4060-Final-Project/blob/main/ECBME4060_Final_Analysis.ipynb).

## Data

The processed TCGA analysis inputs are included in the [research archive](https://github.com/YitongYang10/ECBME4060-Final-Project/blob/main/ML4FG_Consolidated_Final.zip).

## Computational methods

The analysis uses Python, NumPy, pandas, SciPy, statsmodels, and Matplotlib.

The following commands reproduce the exploratory analyses from the repository root:

```bash
python exploratory/biological_eda.py --root ML4FG_Consolidated_Final --out replay_eda
python exploratory/kaplan_meier.py --root ML4FG_Consolidated_Final --out replay_eda
```

## Results and interpretation

The figures and CSV tables summarize exploratory analyses in the TCGA development cohort. Gene-level tests are adjusted for multiple comparisons across the fourteen-gene panel.

The molecular-subtype survival comparison constitutes a partial methodological reanalysis of the published TCGA approach using a different data freeze and molecular annotations. It does not constitute an exact or independent replication.

These analyses characterize genomic and survival associations rather than establish causal mechanisms or held-out predictive performance.
