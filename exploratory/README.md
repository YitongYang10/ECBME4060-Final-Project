# Molecular context and survival exploration

The analysis extends the shared neuronal–glioma study with exploratory molecular-subtype distributions, per-gene comparisons and Kaplan–Meier survival analyses. The input data are distributed in the [research archive](https://drive.google.com/file/d/1_JZ5ovyY2WNRUym99mDH2GHgkenLE2iY/view). The [computational notebook](https://colab.research.google.com/drive/119bsGCWFQGXEVI02atXkuHLXTeG6qoDw) contains the original predictive evaluation and signature-stratified survival analysis.

The scripts use Python with NumPy, pandas, SciPy, statsmodels and Matplotlib. The input root is the extracted `ML4FG_Consolidated_Final` directory.

```bash
python biological_eda.py --root /path/to/ML4FG_Consolidated_Final --out results
python kaplan_meier.py --root /path/to/ML4FG_Consolidated_Final --out results
```

The figures and CSV tables report exploratory analyses in the TCGA development cohort. Gene-level tests are adjusted across the fourteen-gene panel. The molecular-subtype survival comparison is a partial reanalysis of the published TCGA approach with a different data freeze and annotations, not exact replication. The model fits and external evaluation are unchanged.
