# Molecular-context analysis: methods and reference results

The external results in this document describe the original eligibility definition. Corrected external metrics and later sensitivity analyses are available in `../../current/results/`.

## Completed
- Verified original CGGA325 FPKM archive: SHA256 `78f1549f5d369f2381fa11501855929d4b5e493a2d129a3c81af2f522afb186b`, 24,326 genes, 325 samples, all 14 signature genes, all 229 primary-sample records matched. Reconstructed cohort-standardized values agree with archived values (maximum absolute difference 7.1e-15). 137 LGG patients/65 deaths (136/65 IDH matched) eligible for fixed-reference prediction.
- Joined 510/510 TCGA-LGG patients to molecular data. Sample ID, survival, censor indicator, age, sex, grade agree. WHO2021 subset 478/113 deaths; IDH 508/125; WHO + purity 473/113. WHO is retrospective, not a modern prospective diagnosis.
- Custom stable Breslow Cox estimator with analytical gradient and proximal group penalty. New interaction model: four training-standardized mechanism means × two subtype indicators; separate ridge shrinkage; disabled-interaction candidate nests the additive model. Nested CV, 3 repeats × 5 outer × 3 inner folds; matched complete cases/splits; training-only transformations/tuning. No external outcome tuning.
- 375 new outer fits, plus unchanged prior experiment (300 outer fits). Numerical finite-difference gradient error 1.66e-7; statsmodels Breslow coefficient error 2.60e-7; train-only transform invariance and disabled-interaction equivalence checks; 20 Harrell tie checks; 12 independent explicit-loop IPCW/AUC cases; maximum saved inner/outer stationarity residuals below 2e-6. Additional horizon-specific audit compares censoring KM estimates to statsmodels and weighted AUC to sklearn; 1-/3-year AUC/AP and early/late risk ranking exported. scikit-survival was unavailable; not a direct scikit-survival parity test. PH risk-score residual/time diagnostics are exploratory, not proof that all coefficients satisfy PH.
- CGGA693 all 266/98 events, 230/84 unflagged, 235/85 excluding core anomaly. All-eligible primary; QC sensitivity excludes no samples based on survival. CGGA325 strict fixed-reference and cohort-adapted analyses both completed. Paired grade-stratified bootstrap, 500 draws conditional on trained model. IDH matched samples 236/92 and 136/65. All models use historical grades II/III; no assumed external WHO2021 labels. Calibration at one and three years uses frozen TCGA baseline hazard and predictor reference; target censoring estimates only for metrics. 750 held-out fold-time assessments.
- Both prior and expanded pipelines independently rerun from empty result directories in same runtime. 22 prior and 24 Week5 CSV comparisons pass (clean replay tolerances recorded in comparison table). Supplemental horizon audit separately executed. The reference outputs from these replays were preserved.

## Main findings
| Matched experiment | Clinical only | + equal score | + ridge | + group Cox | Molecular clinical | Molecular + equal | Molecular + ridge | Molecular + group |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| WHO2021 | 0.7960 | 0.8103 | 0.8231 | 0.8230 | 0.8352 | 0.8331 | 0.8282 | 0.8298 |
| IDH | 0.7845 | 0.7989 | 0.8090 | 0.8088 | 0.8199 | 0.8202 | 0.8152 | 0.8144 |

WHO + interaction 0.8280; WHO + purity baseline 0.8339, equal 0.8319, ridge/group 0.8324. No consistent incremental advantage after molecular context, not proof of no biological effects. Subtype results descriptive; small event counts (21 oligodendroglioma, 40 IDH-wildtype GBM, 52 astrocytoma).

| Fixed all eligible | Clinical | + equal score | + ridge | + group Cox |
|---|---:|---:|---:|---:|
| CGGA693 (266) | 0.6110 | 0.6300 | 0.6417 | 0.6417 |
| CGGA325 (137) | 0.6824 | 0.7163 | 0.7030 | 0.7030 |

Paired ridge vs clinical: CGGA693 delta 0.0307 (95% CI -0.0142, 0.0704); CGGA325 delta 0.0206 (-0.0136, 0.0546). IDH-matched clinical + IDH vs IDH + ridge: 0.7279 vs 0.7306 (delta 0.0027, CI -0.0211, 0.0227); 0.6876 vs 0.7045 (delta 0.0169, CI 0.0043, 0.0306). Group penalty is selected as zero for the frozen all-eligible fits. Cohort-adapted scaling is sensitivity, not strict fixed-reference validation. The simple equal-weight model is stronger in CGGA325 without IDH.

Internal 3-year Brier: WHO clinical 0.0967, WHO + ridge 0.1007, WHO + group 0.1000, WHO + interactions 0.1003. External 3-year KM 0.7834 (CGGA693) and 0.7719 (CGGA325); frozen ridge mean predicted survival 0.0092 and 0.0164; clinical baseline mean predicted survival 0.8069 and 0.8199. Fixed-reference ranking and absolute-risk transport must be distinguished. Severe calibration failure is a real finding; no recalibration or outcome refit was performed on target cohorts.

## Limitations
- TCGA molecular data and CGGA annotated IDH status are not identical assays; the historical subtype labels are not fully harmonized. CGGA693 vs CGGA325 patient independence not verified beyond distinct sample identifiers. Both external cohorts were previously explored in lab association analyses. No claim of prospectively untouched external validation. Cohort shifts in expression normalization, treatment and baseline risk, small events, informative censoring, bulk admixture, and PH departures remain limitations. Calibration and conditional CIs are descriptive/retrospective; no clinical utility claim.
- The replay verifies the course prediction pipeline from processed inputs, not an entirely new upstream raw-data rebuild. Prior data/signature selection was exploratory. The code does not establish causality or that molecular subtype fully mediates the transcriptomic signal. An earlier interim proposal mentioned a 12-month binary endpoint and immune controls; the final report uses censoring-aware survival outcomes and 1-/3-year metrics, plus existing neuronal/proliferation controls and stability. These do not constitute a newly trained binary classifier or immune-specific analysis.
