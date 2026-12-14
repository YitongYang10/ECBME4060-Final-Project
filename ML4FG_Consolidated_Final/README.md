# Molecular context-aware learning of neuronal–glioma transcriptional signatures for survival prediction
Yitong Yang | COMS 4762 | Columbia College

This research archive accompanies the final report and contains the analysis code, processed data, figures and numerical validation records. The [analysis notebook](https://colab.research.google.com/drive/119bsGCWFQGXEVI02atXkuHLXTeG6qoDw) presents the study in the order of the research questions. The report and presentation are available separately in the [project folder](https://drive.google.com/drive/folders/19KrWMADLDEv8uZdLLBLrcjU8rJrN_3Gl).

## Analysis overview

- A broader 53-gene panel was explored previously, mainly in GBM. The matched sensitivity analysis uses the same 478 molecularly annotated LGG patients and all 15 original outer splits, comparing 53-gene vs 14-gene models and immune markers. The 53-list is reconstructed from the archived 54-gene audit, excluding NTF4 (missing in CGGA), with group sizes 13/12/10/18. No survival-based feature screening. T/myeloid/B scores are literature-informed proxies, not deconvolution. The analysis includes 180 outer fits, all converged; processed-only replay agrees across five result tables (including 17,208 predictions), in the same environment. No stable incremental predictive advantage after WHO and control adjustment. WHO + 53 group is numerically similar to baseline, not proof of superiority.
- Raw TCGA expression/clinical/survival inputs reproduce 510 LGG + 153 GBM patients and all 33 expression columns exactly. WHO annotations match all 634 known labels; 670 molecular rows audited against original mutation, CNA and ABSOLUTE purity sources; 52 cohort-field checks pass including missingness. CGGA325 clinical/primary 229 records and gene z-score reference reconstructed (max difference 7.11e-15). The earlier CGGA693 raw reconstruction is retained. Five sex-label whitespace cases restored: 270 LGG/99 deaths, 133 grade IV/110 deaths, 240 IDH-matched LGG/93 deaths. Updated all 24 expanded and 19 historical frozen Cox configurations, all external subgroup evaluations, 12-month classifier, calibration and target baseline sensitivity on corrected cohorts; no source model re-selection. The 2000 bootstrap comparison uses corrected CGGA693 and unchanged CGGA325 tables.
- Additional analyses include biological grouping, the reduced 11-gene panel, neuronal and proliferation controls, random partitions, Neftel weighting, proportional-hazards diagnostics, a 12-month binary benchmark, calibration decomposition, bootstrap intervals and external validation. Prior Colab replay had two successful runs but 16/53 compared tables differed slightly; four static upstream audit tables not regenerated there. Major mean C results stable; 180/180 Ridge reference and 495/495 Harrell reference pass. Corrected event-before-censor reverse KM; 2,784 original comparable library metrics plus all 66 boundary cases agree. These checks concern the previous audited predictions, rather than new library evaluations of the expanded models. `current/results/current_metric_library_audit.csv` joins exact evidence.
- The complete original Lab analysis is not rerun; genome-wide raw count anomaly discovery and full Neftel single-cell expression processing remain upstream historical Lab components. All course modeling inputs for primary prediction and newly added features have been audited; neither technical causes of CGGA shift nor independent CGGA patient identities can be established from available data.


## Files

| Path | Contents |
|---|---|
| `current/results/` | Matched panel and marker comparisons, corrected external metrics, paired bootstrap estimates, calibration and numerical validation |
| `current/*.py` | Model extensions, frozen external evaluation and raw-input reconstruction |
| `legacy_week5/` | Core Cox implementation, molecular-context analysis, processed inputs and original 300-fit pipeline |
| `legacy_postcolab/` | Supplementary sensitivity analyses, calibration, classification and numerical validation |
| `figures/` | Research figures |
| `documentation/` | Data provenance, environment and checksums |

The directory names preserve executable dependencies. Earlier external results record the original eligibility and censoring conventions. The corrected external estimates in `current/results/` are the results used in the final report.

## Reproducibility

The [Jupyter notebook](https://colab.research.google.com/drive/119bsGCWFQGXEVI02atXkuHLXTeG6qoDw) provides an overview of the completed results and an optional model replay. From the extracted archive root, install `legacy_week5/requirements.txt` in a compatible Python environment and run:

```bash
python run_current.py --workers 4
```

This regenerates the 180 matched panel and marker model fits and corrected external evaluations from the processed inputs. Results are written to `replay_current/` without overwriting reference tables. The scripts for earlier analyses and their execution instructions are in `legacy_week5/README.md` and `legacy_postcolab/README.md`. The original analysis ZIP is preserved in `legacy_week5/prior_reference/` as an executable dependency and historical reference.

For raw-input reconstruction, the source file names and checksums are listed in `documentation/raw_source_manifest.csv`. With those inputs available:

```bash
python run_current.py --raw /path/to/raw --data /path/to/CGGA_archives
```

The two CGGA expression archives are supplied through `--data`. Full genome-wide laboratory preprocessing and Neftel single-cell expression processing are outside the scope of this replay. Numerical differences in near-tied penalty selections may occur across computational environments. The supplementary 180-fit replay was performed within the same environment, whereas the earlier independent Colab audit compared a separate environment.

## Scientific limitations

The analyses are retrospective. CGGA patient overlap cannot be excluded. Bulk marker scores are not direct measurements of cell fractions, and the association between expression and molecular subtype does not establish mediation or causality. Target-cohort expression centering and baseline recalibration are exploratory adaptations, not evidence of clinical deployment. Proportional-hazards diagnostics identify deviations in some models.
