# Stage-associated gene expression in colorectal cancer: what does adjustment for composition capture?

Analysis code (v1.2.0) for TCGA-COAD/READ, GSE39582, GSE17536 and the single-cell atlas GSE132465. All data are public.

## Run

R 4.5 or newer, Python 3.10 or newer (numpy, pandas, scipy, matplotlib), about 10 GB of disk and 16 GB of RAM.

```r
source("R/00_install.R")   # once
source("run_all.R")        # about 1.5 to 2 hours; set start_at to resume
```

Set the environment variable `CRC_QUICK=1` for a test run with 20 draws instead of 1,000 in the two resampling steps, and `PYTHON` to choose the Python interpreter.

## Scripts

| Script | What it does |
| --- | --- |
| 01a_download.py, clinical_from_json.py, 01b_clean.R | Download and clean every input |
| 02_purity_cms.R, 03_confounding.R | ESTIMATE scores, CMS calls, composition by stage |
| 04_de_tcga.R | DESeq2 models A and B, loss by criterion, default outlier handling as a check |
| 05_panel_gsea.R | Candidate panel, Hallmark GSEA and camera |
| 06_validation.R | Attenuation, pathways, replication and validation-only meta-analysis in the array cohorts |
| 07_survival.R, 08_classifier.R, 09_literature_genes.R | Panel score, stage classifier, 70 literature genes |
| 10_sensitivity.R, 10b_joint_independent.R | Sensitivity analyses, decomposition, expression-independent measures |
| 11_attenuation_replication.R | Unshrunken attenuation, permutation tests of replication |
| 12a_export_voom.R, 12b_null_benchmark.py | Random-covariate benchmark, 1,000 draws per type |
| 13_single_cell.py | Cell type of highest expression |
| 14_figures.R, fig1_flow.py | Figures |

`results/` holds the tables behind the manuscript.

## Changes from v1.1.0

- **Attenuation** now uses unshrunken fold changes. v1.1.0 divided shrunken fold changes and compared them with unshrunken standard errors (0.45 before, 0.57 now).
- **DESeq2 outlier replacement** is off in both models. By default it acted on model A only.
- **EMT FDR** in the sensitivity analyses is corrected over 50 Hallmark sets. v1.1.0 tested one set, so its values were raw P values.
- **ABSOLUTE analysis** is now labelled as keeping CMS, and models with expression-independent measures and no CMS were added.
- **Attenuation and pathways in the validation cohorts** are now reported.
- **Meta-analysis** pools the validation cohorts only; the three-cohort version is kept as a secondary table.
- **Classifier**: one frozen model gives both AUC and calibration, and the plotted curve has gene selection inside the folds.
- **Literature genes**: 30 genes from a gastric cancer study were removed. Two entries, "Yang 2016 (RNA-seq)" and "Yang 2017", were the same cDNA microarray paper (Oncol Lett 2017;14:6071-8). The Kalmar study used arrays, not RNA-seq.
- **Tissue source site test** is now in the code.

## Notes

- Run on 26 December 2026 with R 4.5.3 and DESeq2 1.50.2. With default outlier handling, v1.1.0's gene counts (760, 527, 233, 125) were reproduced exactly.
- CMScaller uses cancer-cell-intrinsic templates. The original CMSclassifier was not run.
- Thresholds in `R/00_config.R` come from an internal protocol that was not publicly registered.
- Code was drafted and run with an AI assistant (Claude, Anthropic) under the authors' direction.
