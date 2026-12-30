# Tidymodels for bioinformatics

Companion code for the [ArabianBio tutorial](https://arabianbio.info/articles/tidymodels-bioinformatics/).

This R script follows `example_methylation_ML.ipynb` cell by cell, using TCGA-KIRC HumanMethylation450 data to classify tumor and normal tissue. The analysis is deliberately not redesigned.

## Run

Use R >= 4.1 (native pipe support); select an R/Bioconductor release compatible with the packages and the requested curatedTCGAData dataset version 2.0.1. Internet access, substantial RAM and disk space are required for the full methylation matrix. Parallel workers may multiply memory requirements.

```bash
Rscript install_dependencies.R
N_WORKERS=2 Rscript tidymodels_methylation.R
```

The original notebook used 10 workers (the script default). Use fewer workers on memory-limited machines. Plots are written to `results/`; diagnostics and evaluation metrics are printed to the console.

Optional full matrix CSV export (large):

```bash
EXPORT_METHYLATION_CSV=true OUTPUT_DIR=results N_WORKERS=2 Rscript tidymodels_methylation.R
```

## Analysis

- Download KIRC methylation data, retain sample types 01 and 11, and split by patient (80/20).
- Select the 5,000 highest-MAD CpGs using the training set.
- Reproduce boxplots, density plots, delta-beta histogram, feature-size saturation analysis, median-beta logistic baseline and PCA.
- Define the original median imputation, zero-variance removal and normalization recipe.
- Fit elastic net and random forest using `workflow_set()` and `workflow_map()` with 5-fold grouped CV, 3 repeats and a grid of 20.
- Rank by ROC AUC, finalize the winning workflow, and evaluate on the held-out test set with ROC AUC, accuracy, MCC and confusion matrix.

## Changes from the notebook

Only execution-related changes: dependency installation in a separate script; optional full-matrix export with a portable output path; explicit printing of interactive outputs; plot export; configurable worker count. The original seed, code order, feature counts, preprocessing, algorithms and tuning settings are retained. No custom recipe steps or replacement workflow are introduced.

The original MAD selection is performed before CV using all training samples. It excludes the test set but is not fold-specific, so CV performance may be optimistic. This is intentionally preserved for tutorial fidelity. Test-set plots are also retained from the notebook; do not use them to choose models if treating the test set as independent.

The converted script has not been run end-to-end in this environment (R is not installed).
