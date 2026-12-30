# Machine Learning for Bioinformatics with Tidymodels

A reproducible R workflow for classifying tumor and normal kidney tissue using DNA methylation profiles from TCGA-KIRC (Kidney Renal Clear Cell Carcinoma).

This repository accompanies the Arabic tutorial published on **[ArabianBio | المعلوماتية الحيوية بالعربية](https://arabianbio.info/)**:

**[Tidymodels for Bioinformatics](https://arabianbio.info/articles/tidymodels-bioinformatics/)**

## Overview

The example demonstrates the main components of the Tidymodels ecosystem (`rsample`, `recipes`, `parsnip`, `workflows`, `workflowsets`, `dials`, `tune`, and `yardstick`) in a high-dimensional bioinformatics setting.

```mermaid
flowchart TD
    A[TCGA-KIRC methylation beta values] --> B[Patient-level train/test split]
    B --> C[Training set]
    B --> H[Held-out test set]
    C --> D[Grouped cross-validation and fold-local MAD selection]
    D --> E[Median imputation, zero variance filtering, normalization]
    E --> F[Elastic net and random forest tuning]
    F --> G[Select best model by CV ROC AUC]
    C --> I[Select top CpGs on full training set]
    G --> J[Refit winning model]
    I --> J
    J --> K[Held-out evaluation]
    H --> K
```

## Repository structure

```text
tidymodels-bioinformatics/
├── README.md
├── tidymodels_methylation.R
└── .gitignore
```

## Requirements

- R 4.1 or later (a current R release and a compatible Bioconductor release are recommended).
- CRAN packages: `tidymodels`, `workflowsets`, `matrixStats`, `glmnet`, `ranger`, `future`, `readr`, `ggplot2`, `tidyr`, `dplyr`, `tibble`.
- For automatic TCGA retrieval: `curatedTCGAData`, `MultiAssayExperiment`, `SummarizedExperiment` (Bioconductor).
- Internet access for initial package installation and TCGA data retrieval. The synthetic example does not require TCGA data.
- Full methylation analysis requires substantial disk space, RAM and computation; start with the demo and quick modes.

## Quick start

Open a terminal in the repository directory.

### 1. Synthetic-data example

```bash
Rscript tidymodels_methylation.R --demo --install
```

This installs missing dependencies and runs the workflow on a small synthetic dataset. The default output directory is `results_demo/`. No TCGA data is downloaded.

### 2. Quick analysis of real data

```bash
Rscript tidymodels_methylation.R --quick --install
```

The script retrieves TCGA-KIRC HumanMethylation450 data through `curatedTCGAData` (version 2.0.1) and uses a reduced number of CpGs and tuning combinations.

### 3. Full analysis

```bash
Rscript tidymodels_methylation.R --install
```

After packages have been installed, omit `--install`. By default, the full workflow selects 5,000 CpGs and performs five-fold grouped cross-validation with three repeats and 20 tuning configurations per model.

To use parallel workers and change the output directory:

```bash
N_WORKERS=4 OUTPUT_DIR=results/full Rscript tidymodels_methylation.R
```

### 4. Use a local methylation matrix

```bash
BETA_RDS=/path/to/beta_matrix.rds Rscript tidymodels_methylation.R --quick --install
```

The RDS must contain a numeric matrix (or compatible matrix-like assay) with CpGs as rows and samples as columns, unique row and column names, and TCGA-style sample barcodes. The workflow uses sample-type codes `01` (primary solid tumor) and `11` (solid tissue normal). Both classes must be present. This option bypasses the TCGA download; it does not support arbitrary non-TCGA sample identifiers without adapting the metadata logic.

## Configuration

Environment variables (shown with full-run defaults):

| Variable | Default | Description |
| --- | --- | --- |
| `N_CPG` | `5000` | Number of selected CpGs; quick: 500, demo: 50 |
| `N_WORKERS` | `1` | Parallel workers for tuning |
| `GRID_SIZE` | `20` | Tuning grid size per model; quick/demo: 4 |
| `SEED` | `123` | Random seed |
| `STRICT_CV` | `true` | Recalculate MAD ranking inside each CV analysis fold |
| `PLOT_EDA` | `true` | Generate exploratory plots |
| `OUTPUT_DIR` | `results` | Results directory; demo: `results_demo` |
| `BETA_RDS` | unset | Path to a local methylation assay |

Quick and demo modes use three folds and one repeat. `--help` prints the command-line usage.

## Methodology

1. Retain primary tumor and solid tissue normal samples; derive patient identifiers from TCGA barcodes.
2. Split at patient level (approximately 80% training, 20% testing) so samples from the same patient cannot cross the train/test boundary.
3. Rank CpGs using median absolute deviation (MAD), reading the methylation matrix in blocks.
4. In the default strict CV mode, select CpGs independently inside each CV analysis fold. The final model uses CpGs selected using the full outer training set.
5. Fit preprocessing recipes using training data only (median imputation, zero-variance removal and normalization).
6. Tune elastic net logistic regression (`glmnet`) and random forest (`ranger`), using grouped CV and ROC AUC to rank candidate models.
7. Refit the winning configuration on the outer training set and evaluate on the untouched test set. Tumor is the positive class.
8. Compare with a one-feature median methylation logistic regression baseline.

The alternative `STRICT_CV=false` reproduces the notebook-style selection of a common set of CpGs using the entire outer training set before CV. The default is preferable for estimating CV performance without assessment-fold information contributing to feature selection.

## Output files

The following files are written under `OUTPUT_DIR`:

| File | Description |
| --- | --- |
| `sample_split.csv` | Patient-level train/test assignments |
| `selected_cpgs.csv` | Final training-set CpGs and MAD scores |
| `cv_selected_cpgs.csv` | Fold-specific CpG selections (strict CV only) |
| `delta_beta.csv`, `delta_beta_summary.csv` | Descriptive training methylation differences |
| `cv_metrics.csv`, `model_ranking.csv` | Cross-validation performance and model ranking |
| `best_parameters.csv` | Winning model hyperparameters |
| `test_predictions.csv`, `test_metrics.csv` | Held-out test predictions and metrics |
| `confusion_matrix.csv`, `roc_curve.csv` | Evaluation data |
| `baseline_metrics.csv`, `baseline_predictions.csv` | Baseline comparison |
| `final_model.rds`, `baseline_model.rds` | Fitted model objects |
| `workflow_results.rds` | Tuning results |
| `sessionInfo.txt`, `run_settings.txt` | Package versions and run configuration |

The workflow exports evaluation plots as PNG and PDF; when EDA is enabled, it also produces beta-value boxplots, density plots, feature saturation plots, and PCA plots and corresponding data where applicable.

## Reuse a trained model

Provide a data frame `new_samples` with a `PatientID` column and numeric beta-value columns matching the selected CpGs:

```r
model <- readRDS("results/final_model.rds")
selected <- read.csv("results/selected_cpgs.csv")$CpG
stopifnot(all(c("PatientID", selected) %in% names(new_samples)))
predict(model, new_data = new_samples[, c("PatientID", selected)], type = "prob")
```

## References

- [ArabianBio tutorial](https://arabianbio.info/articles/tidymodels-bioinformatics/)
- [Tidymodels](https://www.tidymodels.org/)
- [Tidy Modeling with R](https://www.tmwr.org/)
- [curatedTCGAData](https://bioconductor.org/packages/curatedTCGAData/)
- [The Cancer Genome Atlas](https://www.cancer.gov/ccg/research/genome-sequencing/tcga)

## Scope and reproducibility

This is an educational tumor-versus-normal tissue classification example, not a validated clinical cancer screening model. Performance on a held-out TCGA subset does not establish external clinical generalizability. The workflow records package versions at runtime; it does not provide a pinned environment or a guaranteed reproduction of previously reported metrics. Run the synthetic example before using the full analysis.

The repository contains the standalone script, not the original notebook, raw data, third-party illustrations, or precomputed outputs. No software license has been selected yet.
