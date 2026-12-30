#!/usr/bin/env Rscript
options(repos = c(CRAN = "https://cloud.r-project.org"))
cran_pkgs <- c("tidymodels", "dplyr", "ggplot2", "matrixStats", "tidyr",
               "purrr", "scales", "readr", "ranger", "glmnet", "workflowsets", "future")
missing_cran <- cran_pkgs[!vapply(cran_pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_cran)) install.packages(missing_cran)
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
bioc_pkgs <- c("curatedTCGAData", "MultiAssayExperiment", "SummarizedExperiment")
missing_bioc <- bioc_pkgs[!vapply(bioc_pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_bioc)) BiocManager::install(missing_bioc, ask = FALSE, update = FALSE)
