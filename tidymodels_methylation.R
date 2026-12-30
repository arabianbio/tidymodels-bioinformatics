#!/usr/bin/env Rscript
# ArabianBio: Machine learning with tidymodels (TCGA-KIRC methylation)
# Source: example_methylation_ML.ipynb
# Notebook code and cell order preserved; only script execution adaptations.
# Install dependencies first: Rscript install_dependencies.R

output_dir <- Sys.getenv("OUTPUT_DIR", "results")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)


# ---- Notebook cell 1: Load libraries ----

library(tidymodels)
library(curatedTCGAData)
library(MultiAssayExperiment)
library(SummarizedExperiment)
library(dplyr)
library(ggplot2)


# ---- Notebook cell 2: Download TCGA-KIRC methylation data ----

kirc <- curatedTCGAData(
  diseaseCode = "KIRC",
  assays = "Methylation_methyl450",
  version = "2.0.1",
  dry.run = FALSE
)


# ---- Notebook cell 3: Inspect assays ----

print(assays(kirc))


# ---- Notebook cell 4: Extract beta matrix ----

meth_se <- experiments(kirc)[[1]]
beta <- assay(meth_se)

print(dim(beta))


# ---- Notebook cell 5: Inspect beta values ----

options(width = 200)
print(beta[1:5,1:5])


# ---- Notebook cell 6: Identify sample types ----

sample_ids <- colnames(beta)
sample_type <- substr(sample_ids, 14, 15)

print(table(sample_type))


# ---- Notebook cell 7: Filter tumor and normal samples ----

keep <- sample_type %in% c("01", "11")
beta <- beta[, keep, drop = FALSE]
sample_ids <- sample_ids[keep]
sample_type <- sample_type[keep]


# ---- Notebook cell 8: Identify patients ----

 patient_id <- substr(sample_ids, 1, 12)
print(table(patient_id) |> table())


# ---- Notebook cell 9: Construct methylation data ----

meth_data <- as_tibble(
  t(as.matrix(beta)),
  .name_repair = "minimal"
) |>
  mutate(
    PatientID = patient_id,
    Class = factor(
      if_else(sample_type == "01", "Tumor", "Normal"),
      levels = c("Tumor", "Normal")
    )
  )


# ---- Notebook cell 10: Split data by patient ----

set.seed(123)

data_split <- group_initial_split(
  meth_data,
  group = PatientID,
  prop = 0.8
)

train_data <- training(data_split)
test_data <- testing(data_split)

print(table(train_data$Class))
print(table(test_data$Class))


# ---- Notebook cell 11: Optional CSV export ----

# The original notebook exported the entire methylation matrix to a local path.
# Optional here because the full CSV is very large and is not used downstream.
if (tolower(Sys.getenv("EXPORT_METHYLATION_CSV", "false")) == "true") {
  meta_data2 <- meth_data |>
    select(-PatientID)
  print(colnames(meta_data2))
  readr::write_csv(meta_data2, file.path(output_dir, "methylation_data.csv"))
}


# ---- Notebook cell 12: Check patient overlap ----

print(intersect(
  unique(train_data$PatientID),
  unique(test_data$PatientID)
))


# ---- Notebook cell 13: Select top 5,000 CpGs by MAD ----

library(matrixStats)

# Identify CpG columns
cpg_cols <- setdiff(names(train_data), c("PatientID", "Class"))

# Calculate MAD using training samples only
cpg_mad <- colMads(as.matrix(train_data[, cpg_cols]), na.rm = TRUE)

# Select the top 5,000 most variable CpGs
top_cpgs <- cpg_cols[order(cpg_mad, decreasing = TRUE)[1:5000]]


# ---- Notebook cell 14: Subset training and test data ----

train_data <- training(data_split) |>
  select(PatientID, all_of(top_cpgs), Class)

test_data <- testing(data_split) |>
  select(PatientID, all_of(top_cpgs), Class)


# ---- Notebook cell 15: Inspect dimensions ----

print(dim(train_data))
print(dim(test_data))


# ---- Notebook cell 16: Sample median methylation boxplot ----

library(dplyr)
library(tidyr)
library(ggplot2)

# Original train/test metadata
train_meta <- training(data_split) |> select(PatientID, Class)
test_meta <- testing(data_split) |> select(PatientID, Class)

# Reconstruct sample identifiers in the same order as beta
sample_meta <- tibble(
  SampleID = colnames(beta),
  PatientID = patient_id,
  Class = factor(if_else(sample_type == "01", "Tumor", "Normal"),
                 levels = c("Tumor", "Normal"))
)

# Identify samples belonging to each split, using original row order
train_idx <- which(sample_meta$PatientID %in% train_meta$PatientID)
test_idx <- which(sample_meta$PatientID %in% test_meta$PatientID)

# Summarize beta values per sample, avoiding a huge long-format matrix
make_beta_summary <- function(cpgs, idx, feature_set, split) {
  x <- as.matrix(beta[cpgs, idx, drop = FALSE])

  tibble(
    SampleID = colnames(x),
    Class = sample_meta$Class[idx],
    MedianBeta = matrixStats::colMedians(x, na.rm = TRUE),
    FeatureSet = feature_set,
    Dataset = split
  )
}

plot_data <- bind_rows(
  make_beta_summary(rownames(beta), train_idx, "All CpGs", "Training"),
  make_beta_summary(rownames(beta), test_idx, "All CpGs", "Test"),
  make_beta_summary(top_cpgs, train_idx, "Top 5,000 MAD CpGs", "Training"),
  make_beta_summary(top_cpgs, test_idx, "Top 5,000 MAD CpGs", "Test")
)

p_boxplot <- ggplot(plot_data, aes(x = Class, y = MedianBeta, fill = Class)) +
  geom_boxplot(width = 0.55, outlier.alpha = 0.4) +
  facet_grid(FeatureSet ~ Dataset) +
  scale_fill_manual(values = c("Tumor" = "#28624f", "Normal" = "#DDA767")) +
  coord_cartesian(ylim = c(0, 1)) +
  labs(
    x = NULL,
    y = "Median DNA methylation (Beta value)",
    title = "DNA Methylation: Tumor vs Normal",
    subtitle = "All CpGs versus top 5,000 most variable CpGs (MAD)"
  ) +
  theme_bw(base_size = 12) +
  theme(
    legend.position = "none",
    strip.background = element_rect(fill = "#f0f4f2"),
    panel.grid.minor = element_blank()
  )
print(p_boxplot)
ggsave(file.path(output_dir, "beta_boxplot.png"), plot = p_boxplot, width = 10, height = 8, dpi = 300)


# ---- Notebook cell 17: Methylation density ----

 
# Randomly sample CpG measurements for a manageable density plot
set.seed(123)

make_density_data <- function(cpgs, idx, feature_set, split, n_cpg = 1000) {
  sampled <- sample(cpgs, min(n_cpg, length(cpgs)))
  x <- as.matrix(beta[sampled, idx, drop = FALSE])

  tibble(
    Beta = as.vector(x),
    Class = rep(as.character(sample_meta$Class[idx]), each = nrow(x)),
    FeatureSet = feature_set,
    Dataset = split
  )
}

density_data <- bind_rows(
  make_density_data(rownames(beta), train_idx, "All CpGs", "Training"),
  make_density_data(rownames(beta), test_idx, "All CpGs", "Test"),
  make_density_data(top_cpgs, train_idx, "Top 5,000 MAD CpGs", "Training"),
  make_density_data(top_cpgs, test_idx, "Top 5,000 MAD CpGs", "Test")
)

p_density <- ggplot(density_data, aes(x = Beta, color = Class)) +
  geom_density(linewidth = 0.9, na.rm = TRUE) +
  facet_grid(FeatureSet ~ Dataset) +
  scale_color_manual(values = c("Tumor" = "#28624f", "Normal" = "#DDA767")) +
  labs(x = "DNA methylation Beta value", y = "Density") +
  theme_bw(base_size = 12)
print(p_density)
ggsave(file.path(output_dir, "beta_density.png"), plot = p_density, width = 10, height = 8, dpi = 300)


# ---- Notebook cell 18: Differential methylation histogram ----

library(dplyr)
library(ggplot2)

# Use the original training set before the 5,000-CpG reduction
train_full <- training(data_split)

tumor_idx <- train_full$Class == "Tumor"
normal_idx <- train_full$Class == "Normal"

# Selected CpGs only
meth <- as.matrix(train_full[, top_cpgs])

delta_beta <- colMeans(meth[tumor_idx, , drop = FALSE], na.rm = TRUE) -
              colMeans(meth[normal_idx, , drop = FALSE], na.rm = TRUE)

delta_data <- tibble(
  CpG = names(delta_beta),
  DeltaBeta = as.numeric(delta_beta)
)

p_delta <- ggplot(delta_data, aes(x = DeltaBeta)) +
  geom_histogram(bins = 60, fill = "#28624f", color = "white") +
  geom_vline(xintercept = 0, linetype = "dashed") +
  labs(
    title = "Differential Methylation of Top 5,000 MAD CpGs",
    x = expression(Delta * beta ~ "(Tumor - Normal)"),
    y = "Number of CpG sites"
  ) +
  theme_minimal()
print(p_delta)
ggsave(file.path(output_dir, "delta_beta.png"), plot = p_delta, width = 10, height = 8, dpi = 300)


# ---- Notebook cell 19: Summarize differential methylation ----

print(delta_data |>
  summarise(
    Hypomethylated = sum(DeltaBeta < -0.2, na.rm = TRUE),
    Hypermethylated = sum(DeltaBeta > 0.2, na.rm = TRUE),
    Small_difference = sum(abs(DeltaBeta) <= 0.2, na.rm = TRUE),
    Median_DeltaBeta = median(DeltaBeta, na.rm = TRUE)
  ))


# ---- Notebook cell 20: Define preprocessing recipe ----

meth_recipe <- recipe(Class ~ ., data = train_data) |>
  update_role(PatientID, new_role = "id variable") |>
  step_impute_median(all_numeric_predictors()) |>
  step_zv(all_numeric_predictors()) |>
  step_normalize(all_numeric_predictors())


# ---- Notebook cell 21: MAD feature-size saturation ----

library(matrixStats)
library(dplyr)
library(tidyr)
library(ggplot2)

train_full <- training(data_split)

# Rank all CpGs by MAD using the training data
cpg_cols <- intersect(rownames(beta), names(train_full))
train_matrix <- as.matrix(train_full[, cpg_cols, drop = FALSE])

mad_scores <- colMads(train_matrix, na.rm = TRUE)
mad_scores[!is.finite(mad_scores)] <- -Inf

mad_order <- cpg_cols[order(mad_scores, decreasing = TRUE)]

# Compare progressively larger feature sets
thresholds <- seq(5000, 20000, by = 2500)

saturation_results <- purrr::map_dfr(thresholds, function(n) {
  cpGs <- head(mad_order, n)
  x <- train_matrix[, cpGs, drop = FALSE]

  tumor <- train_full$Class == "Tumor"
  normal <- train_full$Class == "Normal"

  # Average methylation at each CpG
  tumor_mean <- colMeans(x[tumor, , drop = FALSE], na.rm = TRUE)
  normal_mean <- colMeans(x[normal, , drop = FALSE], na.rm = TRUE)
  delta <- tumor_mean - normal_mean

  # Per-sample median beta values
  sample_medians <- rowMedians(x, na.rm = TRUE)

  tibble(
    n_CpGs = n,
    Tumor_median = median(sample_medians[tumor], na.rm = TRUE),
    Normal_median = median(sample_medians[normal], na.rm = TRUE),
    Median_gap = median(sample_medians[normal], na.rm = TRUE) -
                 median(sample_medians[tumor], na.rm = TRUE),
    Mean_abs_delta = mean(abs(delta), na.rm = TRUE),
    Prop_diff_02 = mean(abs(delta) > 0.2, na.rm = TRUE),
    Median_delta = median(delta, na.rm = TRUE)
  )
})

print(saturation_results)


# ---- Notebook cell 22: Plot saturation ----

p_saturation <- saturation_results |>
  select(n_CpGs, Median_gap, Mean_abs_delta, Prop_diff_02) |>
  pivot_longer(-n_CpGs, names_to = "Metric", values_to = "Value") |>
  ggplot(aes(x = n_CpGs, y = Value)) +
  geom_line(color = "#28624f", linewidth = 1) +
  geom_point(color = "#28624f", size = 2.5) +
  facet_wrap(~Metric, scales = "free_y", ncol = 1) +
  scale_x_continuous(breaks = thresholds, labels = scales::label_comma()) +
  labs(x = "Number of top MAD CpGs", y = NULL,
       title = "Saturation of DNA Methylation Differences") +
  theme_bw(base_size = 12)
print(p_saturation)
ggsave(file.path(output_dir, "saturation.png"), plot = p_saturation, width = 10, height = 8, dpi = 300)


# ---- Notebook cell 23: Single-feature logistic regression baseline ----

library(matrixStats)
library(tidymodels)

train_full <- training(data_split)
test_full <- testing(data_split)

# Calculate sample-level median methylation
train_simple <- tibble(
  MedianBeta = rowMedians(as.matrix(train_full[, top_cpgs]), na.rm = TRUE),
  Class = train_full$Class
)

test_simple <- tibble(
  MedianBeta = rowMedians(as.matrix(test_full[, top_cpgs]), na.rm = TRUE),
  Class = test_full$Class
)

# Fit a one-feature logistic regression
simple_model <- logistic_reg() |>
  set_engine("glm") |>
  set_mode("classification") |>
  fit(Class ~ MedianBeta, data = train_simple)

# Predict on independent test samples
simple_predictions <- bind_cols(
  test_simple,
  predict(simple_model, test_simple, type = "class"),
  predict(simple_model, test_simple, type = "prob")
)

print(metric_set(roc_auc, accuracy, mcc)(
  simple_predictions,
  truth = Class,
  estimate = .pred_class,
  .pred_Tumor
))


# ---- Notebook cell 24: PCA across feature sizes ----

library(matrixStats)
library(purrr)
library(dplyr)
library(ggplot2)

mad_sizes <- c(50, 100,500, 1000, 5000, 10000, 20000,25000)

pca_results <- map_dfr(mad_sizes, function(n) {

  selected_cpgs <- head(mad_order, n)
  x <- as.matrix(train_full[, selected_cpgs, drop = FALSE])

  # Replace infinite values with NA
  x[!is.finite(x)] <- NA_real_

  # Impute missing values using each CpG's median
  medians <- colMedians(x, na.rm = TRUE)

  # Remove CpGs without a valid median
  valid <- is.finite(medians)
  x <- x[, valid, drop = FALSE]
  medians <- medians[valid]

  for (j in seq_len(ncol(x))) {
    x[is.na(x[, j]), j] <- medians[j]
  }

  # Remove zero-variance CpGs before scaling
  sds <- colSds(x)
  x <- x[, is.finite(sds) & sds > 0, drop = FALSE]

  # PCA
  pca <- prcomp(x, center = TRUE, scale. = TRUE)

  var_exp <- pca$sdev^2 / sum(pca$sdev^2)

  tibble(
    Class = train_full$Class,
    PatientID = train_full$PatientID,
    n_CpGs = paste0("Top ", format(n, big.mark = ","), " MAD CpGs"),
    PC1 = pca$x[, 1],
    PC2 = pca$x[, 2],
    PC1_var = var_exp[1],
    PC2_var = var_exp[2]
  )
})


# ---- Notebook cell 25: Plot PCA ----

pca_results$n_CpGs = factor(pca_results$n_CpGs, levels = unique(pca_results$n_CpGs))

p = ggplot(pca_results, aes(x = PC1, y = PC2, color = Class)) +
  geom_point(size = 2.5, alpha = 0.8) +
  facet_wrap(~ n_CpGs, scales = "free") +
  labs(
    title = "PCA of Training Samples Using Different Numbers of Top MAD CpGs",
    x = "PC1",
    y = "PC2"
  ) +
  ## use nicer distinct colors for tumor vs normal
  scale_color_manual(values = c("Tumor" = "#fdb462", "Normal" = "#a6cee3")) +
  theme_bw(base_size = 12)

  ggsave(file.path(output_dir, "pca_results.png"), p, width = 10, height = 8)
print(p)


# ---- Notebook cell 26: Package installation ----

# install.packages("ranger")  # Moved to install_dependencies.R.


# ---- Notebook cell 27: Elastic net model ----

elastic_model <- logistic_reg(
  penalty = tune(),
  mixture = tune()
) |>
  set_engine("glmnet") |>
  set_mode("classification")


# ---- Notebook cell 28: Random forest model ----

rf_model <- rand_forest(
  mtry = tune(),
  trees = tune(),
  min_n = tune()
) |>
  set_engine("ranger") |>
  set_mode("classification")


# ---- Notebook cell 29: Define workflows ----

elastic_workflow <- workflow() |>
  add_recipe(meth_recipe) |>
  add_model(elastic_model)
  
rf_workflow <- workflow() |>
  add_recipe(meth_recipe) |>
  add_model(rf_model)


# ---- Notebook cell 30: Create workflow set ----

library(workflowsets)

model_workflows <- workflow_set(
  preproc = list(meth = meth_recipe),
  models = list(
    elastic_net = elastic_model,
    random_forest = rf_model
  )
)

print(model_workflows$wflow_id)


# ---- Notebook cell 31: Grouped cross-validation ----

set.seed(123)

cv_folds <- group_vfold_cv(
  train_data,
  group = PatientID,
  v = 5,
  repeats = 3,
  balance = "observations"
)


# ---- Notebook cell 32: Inspect cross-validation folds ----

print(lapply(cv_folds$splits, function(s) {
  table(assessment(s)$Class)
}))


# ---- Notebook cell 33: Parallel processing ----

library(future)
plan(multisession, workers = as.integer(Sys.getenv("N_WORKERS", "10")))


# ---- Notebook cell 34: Tune workflows ----

workflow_results <- model_workflows |>
  workflow_map(
    fn = "tune_grid",
    resamples = cv_folds,
    grid = 20,
    metrics = metric_set(roc_auc, accuracy, mcc),
    control = control_grid(parallel_over = "everything"),
    verbose = TRUE,
    seed = 123
  )


# ---- Notebook cell 35: Rank models ----

print(rank_results(
  workflow_results,
  rank_metric = "roc_auc",
  select_best = TRUE
))


# ---- Notebook cell 36: Plot cross-validation results ----

p_cv <- autoplot(
  workflow_results,
  metric = "roc_auc",
  select_best = FALSE
)
print(p_cv)
ggsave(file.path(output_dir, "cv_results.png"), plot = p_cv, width = 10, height = 8, dpi = 300)


# ---- Notebook cell 37: Fit and evaluate final model ----

# Select the best workflow
ranking <- rank_results(
  workflow_results,
  rank_metric = "roc_auc",
  select_best = TRUE
)

best_id <- ranking$wflow_id[1]

best_results <- extract_workflow_set_result(workflow_results, best_id)
best_workflow <- extract_workflow(workflow_results, best_id)

# Finalize and fit
best_params <- select_best(best_results, metric = "roc_auc")
final_workflow <- finalize_workflow(best_workflow, best_params)
final_model <- fit(final_workflow, data = train_data)

# Evaluate on the held-out test set
test_predictions <- bind_cols(
  test_data |> select(Class),
  predict(final_model, new_data = test_data),
  predict(final_model, new_data = test_data, type = "prob")
)

print(roc_auc(test_predictions, truth = Class, .pred_Tumor))
print(accuracy(test_predictions, truth = Class, estimate = .pred_class))
print(mcc(test_predictions, truth = Class, estimate = .pred_class))
print(conf_mat(test_predictions, truth = Class, estimate = .pred_class))


# Release parallel workers after completing the notebook analysis.
plan(sequential)
