#!/usr/bin/env Rscript
# DNA methylation classification with tidymodels | ArabianBio
# Source: example_methylation_ML.ipynb
# Article: https://arabianbio.info/articles/tidymodels-bioinformatics/
# Run: Rscript tidymodels_methylation.R [--quick|--demo] [--install]
# Optional environment variables: OUTPUT_DIR, N_CPG, N_WORKERS, BETA_RDS,
#   STRICT_CV (true by default), GRID_SIZE, SEED, PLOT_EDA (true by default).
# BETA_RDS must contain a numeric CpG x sample matrix with TCGA barcodes.
# --demo uses synthetic data; --quick uses real data with reduced tuning.
# No package installation unless --install is supplied.

args <- commandArgs(trailingOnly = TRUE)
if (any(!args %in% c('--quick', '--demo', '--install', '--help'))) {
  stop('Unknown argument. Use --help.')
}
if ('--help' %in% args) {
  cat('Rscript tidymodels_methylation.R [--quick|--demo] [--install]\n',
      'See header for environment settings.\n')
  quit(save = 'no')
}
demo <- '--demo' %in% args
quick <- demo || '--quick' %in% args
get_int <- function(key, default, minimum = 1L) {
  x <- suppressWarnings(as.integer(Sys.getenv(key, as.character(default))))
  if (is.na(x) || x < minimum) stop('Invalid setting: ', key)
  x
}
get_flag <- function(key, default = 'true') {
  x <- tolower(Sys.getenv(key, default))
  if (!x %in% c('true', 'false')) stop('Use true or false for ', key)
  x == 'true'
}
seed <- get_int('SEED', 123L)
n_cpg <- get_int('N_CPG', if (demo) 50L else if (quick) 500L else 5000L, 2L)
workers <- get_int('N_WORKERS', 1L)
grid_size <- get_int('GRID_SIZE', if (quick) 4L else 20L)
strict_cv <- get_flag('STRICT_CV')
plot_eda <- get_flag('PLOT_EDA')
out <- Sys.getenv('OUTPUT_DIR', if (demo) 'results_demo' else 'results')
beta_path <- Sys.getenv('BETA_RDS', '')
folds <- if (quick) 3L else 5L
repeats <- if (quick) 1L else 3L

cran <- c('tidymodels', 'workflowsets', 'matrixStats', 'glmnet', 'ranger',
          'future', 'readr', 'ggplot2', 'tidyr', 'dplyr', 'tibble')
bioc <- if (!demo && !nzchar(beta_path)) {
  c('curatedTCGAData', 'MultiAssayExperiment', 'SummarizedExperiment')
} else character()
missing_pkgs <- function(x) x[!vapply(x, requireNamespace, logical(1), quietly = TRUE)]
if ('--install' %in% args) {
  options(repos = c(CRAN = 'https://cloud.r-project.org'))
  if (length(missing_pkgs(cran))) install.packages(missing_pkgs(cran))
  if (length(missing_pkgs(bioc))) {
    if (!requireNamespace('BiocManager', quietly = TRUE)) install.packages('BiocManager')
    BiocManager::install(missing_pkgs(bioc), ask = FALSE, update = FALSE)
  }
}
missing <- missing_pkgs(c(cran, bioc))
if (length(missing)) stop('Missing packages: ', paste(missing, collapse = ', '),
                          '. Run again with --install.')
suppressPackageStartupMessages({
  library(tidymodels)
  library(workflowsets)
  library(matrixStats)
  library(dplyr)
  library(ggplot2)
})
dir.create(out, recursive = TRUE, showWarnings = FALSE)
write_csv <- function(x, name) readr::write_csv(x, file.path(out, name))
save_plot <- function(p, name, width = 8, height = 5) {
  ggsave(file.path(out, paste0(name, '.png')), p, width = width, height = height, dpi = 300)
  ggsave(file.path(out, paste0(name, '.pdf')), p, width = width, height = height)
}
set.seed(seed)

# 1. Load TCGA kidney renal clear cell carcinoma (KIRC), 450K methylation.
# Keep the assay in its original CpG x sample orientation; do not create
# a data frame of ~485,000 columns or materialize the full assay at once.
message('Loading methylation data ...')
if (demo) {
  patients <- sprintf('TCGA-XX-%04d', 1:100)
  ids <- c(paste0(patients, '-01A'), paste0(patients[1:50], '-11A'))
  beta <- matrix(rbeta(300L * length(ids), 3, 3), nrow = 300L,
                 dimnames = list(sprintf('cg%08d', 1:300), ids))
  beta[1:35, 1:100] <- beta[1:35, 1:100] * 0.35
  beta[sample.int(length(beta), 100L)] <- NA_real_
} else if (nzchar(beta_path)) {
  beta <- readRDS(beta_path)
} else {
  kirc <- curatedTCGAData::curatedTCGAData(
    diseaseCode = 'KIRC', assays = 'Methylation_methyl450',
    version = '2.0.1', dry.run = FALSE
  )
  meth_se <- MultiAssayExperiment::experiments(kirc)[[1]]
  beta <- SummarizedExperiment::assay(meth_se)
}
if (length(dim(beta)) != 2L || is.null(rownames(beta)) || is.null(colnames(beta)) ||
    anyNA(rownames(beta)) || anyDuplicated(rownames(beta)) || anyDuplicated(colnames(beta))) {
  stop('Expected a CpG x sample matrix with unique CpG and sample names.')
}
sample_ids <- colnames(beta)
if (anyNA(sample_ids) || any(!grepl('^TCGA[-.][A-Za-z0-9]{2}[-.][A-Za-z0-9]{4}[-.][0-9]{2}', sample_ids))) {
  stop('Sample IDs must start with TCGA barcodes (e.g. TCGA-XX-0001-01A).')
}
sample_type <- substr(sample_ids, 14L, 15L)
keep <- which(sample_type %in% c('01', '11'))
beta <- beta[, keep, drop = FALSE]
meta <- tibble(SampleID = sample_ids[keep],
               PatientID = gsub('\\.', '-', substr(sample_ids[keep], 1L, 12L)),
               Class = factor(ifelse(sample_type[keep] == '01', 'Tumor', 'Normal'),
                              levels = c('Tumor', 'Normal')),
               Index = seq_along(keep))
stopifnot(identical(meta$SampleID, colnames(beta)))
if (any(table(meta$Class) == 0L)) stop('Both tumor and normal samples are required.')
print(table(meta$Class))

# 2. Patient-level train/test split and repeated patient-level CV.
# Tumor and matched normal from the same patient always remain together.
check_split <- function(a, b) {
  stopifnot(!length(intersect(a$PatientID, b$PatientID)))
  if (any(table(a$Class) == 0L) || any(table(b$Class) == 0L)) {
    stop('A split lacks one class. Change SEED or check the sample metadata.')
  }
}
set.seed(seed)
data_split <- group_initial_split(meta, group = PatientID, prop = 0.8)
train_meta <- training(data_split)
test_meta <- testing(data_split)
check_split(train_meta, test_meta)
write_csv(bind_rows(mutate(train_meta, Dataset = 'Training'),
                    mutate(test_meta, Dataset = 'Test')), 'sample_split.csv')
set.seed(seed)
cv_folds <- group_vfold_cv(train_meta, group = PatientID, v = folds,
                           repeats = repeats, balance = 'observations')
for (s in cv_folds$splits) check_split(analysis(s), assessment(s))

# 3. MAD feature selection, in row blocks to limit memory.
# Non-finite values become missing. Exclude CpGs without positive finite MAD.
read_beta <- function(rows, cols) {
  x <- as.matrix(beta[rows, cols, drop = FALSE])
  if (!is.numeric(x)) stop('Beta values must be numeric.')
  storage.mode(x) <- 'double'
  x[!is.finite(x)] <- NA_real_
  x
}
rank_cpgs <- function(indices, block_size = 10000L) {
  scores <- rep(NA_real_, nrow(beta))
  for (start in seq.int(1L, nrow(beta), by = block_size)) {
    rows <- seq.int(start, min(nrow(beta), start + block_size - 1L))
    scores[rows] <- matrixStats::rowMads(read_beta(rows, indices), na.rm = TRUE)
  }
  valid <- which(is.finite(scores) & scores > 0)
  ord <- valid[order(-scores[valid], rownames(beta)[valid])]
  tibble(CpG = rownames(beta)[ord], MAD = scores[ord])
}
select_top <- function(ranking, n) {
  if (nrow(ranking) < n) stop('Fewer than ', n, ' valid CpGs; reduce N_CPG.')
  head(ranking$CpG, n)
}
message('Ranking CpGs in the outer training set ...')
mad_ranking <- rank_cpgs(train_meta$Index)
top_cpgs <- select_top(mad_ranking, n_cpg)
write_csv(head(mad_ranking, n_cpg), 'selected_cpgs.csv')

# Make reduced sample x CpG tables. For strict CV, feature ranks share a
# common schema across folds (Rank00001, Rank00002, ...); the actual CpG
# identity is learned from each fold's analysis samples. The outer model
# will instead use the actual CpG names for easy deployment/interpretation.
make_data <- function(m, cpgs, rank_names = FALSE) {
  x <- t(read_beta(cpgs, m$Index))
  if (rank_names) colnames(x) <- sprintf('Rank%05d', seq_along(cpgs))
  bind_cols(select(m, PatientID, Class), as_tibble(x, .name_repair = 'check_unique'))
}
train_data <- make_data(train_meta, top_cpgs)
test_data <- make_data(test_meta, top_cpgs)

# 4. Exploratory plots (not used to tune or choose the model).
# All discovery statistics use the outer training data only.
colors <- c(Tumor = '#28624f', Normal = '#DDA767')
train_x <- read_beta(top_cpgs, train_meta$Index)
tumor <- train_meta$Class == 'Tumor'
delta <- rowMeans(train_x[, tumor, drop = FALSE], na.rm = TRUE) -
         rowMeans(train_x[, !tumor, drop = FALSE], na.rm = TRUE)
delta_data <- tibble(CpG = top_cpgs, DeltaBeta = delta)
write_csv(delta_data, 'delta_beta.csv')
write_csv(summarise(delta_data,
  Hypomethylated = sum(DeltaBeta < -0.2, na.rm = TRUE),
  Hypermethylated = sum(DeltaBeta > 0.2, na.rm = TRUE),
  Small_difference = sum(abs(DeltaBeta) <= 0.2, na.rm = TRUE),
  Median_DeltaBeta = median(DeltaBeta, na.rm = TRUE)), 'delta_beta_summary.csv')
if (plot_eda) {
  save_plot(ggplot(delta_data, aes(DeltaBeta)) +
    geom_histogram(bins = 60, fill = colors[['Tumor']], color = 'white') +
    geom_vline(xintercept = 0, linetype = 'dashed') + theme_bw() +
    labs(title = 'Differential methylation of top MAD CpGs',
         x = expression(Delta * beta ~ '(Tumor - Normal)'), y = 'CpGs'), 'delta_beta')
  # Exact per-sample medians, one full assay column at a time.
  median_summary <- function(cpgs, m, label, dataset) {
    vals <- vapply(m$Index, function(j) median(read_beta(cpgs, j), na.rm = TRUE), numeric(1))
    mutate(select(m, SampleID, Class), MedianBeta = vals,
           FeatureSet = label, Dataset = dataset)
  }
  top_label <- paste('Top', n_cpg, 'MAD CpGs')
  plot_data <- bind_rows(
    median_summary(rownames(beta), train_meta, 'All CpGs', 'Training'),
    median_summary(top_cpgs, train_meta, top_label, 'Training'))
  save_plot(ggplot(plot_data, aes(Class, MedianBeta, fill = Class)) +
    geom_boxplot(width = 0.55) + facet_grid(FeatureSet ~ Dataset) +
    scale_fill_manual(values = colors) + coord_cartesian(ylim = c(0, 1)) +
    theme_bw() + theme(legend.position = 'none') +
    labs(x = NULL, y = 'Median DNA methylation (Beta value)'), 'beta_boxplot')
  set.seed(seed)
  density_data <- bind_rows(lapply(list('All CpGs' = rownames(beta), top_cpgs),
    function(cpgs) {
      label <- if (identical(cpgs, top_cpgs)) top_label else 'All CpGs'
      sampled <- sample(cpgs, min(1000L, length(cpgs)))
      x <- read_beta(sampled, train_meta$Index)
      tibble(Beta = as.vector(x), Class = rep(train_meta$Class, each = nrow(x)),
             FeatureSet = label)
    }))
  save_plot(ggplot(density_data, aes(Beta, color = Class)) +
    geom_density(na.rm = TRUE) + facet_wrap(~FeatureSet) +
    scale_color_manual(values = colors) + theme_bw(), 'beta_density')
  # Feature-size saturation, as in the notebook; descriptive, not CV tuning.
  sizes <- if (quick) c(10L, 25L, 50L, n_cpg) else seq(5000L, 20000L, 2500L)
  sizes <- sort(unique(sizes[sizes <= nrow(mad_ranking)]))
  if (length(sizes)) {
    saturation <- bind_rows(lapply(sizes, function(n) {
      x <- read_beta(head(mad_ranking$CpG, n), train_meta$Index)
      d <- rowMeans(x[, tumor, drop = FALSE], na.rm = TRUE) -
           rowMeans(x[, !tumor, drop = FALSE], na.rm = TRUE)
      med <- colMedians(x, na.rm = TRUE)
      tm <- median(med[tumor], na.rm = TRUE); nm <- median(med[!tumor], na.rm = TRUE)
      tibble(n_CpGs = n, Tumor_median = tm, Normal_median = nm,
             Median_gap = nm - tm, Mean_abs_delta = mean(abs(d), na.rm = TRUE),
             Prop_diff_02 = mean(abs(d) > 0.2, na.rm = TRUE),
             Median_delta = median(d, na.rm = TRUE))
    }))
    write_csv(saturation, 'saturation.csv')
    save_plot(saturation |> select(n_CpGs, Median_gap, Mean_abs_delta, Prop_diff_02) |>
      tidyr::pivot_longer(-n_CpGs, names_to = 'Metric', values_to = 'Value') |>
      ggplot(aes(n_CpGs, Value)) + geom_line() + geom_point() +
      facet_wrap(~Metric, scales = 'free_y', ncol = 1) + theme_bw(), 'saturation', 7, 8)
  }
  pca_sizes <- if (quick) c(10L, 25L, n_cpg) else c(50, 100, 500, 1000, 5000, 10000, 20000, 25000)
  pca_sizes <- sort(unique(pca_sizes[pca_sizes <= nrow(mad_ranking)]))
  pca_results <- bind_rows(lapply(pca_sizes, function(n) {
    x <- t(read_beta(head(mad_ranking$CpG, n), train_meta$Index))
    med <- colMedians(x, na.rm = TRUE)
    for (j in seq_len(ncol(x))) x[is.na(x[, j]), j] <- med[j]
    sds <- colSds(x)
    x <- x[, is.finite(sds) & sds > 0, drop = FALSE]
    if (ncol(x) < 2L) return(NULL)
    p <- prcomp(x, center = TRUE, scale. = TRUE, rank. = 2L)
    tibble(Class = train_meta$Class, n_CpGs = n, PC1 = p$x[, 1], PC2 = p$x[, 2])
  }))
  if (nrow(pca_results)) {
    write_csv(pca_results, 'pca_scores.csv')
    save_plot(ggplot(pca_results, aes(PC1, PC2, color = Class)) + geom_point(alpha = 0.8) +
      facet_wrap(~n_CpGs, scales = 'free') + scale_color_manual(values = colors) +
      theme_bw() + labs(title = 'Training PCA across MAD feature sizes'), 'pca', 10, 8)
  }
}
rm(train_x)

# 5. Preprocessing recipe. PatientID is an ID, never a predictor.
make_recipe <- function(data) {
  recipe(Class ~ ., data = data) |>
    update_role(PatientID, new_role = 'id variable') |>
    step_impute_median(all_numeric_predictors()) |>
    step_zv(all_numeric_predictors()) |>
    step_normalize(all_numeric_predictors())
}

# 6. Strict, fold-local MAD selection (default).
# A manual rset gives the tuning functions reduced fold-specific tables.
# Set STRICT_CV=false to reproduce the notebook's outer-training MAD filter
# followed by grouped CV. This protects the test but not each CV assessment.
if (strict_cv) {
  message('Preparing fold-local CpG selection ...')
  ids <- if ('id2' %in% names(cv_folds)) paste(cv_folds$id, cv_folds$id2, sep = '_') else cv_folds$id
  fold_features <- vector('list', nrow(cv_folds))
  reduced_splits <- lapply(seq_len(nrow(cv_folds)), function(i) {
    s <- cv_folds$splits[[i]]
    a <- analysis(s); b <- assessment(s)
    cpgs <- select_top(rank_cpgs(a$Index), n_cpg)
    fold_features[[i]] <<- tibble(Fold = ids[i], Rank = seq_along(cpgs), CpG = cpgs)
    dat <- bind_rows(make_data(a, cpgs, TRUE), make_data(b, cpgs, TRUE))
    rsample::make_splits(list(analysis = seq_len(nrow(a)),
                              assessment = nrow(a) + seq_len(nrow(b))), data = dat)
  })
  write_csv(bind_rows(fold_features), 'cv_selected_cpgs.csv')
  cv_resamples <- rsample::manual_rset(reduced_splits, ids = ids)
  tuning_recipe <- make_recipe(make_data(train_meta, top_cpgs, TRUE))
} else {
  set.seed(seed)
  cv_resamples <- group_vfold_cv(train_data, group = PatientID, v = folds,
                                 repeats = repeats, balance = 'observations')
  tuning_recipe <- make_recipe(train_data)
}

# 7. Define Elastic Net logistic regression and Random Forest.
elastic_model <- logistic_reg(penalty = tune(), mixture = tune()) |>
  set_engine('glmnet', standardize = FALSE) |> set_mode('classification')
rf_model <- rand_forest(mtry = tune(), trees = tune(), min_n = tune()) |>
  set_engine('ranger', num.threads = 1L) |> set_mode('classification')
model_workflows <- workflow_set(preproc = list(meth = tuning_recipe),
  models = list(elastic_net = elastic_model, random_forest = rf_model))

# 8. Tune and rank models by CV ROC AUC. Explicit grids constrain mtry
# to a sensible range and keep runtime adjustable. Positive-MAD CpGs have
# nonzero variance in their analysis fold, including after median imputation.
set.seed(seed)
elastic_grid <- dials::grid_space_filling(
  dials::penalty(range = c(-6, 0)), dials::mixture(), size = grid_size)
rf_grid <- dials::grid_space_filling(
  dials::mtry(range = c(1L, min(n_cpg, max(2L, as.integer(sqrt(n_cpg) * 4))))),
  dials::trees(range = if (quick) c(50L, 150L) else c(300L, 1000L)),
  dials::min_n(range = c(2L, 20L)), size = grid_size)
model_workflows <- model_workflows |>
  option_add(grid = elastic_grid, id = 'meth_elastic_net') |>
  option_add(grid = rf_grid, id = 'meth_random_forest')
metrics <- metric_set(roc_auc, accuracy, mcc)
if (workers > 1L) future::plan(future::multisession, workers = workers) else future::plan(future::sequential)
message('Tuning models ...')
workflow_results <- tryCatch(
  workflow_map(model_workflows, fn = 'tune_grid', resamples = cv_resamples,
    metrics = metrics, control = control_grid(parallel_over = 'resamples'),
    verbose = TRUE, seed = seed),
  finally = future::plan(future::sequential))
saveRDS(workflow_results, file.path(out, 'workflow_results.rds'))
cv_metrics <- collect_metrics(workflow_results)
write_csv(cv_metrics, 'cv_metrics.csv')
# Disallow configurations missing any assessment fold, then rank by ROC AUC.
valid_auc <- cv_metrics |> filter(.metric == 'roc_auc', n == nrow(cv_resamples), is.finite(mean))
if (!nrow(valid_auc)) stop('No model configuration completed all CV folds. Inspect workflow_results.rds.')
if (!all(model_workflows$wflow_id %in% valid_auc$wflow_id)) {
  stop('At least one model failed to complete all CV folds. Inspect workflow_results.rds.')
}
best_rows <- valid_auc |> group_by(wflow_id) |> arrange(desc(mean), .config, .by_group = TRUE) |>
  slice_head(n = 1) |> ungroup() |> arrange(desc(mean), wflow_id)
write_csv(best_rows, 'model_ranking.csv')
print(best_rows)
save_plot(ggplot(valid_auc, aes(wflow_id, mean, color = wflow_id)) +
  geom_jitter(width = 0.15, height = 0, alpha = 0.7) + theme_bw() +
  theme(legend.position = 'none') + labs(x = NULL, y = 'Mean CV ROC AUC'), 'cv_comparison')

# 9. Fit the winning model on the entire outer training set. Select the
# configuration from the completed-fold results, not the held-out test.
best_id <- best_rows$wflow_id[1]
parameter_names <- if (best_id == 'meth_elastic_net') c('penalty', 'mixture') else c('mtry', 'trees', 'min_n')
best_result <- extract_workflow_set_result(workflow_results, best_id)
best_params <- collect_metrics(best_result) |>
  filter(.metric == 'roc_auc', .config == best_rows$.config[1]) |>
  select(all_of(parameter_names))
stopifnot(nrow(best_params) == 1L)
write_csv(best_params, 'best_parameters.csv')
winning_spec <- if (best_id == 'meth_elastic_net') elastic_model else rf_model
final_workflow <- workflow() |> add_recipe(make_recipe(train_data)) |> add_model(winning_spec) |>
  finalize_workflow(best_params)
set.seed(seed)
final_model <- fit(final_workflow, data = train_data)
saveRDS(final_model, file.path(out, 'final_model.rds'))

# 10. Evaluate once on the held-out test set (Tumor = positive class).
test_predictions <- bind_cols(select(test_meta, SampleID, PatientID, Class),
  predict(final_model, new_data = test_data, type = 'class'),
  predict(final_model, new_data = test_data, type = 'prob'))
test_metrics <- metrics(test_predictions, truth = Class, estimate = .pred_class, .pred_Tumor)
write_csv(test_predictions, 'test_predictions.csv')
write_csv(test_metrics, 'test_metrics.csv')
print(test_metrics)
cm <- conf_mat(test_predictions, truth = Class, estimate = .pred_class)
print(cm)
write_csv(as.data.frame(cm$table), 'confusion_matrix.csv')
save_plot(autoplot(cm, type = 'heatmap') + theme_bw(), 'confusion_matrix', 6, 5)
roc <- roc_curve(test_predictions, truth = Class, .pred_Tumor)
write_csv(roc, 'roc_curve.csv')
save_plot(autoplot(roc) + theme_bw() + labs(title = 'Held-out test ROC curve'), 'roc_curve', 6, 6)

# 11. One-feature logistic regression baseline from the notebook.
# This is a separate pre-specified comparison, not used to select a winner.
simple_data <- function(d) {
  x <- as.matrix(select(d, all_of(top_cpgs)))
  tibble(MedianBeta = rowMedians(x, na.rm = TRUE), Class = d$Class)
}
train_simple <- simple_data(train_data); test_simple <- simple_data(test_data)
base_median <- median(train_simple$MedianBeta, na.rm = TRUE)
train_simple$MedianBeta[!is.finite(train_simple$MedianBeta)] <- base_median
test_simple$MedianBeta[!is.finite(test_simple$MedianBeta)] <- base_median
baseline <- logistic_reg() |> set_engine('glm') |> set_mode('classification') |>
  fit(Class ~ MedianBeta, data = train_simple)
baseline_predictions <- bind_cols(select(test_meta, SampleID, PatientID, Class),
  predict(baseline, test_simple, type = 'class'), predict(baseline, test_simple, type = 'prob'))
write_csv(metrics(baseline_predictions, truth = Class, estimate = .pred_class, .pred_Tumor), 'baseline_metrics.csv')
write_csv(baseline_predictions, 'baseline_predictions.csv')
saveRDS(list(model = baseline, imputation_median = base_median, CpGs = top_cpgs),
        file.path(out, 'baseline_model.rds'))

# 12. Reproducibility metadata.
writeLines(capture.output(sessionInfo()), file.path(out, 'sessionInfo.txt'))
writeLines(c(paste('Seed:', seed), paste('CpGs:', n_cpg), paste('Strict CV:', strict_cv),
  paste('Folds:', folds), paste('Repeats:', repeats), paste('Grid size:', grid_size),
  paste('Demo:', demo), paste('Data:', if (demo) 'synthetic' else if (nzchar(beta_path)) beta_path else 'TCGA KIRC methyl450 v2.0.1'),
  paste('Winning model:', best_id)), file.path(out, 'run_settings.txt'))
message('Finished. Outputs: ', normalizePath(out))
# To predict new samples: load final_model.rds and provide a data frame with
# PatientID plus the CpG columns listed in selected_cpgs.csv (beta values).
# predict(readRDS('results/final_model.rds'), new_data = new_samples, type = 'prob')
