suppressPackageStartupMessages({
  library(data.table)
  library(jsonlite)
  library(ranger)
})

# Locked, portable implementation of the NTD32-WT2 final abundance-network
# workflow.  It intentionally accepts paths and resource-control settings only;
# scientific/model settings are frozen below and cannot be overridden by JSON.
PROFILE_ID <- "NTD32-WT2-final-abundance-v1"
SEED <- 2025L
CV_FOLDS <- 5L
CV_TREES <- 800L
FINAL_TREES <- 1200L
POST_MODEL_TOPK <- 200L
THRESHOLD_RULE <- "maximum pooled OOF balanced accuracy; MCC and F1 tie-breaks"
FEATURE_COLUMNS <- c(
  "pearson_r",
  "pearson_abs_r",
  "pearson_neglog10p",
  "spearman_r",
  "spearman_abs_r",
  "spearman_neglog10p",
  "pearson_mr",
  "spearman_mr",
  "mean_a",
  "mean_b",
  "sd_a",
  "sd_b",
  "cv_a",
  "cv_b",
  "mean_abs_diff",
  "sd_abs_diff",
  "cv_abs_diff",
  "mean_min",
  "mean_max",
  "cv_min",
  "cv_max"
)

`%||%` <- function(a, b) {
  if (is.null(a) || !length(a) || !nzchar(as.character(a[[1]]))) b else a
}

as_path <- function(value, must_work = FALSE) {
  normalizePath(as.character(value), winslash = "/", mustWork = must_work)
}

require_path <- function(cfg, key, must_work = FALSE) {
  value <- cfg[[key]]
  if (is.null(value) || !length(value) || !nzchar(as.character(value[[1]]))) {
    stop("Model request is missing field: ", key)
  }
  as_path(value[[1]], must_work = must_work)
}

write_empty_table <- function(path, columns) {
  empty <- as.data.table(stats::setNames(
    replicate(length(columns), character(), simplify = FALSE),
    columns
  ))
  fwrite(empty, path, sep = "\t")
}

probability_one <- function(predictions) {
  if (is.null(dim(predictions))) return(as.numeric(predictions))
  columns <- colnames(predictions)
  if (!is.null(columns) && "1" %in% columns) {
    return(as.numeric(predictions[, "1"]))
  }
  as.numeric(predictions[, ncol(predictions)])
}

classification_metrics <- function(y, score, threshold) {
  prediction <- as.integer(score >= threshold)
  tp <- as.numeric(sum(prediction == 1L & y == 1L))
  fp <- as.numeric(sum(prediction == 1L & y == 0L))
  fn <- as.numeric(sum(prediction == 0L & y == 1L))
  tn <- as.numeric(sum(prediction == 0L & y == 0L))
  precision <- if ((tp + fp) > 0) tp / (tp + fp) else NA_real_
  recall <- if ((tp + fn) > 0) tp / (tp + fn) else NA_real_
  specificity <- if ((tn + fp) > 0) tn / (tn + fp) else NA_real_
  f1 <- if (
    is.finite(precision) &&
      is.finite(recall) &&
      (precision + recall) > 0
  ) {
    2 * precision * recall / (precision + recall)
  } else {
    NA_real_
  }
  balanced_accuracy <- mean(c(recall, specificity), na.rm = TRUE)
  denominator <- sqrt((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
  mcc <- if (denominator > 0) {
    (tp * tn - fp * fn) / denominator
  } else {
    NA_real_
  }
  data.table(
    threshold = threshold,
    tp = tp,
    fp = fp,
    fn = fn,
    tn = tn,
    precision = precision,
    recall = recall,
    specificity = specificity,
    f1 = f1,
    balanced_accuracy = balanced_accuracy,
    mcc = mcc
  )
}

build_rank_matrix <- function(abs_correlation) {
  diag(abs_correlation) <- NA_real_
  t(apply(
    abs_correlation,
    1L,
    function(values) {
      rank(-values, ties.method = "average", na.last = "keep")
    }
  ))
}

make_features_from_indices <- function(i, j, resources) {
  index <- cbind(i, j)
  pearson_r <- resources$pearson[index]
  spearman_r <- resources$spearman[index]
  pearson_p <- resources$pearson_p[index]
  spearman_p <- resources$spearman_p[index]
  pearson_mr <- sqrt(
    resources$pearson_rank[index] *
      resources$pearson_rank[cbind(j, i)]
  )
  spearman_mr <- sqrt(
    resources$spearman_rank[index] *
      resources$spearman_rank[cbind(j, i)]
  )
  data.table(
    pearson_r = pearson_r,
    pearson_abs_r = abs(pearson_r),
    pearson_neglog10p = -log10(
      pmax(pearson_p, .Machine$double.xmin)
    ),
    spearman_r = spearman_r,
    spearman_abs_r = abs(spearman_r),
    spearman_neglog10p = -log10(
      pmax(spearman_p, .Machine$double.xmin)
    ),
    pearson_mr = pearson_mr,
    spearman_mr = spearman_mr,
    mean_a = resources$row_mean[i],
    mean_b = resources$row_mean[j],
    sd_a = resources$row_sd[i],
    sd_b = resources$row_sd[j],
    cv_a = resources$row_cv[i],
    cv_b = resources$row_cv[j],
    mean_abs_diff = abs(
      resources$row_mean[i] - resources$row_mean[j]
    ),
    sd_abs_diff = abs(resources$row_sd[i] - resources$row_sd[j]),
    cv_abs_diff = abs(resources$row_cv[i] - resources$row_cv[j]),
    mean_min = pmin(resources$row_mean[i], resources$row_mean[j]),
    mean_max = pmax(resources$row_mean[i], resources$row_mean[j]),
    cv_min = pmin(resources$row_cv[i], resources$row_cv[j]),
    cv_max = pmax(resources$row_cv[i], resources$row_cv[j])
  )
}

make_features_for_pairs <- function(pairs, id_to_index, resources) {
  i <- unname(id_to_index[as.character(pairs$cid_a)])
  j <- unname(id_to_index[as.character(pairs$cid_b)])
  keep <- !is.na(i) & !is.na(j) & i != j
  dropped <- sum(!keep)
  if (dropped) {
    warning("Dropped training pairs with missing/equal IDs: ", dropped)
    pairs <- pairs[keep]
    i <- i[keep]
    j <- j[keep]
  }
  swap <- i > j
  if (any(swap)) {
    temporary <- i[swap]
    i[swap] <- j[swap]
    j[swap] <- temporary
  }
  cbind(
    pairs[, .(
      cid_a = as.character(cid_a),
      cid_b = as.character(cid_b),
      label = as.integer(label),
      source_row_id = as.integer(source_row_id)
    )],
    make_features_from_indices(i, j, resources)
  )
}

make_upper_block <- function(start_i, end_i, n_features) {
  i_sequence <- seq.int(start_i, end_i)
  counts <- n_features - i_sequence
  i <- rep.int(i_sequence, counts)
  j <- unlist(
    lapply(i_sequence, function(index) {
      seq.int(index + 1L, n_features)
    }),
    use.names = FALSE
  )
  list(i = i, j = j)
}

impute_feature_table <- function(table, features, medians) {
  for (feature in features) {
    values <- suppressWarnings(as.numeric(table[[feature]]))
    values[!is.finite(values)] <- NA_real_
    values[is.na(values)] <- medians[[feature]]
    set(table, j = feature, value = values)
  }
  table
}

package_version_or_null <- function(package) {
  if (!requireNamespace(package, quietly = TRUE)) return(NULL)
  as.character(packageVersion(package))
}

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L || !file.exists(args[[1]])) {
  stop(
    "Usage: Rscript --vanilla relational_ntd32_allpairs_train_screen.R ",
    "<model_request.json>"
  )
}

cfg_path <- as_path(args[[1]], must_work = TRUE)
cfg <- jsonlite::fromJSON(cfg_path, simplifyVector = TRUE)
abundance_path <- require_path(cfg, "abundance_matrix_path", must_work = TRUE)
training_pairs_path <- require_path(
  cfg, "training_pairs_path", must_work = TRUE
)
output_dir <- require_path(cfg, "output_dir", must_work = FALSE)
model_path <- require_path(cfg, "model_path", must_work = FALSE)
model_summary_path <- require_path(
  cfg, "model_summary_path", must_work = FALSE
)
network_path <- require_path(cfg, "network_path", must_work = FALSE)
prediction_path <- require_path(cfg, "prediction_path", must_work = FALSE)
threshold_passing_path <- as_path(
  cfg$threshold_passing_path %||%
    file.path(output_dir, "threshold_passing_edges.tsv"),
  must_work = FALSE
)
config_audit_path <- as_path(
  cfg$config_audit_path %||%
    file.path(output_dir, "relational_config_audit.json"),
  must_work = FALSE
)
num_threads <- max(1L, as.integer(cfg$num_threads %||% 1L))
block_rows <- max(1L, as.integer(cfg$block_rows %||% 180L))
write_all_predictions <- isTRUE(cfg$write_all_predictions %||% TRUE)

for (path in unique(c(
  output_dir,
  dirname(model_path),
  dirname(model_summary_path),
  dirname(network_path),
  dirname(prediction_path),
  dirname(threshold_passing_path),
  dirname(config_audit_path)
))) {
  dir.create(path, recursive = TRUE, showWarnings = FALSE)
}

message("[NTD32] Read abundance matrix and compute correlation resources...")
abundance <- fread(
  abundance_path,
  sep = "\t",
  na.strings = c("", "NA", "NaN", "Inf", "-Inf"),
  colClasses = list(character = "feature_id"),
  strip.white = FALSE
)
if (!"feature_id" %in% names(abundance)) {
  stop("Abundance matrix must contain a 'feature_id' column.")
}
if (ncol(abundance) < 4L) {
  stop("Abundance matrix requires feature_id and at least three samples.")
}
abundance[, feature_id := as.character(feature_id)]
if (
  anyNA(abundance$feature_id) ||
    any(!nzchar(abundance$feature_id)) ||
    anyDuplicated(abundance$feature_id)
) {
  stop("feature_id values must be non-empty and unique.")
}
sample_columns <- setdiff(names(abundance), "feature_id")
for (column in sample_columns) {
  values <- suppressWarnings(as.numeric(abundance[[column]]))
  if (all(is.na(values))) {
    stop("Sample column is not numeric: ", column)
  }
  set(abundance, j = column, value = values)
}
matrix_values <- as.matrix(abundance[, ..sample_columns])
storage.mode(matrix_values) <- "double"
rownames(matrix_values) <- abundance$feature_id
ids <- rownames(matrix_values)
n_features <- nrow(matrix_values)
n_samples <- ncol(matrix_values)
if (n_features < 3L) stop("At least three abundance features are required.")
if (any(rowSums(is.finite(matrix_values)) < 3L)) {
  stop("Every abundance feature requires at least three finite values.")
}
total_pairs <- as.numeric(n_features) * (n_features - 1) / 2
id_to_index <- stats::setNames(seq_along(ids), ids)

pearson <- stats::cor(
  t(matrix_values),
  method = "pearson",
  use = "pairwise.complete.obs"
)
spearman <- stats::cor(
  t(matrix_values),
  method = "spearman",
  use = "pairwise.complete.obs"
)
diag(pearson) <- NA_real_
diag(spearman) <- NA_real_
degrees_freedom <- n_samples - 2L
pearson_t <- pearson * sqrt(
  degrees_freedom / pmax(1e-12, 1 - pearson^2)
)
spearman_t <- spearman * sqrt(
  degrees_freedom / pmax(1e-12, 1 - spearman^2)
)
pearson_p <- 2 * stats::pt(
  abs(pearson_t),
  df = degrees_freedom,
  lower.tail = FALSE
)
spearman_p <- 2 * stats::pt(
  abs(spearman_t),
  df = degrees_freedom,
  lower.tail = FALSE
)
pearson_rank <- build_rank_matrix(abs(pearson))
spearman_rank <- build_rank_matrix(abs(spearman))
row_mean <- rowMeans(matrix_values, na.rm = TRUE)
row_sd <- apply(matrix_values, 1L, stats::sd, na.rm = TRUE)
row_cv <- row_sd / pmax(abs(row_mean), 1e-8)
resources <- list(
  pearson = pearson,
  spearman = spearman,
  pearson_p = pearson_p,
  spearman_p = spearman_p,
  pearson_rank = pearson_rank,
  spearman_rank = spearman_rank,
  row_mean = row_mean,
  row_sd = row_sd,
  row_cv = row_cv
)

message("[NTD32] Build exact legacy features for training pairs...")
training_pairs <- fread(
  training_pairs_path,
  sep = "\t",
  colClasses = list(character = c("cid_a", "cid_b")),
  strip.white = FALSE
)
required_training <- c("cid_a", "cid_b", "label")
if (!all(required_training %in% names(training_pairs))) {
  stop("Training-pair table must contain cid_a, cid_b, and label.")
}
training_pairs[, label := as.integer(label)]
if (!all(training_pairs$label %in% c(0L, 1L))) {
  stop("Training labels must contain only 0 and 1.")
}
training_pairs[, source_row_id := .I]
training <- make_features_for_pairs(
  training_pairs,
  id_to_index,
  resources
)
if (length(unique(training$label)) != 2L) {
  stop("Mapped training pairs require both positive and negative labels.")
}
if (sum(training$label == 0L) < CV_FOLDS ||
    sum(training$label == 1L) < CV_FOLDS) {
  stop("Each training class requires at least five mapped pairs.")
}

feature_medians <- stats::setNames(
  rep(NA_real_, length(FEATURE_COLUMNS)),
  FEATURE_COLUMNS
)
usable_features <- character()
for (feature in FEATURE_COLUMNS) {
  values <- suppressWarnings(as.numeric(training[[feature]]))
  values[!is.finite(values)] <- NA_real_
  median_value <- stats::median(values, na.rm = TRUE)
  if (!is.finite(median_value)) next
  values[is.na(values)] <- median_value
  if (length(unique(values)) <= 1L) next
  set(training, j = feature, value = values)
  feature_medians[[feature]] <- median_value
  usable_features <- c(usable_features, feature)
}
selected_features <- FEATURE_COLUMNS[FEATURE_COLUMNS %in% usable_features]
if (!length(selected_features)) {
  stop("All legacy model features were empty or constant.")
}
training_features_path <- file.path(output_dir, "training_features.tsv")
fwrite(training, training_features_path, sep = "\t")

message(
  "[NTD32] Training pairs=", nrow(training),
  " positive=", sum(training$label == 1L),
  " negative=", sum(training$label == 0L)
)
set.seed(SEED)
fold_id <- rep(NA_integer_, nrow(training))
for (class_label in c(0L, 1L)) {
  class_index <- which(training$label == class_label)
  fold_id[class_index] <- sample(
    rep(seq_len(CV_FOLDS), length.out = length(class_index))
  )
}
oof <- rep(NA_real_, nrow(training))
importance_rows <- vector("list", CV_FOLDS)
split_rows <- vector("list", CV_FOLDS)
for (fold in seq_len(CV_FOLDS)) {
  train_index <- fold_id != fold
  validation_index <- fold_id == fold
  model <- ranger::ranger(
    x = as.data.frame(training[train_index, ..selected_features]),
    y = factor(training$label[train_index], levels = c(0L, 1L)),
    probability = TRUE,
    num.trees = CV_TREES,
    importance = "permutation",
    seed = SEED + fold,
    num.threads = num_threads,
    write.forest = TRUE
  )
  oof[validation_index] <- probability_one(
    predict(
      model,
      data = as.data.frame(
        training[validation_index, ..selected_features]
      ),
      num.threads = num_threads
    )$predictions
  )
  importance_rows[[fold]] <- data.table(
    feature = names(model$variable.importance),
    importance = as.numeric(model$variable.importance),
    fold_id = fold
  )
  split_rows[[fold]] <- data.table(
    fold_id = fold,
    train_pairs = sum(train_index),
    validation_pairs = sum(validation_index),
    validation_positive = sum(
      training$label[validation_index] == 1L
    ),
    validation_negative = sum(
      training$label[validation_index] == 0L
    )
  )
}
if (any(!is.finite(oof))) stop("OOF prediction did not cover every pair.")

threshold_grid <- sort(unique(oof))
threshold_curve <- rbindlist(lapply(
  threshold_grid,
  function(threshold) {
    classification_metrics(training$label, oof, threshold)
  }
))
setorder(
  threshold_curve,
  -balanced_accuracy,
  -mcc,
  -f1,
  threshold
)
selected_metrics <- threshold_curve[1L]
selected_threshold <- as.numeric(selected_metrics$threshold[[1]])
setorder(threshold_curve, threshold)

importance <- rbindlist(importance_rows)[
  ,
  .(
    mean_importance = mean(importance, na.rm = TRUE),
    median_importance = stats::median(importance, na.rm = TRUE),
    sd_importance = stats::sd(importance, na.rm = TRUE),
    fold_count = .N
  ),
  by = feature
]
importance[, source_order := match(feature, FEATURE_COLUMNS)]
setorder(importance, source_order)

fwrite(
  cbind(
    training_pairs[
      training$source_row_id,
      setdiff(names(training_pairs), "source_row_id"),
      with = FALSE
    ],
    data.table(
      source_row_id = training$source_row_id,
      p_keep_oof = oof,
      pred = as.integer(oof >= selected_threshold),
      fold_id = fold_id
    )
  ),
  file.path(output_dir, "oof_predictions.tsv"),
  sep = "\t"
)
fwrite(
  threshold_curve,
  file.path(output_dir, "threshold_curve_oof.tsv"),
  sep = "\t"
)
fwrite(
  importance,
  file.path(output_dir, "cv_feature_importance.tsv"),
  sep = "\t"
)
fwrite(
  rbindlist(split_rows),
  file.path(output_dir, "oof_cv_splits.tsv"),
  sep = "\t"
)

message(
  "[NTD32] Selected OOF threshold: ",
  signif(selected_threshold, 8)
)
final_model <- ranger::ranger(
  x = as.data.frame(training[, ..selected_features]),
  y = factor(training$label, levels = c(0L, 1L)),
  probability = TRUE,
  num.trees = FINAL_TREES,
  importance = "permutation",
  seed = SEED,
  num.threads = num_threads,
  write.forest = TRUE
)
final_importance <- data.table(
  feature = names(final_model$variable.importance),
  importance = as.numeric(final_model$variable.importance)
)
final_importance[, source_order := match(feature, FEATURE_COLUMNS)]
setorder(final_importance, source_order)
fwrite(
  final_importance,
  file.path(output_dir, "feature_importance.tsv"),
  sep = "\t"
)
saveRDS(
  list(
    model = final_model,
    selected_features = selected_features,
    feature_medians = feature_medians[selected_features],
    threshold = selected_threshold,
    profile_id = PROFILE_ID
  ),
  model_path
)

for (path in c(prediction_path, threshold_passing_path, network_path)) {
  if (file.exists(path)) file.remove(path)
}
prediction_first_chunk <- TRUE
threshold_first_chunk <- TRUE
threshold_passing_count <- 0
message("[NTD32] Score ", format(total_pairs, scientific = FALSE), " pairs...")
starts <- seq.int(1L, n_features - 1L, by = block_rows)
for (block_number in seq_along(starts)) {
  start_i <- starts[[block_number]]
  end_i <- min(n_features - 1L, start_i + block_rows - 1L)
  block <- make_upper_block(start_i, end_i, n_features)
  features <- make_features_from_indices(block$i, block$j, resources)
  features <- impute_feature_table(
    features,
    selected_features,
    feature_medians
  )
  probability <- probability_one(
    predict(
      final_model,
      data = as.data.frame(features[, ..selected_features]),
      num.threads = num_threads
    )$predictions
  )
  selected <- as.integer(probability >= selected_threshold)
  output <- data.table(
    signal_a = ids[block$i],
    signal_b = ids[block$j],
    signed_correlation = features$spearman_r,
    abs_correlation = features$spearman_abs_r,
    q_value = NA_real_,
    p_keep = probability,
    selected = selected
  )
  if (write_all_predictions) {
    fwrite(
      output,
      prediction_path,
      sep = "\t",
      append = !prediction_first_chunk,
      col.names = prediction_first_chunk
    )
    prediction_first_chunk <- FALSE
  }
  retained <- output[selected == 1L]
  if (nrow(retained)) {
    fwrite(
      retained,
      threshold_passing_path,
      sep = "\t",
      append = !threshold_first_chunk,
      col.names = threshold_first_chunk
    )
    threshold_first_chunk <- FALSE
    threshold_passing_count <- threshold_passing_count + nrow(retained)
  }
  if (block_number %% 5L == 0L || block_number == length(starts)) {
    message(
      "[NTD32] scored through feature ", end_i, "/",
      n_features - 1L, "; threshold passing=", threshold_passing_count
    )
  }
  rm(block, features, output, retained, probability, selected)
  invisible(gc(FALSE))
}
if (!write_all_predictions) {
  write_empty_table(
    prediction_path,
    c(
      "signal_a", "signal_b", "signed_correlation",
      "abs_correlation", "q_value", "p_keep", "selected"
    )
  )
}
if (threshold_first_chunk) {
  write_empty_table(
    threshold_passing_path,
    c(
      "signal_a", "signal_b", "signed_correlation",
      "abs_correlation", "q_value", "p_keep", "selected"
    )
  )
}

message("[NTD32] Apply endpoint Top-", POST_MODEL_TOPK, " union...")
if (threshold_passing_count == 0) {
  write_empty_table(
    network_path,
    c(
      "signal_a", "signal_b", "edge_score",
      "network_type", "n_matched_peaks"
    )
  )
  retained_count <- 0L
} else {
  threshold_edges <- fread(
    threshold_passing_path,
    sep = "\t",
    colClasses = list(character = c("signal_a", "signal_b")),
    strip.white = FALSE
  )
  threshold_edges[, edge_id := .I]
  directed <- rbindlist(list(
    threshold_edges[
      ,
      .(edge_id, node = signal_a, neighbor = signal_b, p_keep)
    ],
    threshold_edges[
      ,
      .(edge_id, node = signal_b, neighbor = signal_a, p_keep)
    ]
  ))
  setorder(directed, node, -p_keep, neighbor, edge_id)
  directed[, endpoint_rank := seq_len(.N), by = node]
  keep_ids <- unique(
    directed[endpoint_rank <= POST_MODEL_TOPK, edge_id]
  )
  threshold_edges <- threshold_edges[edge_id %in% keep_ids]
  setorder(threshold_edges, -p_keep, signal_a, signal_b)
  network <- threshold_edges[
    ,
    .(
      signal_a,
      signal_b,
      edge_score = p_keep,
      network_type = "abundance_ml",
      n_matched_peaks = 0L
    )
  ]
  fwrite(network, network_path, sep = "\t")
  retained_count <- nrow(network)
  rm(directed, keep_ids, threshold_edges, network)
  invisible(gc())
}

runtime_packages <- list(
  data.table = package_version_or_null("data.table"),
  jsonlite = package_version_or_null("jsonlite"),
  ranger = package_version_or_null("ranger"),
  Rcpp = package_version_or_null("Rcpp"),
  RcppEigen = package_version_or_null("RcppEigen"),
  Matrix = package_version_or_null("Matrix"),
  lattice = package_version_or_null("lattice")
)
input_hashes <- as.list(tools::md5sum(c(
  abundance_matrix_path = abundance_path,
  training_pairs_path = training_pairs_path
)))
config_audit <- list(
  ok = TRUE,
  profile_id = PROFILE_ID,
  scientific_parameters_locked = TRUE,
  inputs = list(
    abundance_input_semantics = paste(
      "preprocessed feature-by-sample intensity matrix;",
      "the runner performs no log transform, normalization, or imputation"
    ),
    abundance_matrix_path = abundance_path,
    training_pairs_path = training_pairs_path,
    md5 = input_hashes
  ),
  fixed_parameters = list(
    feature_id_policy = "opaque_string_nfc_trimmed_v1",
    prefilter = "none; score every upper-triangle pair",
    correlations = c("raw Pearson", "raw Spearman"),
    shrinkage = FALSE,
    fdr_filter = FALSE,
    feature_columns = FEATURE_COLUMNS,
    selected_features = selected_features,
    cv_strategy = "single stratified pair-level 5-fold OOF",
    cv_folds = CV_FOLDS,
    cv_num_trees = CV_TREES,
    final_num_trees = FINAL_TREES,
    seed = SEED,
    threshold_rule = THRESHOLD_RULE,
    post_model_topk_per_endpoint = POST_MODEL_TOPK,
    post_model_topk_rule = "endpoint union by descending p_keep"
  ),
  resource_controls = list(
    num_threads = num_threads,
    block_rows = block_rows,
    write_all_predictions = write_all_predictions
  )
)
write_json(
  config_audit,
  config_audit_path,
  pretty = TRUE,
  auto_unbox = TRUE,
  na = "null"
)

model_summary <- list(
  ok = TRUE,
  workflow_version = "2026.07.28.2",
  relational_profile_id = PROFILE_ID,
  engine = "ranger_probability_random_forest",
  r_runtime = list(
    r_version = as.character(getRversion()),
    platform = R.version$platform,
    packages = runtime_packages
  ),
  n_features = n_features,
  n_samples = n_samples,
  total_all_pairs = total_pairs,
  training_pairs = nrow(training),
  training_positive = sum(training$label == 1L),
  training_negative = sum(training$label == 0L),
  oof_pairs = length(oof),
  oof_coverage = 1,
  cv_strategy = "stratified_pair_oof",
  cv_folds = CV_FOLDS,
  cv_repeats = 1L,
  cv_num_trees = CV_TREES,
  final_num_trees = FINAL_TREES,
  threshold_rule = THRESHOLD_RULE,
  selected_threshold = selected_threshold,
  selected_oof_metrics = as.list(selected_metrics),
  available_feature_count = length(FEATURE_COLUMNS),
  selected_feature_count = length(selected_features),
  selected_features = selected_features,
  feature_source_order = FEATURE_COLUMNS,
  threshold_passing_edges = threshold_passing_count,
  post_model_topk_per_feature = POST_MODEL_TOPK,
  post_model_topk_rule = "endpoint union by descending p_keep",
  retained_edges = retained_count,
  training_features_path = training_features_path,
  model_path = model_path,
  prediction_path = prediction_path,
  threshold_passing_path = threshold_passing_path,
  network_path = network_path,
  config_audit_path = config_audit_path
)
write_json(
  model_summary,
  model_summary_path,
  pretty = TRUE,
  auto_unbox = TRUE,
  na = "null"
)
cat(sprintf(
  paste0(
    "NTD32-WT2 relational workflow complete: features=%d, pairs=%.0f, ",
    "threshold_passing=%d, retained=%d, threshold=%.8f\n"
  ),
  n_features,
  total_pairs,
  threshold_passing_count,
  retained_count,
  selected_threshold
))
