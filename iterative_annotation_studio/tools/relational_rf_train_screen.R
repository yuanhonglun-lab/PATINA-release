suppressPackageStartupMessages({
  library(data.table)
  library(jsonlite)
  library(ranger)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L || !file.exists(args[[1]])) {
  stop("Usage: Rscript relational_rf_train_screen.R <model_request.json>")
}
cfg <- jsonlite::fromJSON(args[[1]], simplifyVector = TRUE)
`%||%` <- function(a, b) if (is.null(a)) b else a

required_cfg <- c(
  "training_features_path", "candidate_features_path", "output_dir",
  "model_summary_path", "network_path", "prediction_path"
)
missing_cfg <- required_cfg[!vapply(required_cfg, function(key) {
  value <- cfg[[key]]
  !is.null(value) && nzchar(as.character(value))
}, logical(1))]
if (length(missing_cfg)) {
  stop("Model request is missing fields: ", paste(missing_cfg, collapse = ", "))
}

outdir <- normalizePath(cfg$output_dir, winslash = "/", mustWork = FALSE)
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
seed <- as.integer(cfg$seed %||% 2025L)
cv_folds <- max(2L, as.integer(cfg$cv_folds %||% 3L))
cv_repeats <- max(1L, as.integer(cfg$cv_repeats %||% 6L))
num_trees <- max(100L, as.integer(cfg$num_trees %||% 800L))
final_num_trees <- max(
  num_trees,
  as.integer(cfg$final_num_trees %||% 1200L)
)
top_feature_count <- max(0L, as.integer(cfg$top_features %||% 0L))
num_threads <- max(1L, as.integer(cfg$num_threads %||% 1L))
cv_strategy <- as.character(cfg$cv_strategy %||% "stratified_pair_oof")
post_model_topk <- max(
  0L,
  as.integer(cfg$post_model_topk_per_feature %||% 200L)
)
relational_profile_id <- as.character(
  cfg$relational_profile_id %||% "NTD32-WT2-final-abundance-v1"
)

probability_one <- function(predictions) {
  if (is.null(dim(predictions))) return(as.numeric(predictions))
  columns <- colnames(predictions)
  if (!is.null(columns) && "1" %in% columns) return(as.numeric(predictions[, "1"]))
  as.numeric(predictions[, ncol(predictions)])
}

classification_metrics <- function(y, score, threshold) {
  prediction <- as.integer(score >= threshold)
  # R's sum(logical) may remain a 32-bit integer.  MCC multiplies four
  # confusion-matrix margins, so even a few hundred validation pairs can
  # overflow before sqrt() sees the value.  Promote counts before arithmetic.
  tp <- as.numeric(sum(prediction == 1L & y == 1L))
  fp <- as.numeric(sum(prediction == 1L & y == 0L))
  fn <- as.numeric(sum(prediction == 0L & y == 1L))
  tn <- as.numeric(sum(prediction == 0L & y == 0L))
  precision <- if ((tp + fp) > 0) tp / (tp + fp) else NA_real_
  recall <- if ((tp + fn) > 0) tp / (tp + fn) else NA_real_
  specificity <- if ((tn + fp) > 0) tn / (tn + fp) else NA_real_
  f1 <- if (
    is.finite(precision) && is.finite(recall) && (precision + recall) > 0
  ) 2 * precision * recall / (precision + recall) else NA_real_
  balanced_accuracy <- mean(c(recall, specificity), na.rm = TRUE)
  denominator <- sqrt((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
  mcc <- if (denominator > 0) (tp * tn - fp * fn) / denominator else NA_real_
  data.table(
    threshold = threshold,
    tp = tp, fp = fp, fn = fn, tn = tn,
    precision = precision,
    recall = recall,
    specificity = specificity,
    f1 = f1,
    balanced_accuracy = balanced_accuracy,
    mcc = mcc
  )
}

inverse_class_weights <- function(y) {
  counts <- table(y)
  weights <- sum(counts) / (length(counts) * as.numeric(counts))
  stats::setNames(weights, names(counts))
}

training <- data.table::fread(
  cfg$training_features_path,
  sep = "\t",
  na.strings = c("", "NA", "NaN", "Inf", "-Inf")
)
candidates <- data.table::fread(
  cfg$candidate_features_path,
  sep = "\t",
  na.strings = c("", "NA", "NaN", "Inf", "-Inf")
)
required_training <- c("cid_a", "cid_b", "label")
if (!all(required_training %in% names(training))) {
  stop("Training feature table is missing cid_a, cid_b, or label.")
}
if (!all(c("cid_a", "cid_b") %in% names(candidates))) {
  stop("Candidate feature table is missing cid_a or cid_b.")
}
training[, cid_a := as.character(cid_a)]
training[, cid_b := as.character(cid_b)]
training[, label := as.integer(label)]
if (!all(training$label %in% c(0L, 1L))) {
  stop("Training labels must contain only 0 and 1.")
}
if (length(unique(training$label)) != 2L) {
  stop("Training features require both positive and negative labels.")
}

metadata_columns <- c(
  "cid_a", "cid_b", "label", "spearman_q_value",
  "path_len", "graph_a", "graph_b"
)
feature_columns <- setdiff(intersect(names(training), names(candidates)), metadata_columns)
if (!length(feature_columns)) stop("No shared model feature columns were found.")

feature_medians <- numeric()
usable_features <- character()
for (column in feature_columns) {
  train_values <- suppressWarnings(as.numeric(training[[column]]))
  train_values[!is.finite(train_values)] <- NA_real_
  missing_rate <- mean(is.na(train_values))
  if (!is.finite(missing_rate) || missing_rate >= 0.95) next
  median_value <- stats::median(train_values, na.rm = TRUE)
  if (!is.finite(median_value)) next
  train_values[is.na(train_values)] <- median_value
  if (length(unique(train_values)) <= 1L) next
  candidate_values <- suppressWarnings(as.numeric(candidates[[column]]))
  candidate_values[!is.finite(candidate_values)] <- NA_real_
  candidate_values[is.na(candidate_values)] <- median_value
  training[[column]] <- train_values
  candidates[[column]] <- candidate_values
  usable_features <- c(usable_features, column)
  feature_medians[[column]] <- median_value
}
feature_columns <- usable_features
if (!length(feature_columns)) stop("All model features were empty or constant.")

minimum_validation_pairs <- max(8L, min(20L, floor(nrow(training) / 8L)))
minimum_validation_positive <- max(
  2L, min(5L, floor(sum(training$label == 1L) / 8L))
)
minimum_validation_negative <- max(
  2L, min(5L, floor(sum(training$label == 0L) / 8L))
)

oof_rows <- list()
importance_rows <- list()
split_rows <- list()
split_index <- 0L

fit_cv_split <- function(
  training_index,
  validation_index,
  repeat_index,
  fold_index
) {
    validation_labels <- training$label[validation_index]
    training_labels <- training$label[training_index]
    if (
      length(validation_index) < minimum_validation_pairs ||
      sum(validation_labels == 1L) < minimum_validation_positive ||
      sum(validation_labels == 0L) < minimum_validation_negative ||
      length(training_index) < 30L ||
      length(unique(training_labels)) < 2L
    ) return(FALSE)

    split_index <<- split_index + 1L
    train_x <- as.data.frame(training[training_index, ..feature_columns])
    validation_x <- as.data.frame(training[validation_index, ..feature_columns])
    train_y <- factor(training_labels, levels = c(0L, 1L))
    model <- ranger::ranger(
      x = train_x,
      y = train_y,
      probability = TRUE,
      num.trees = num_trees,
      mtry = max(1L, floor(sqrt(length(feature_columns)))),
      importance = "permutation",
      seed = seed + split_index,
      num.threads = num_threads,
      write.forest = TRUE
    )
    probability <- probability_one(
      predict(model, data = validation_x, num.threads = num_threads)$predictions
    )
    oof_rows[[split_index]] <<- data.table(
      row_id = validation_index,
      cid_a = training$cid_a[validation_index],
      cid_b = training$cid_b[validation_index],
      y = validation_labels,
      p_keep = probability,
      repeat_id = repeat_index,
      fold_id = fold_index,
      split_id = split_index
    )
    importance_rows[[split_index]] <<- data.table(
      feature = names(model$variable.importance),
      importance = as.numeric(model$variable.importance),
      split_id = split_index
    )
    split_rows[[split_index]] <<- data.table(
      split_id = split_index,
      repeat_id = repeat_index,
      fold_id = fold_index,
      cv_strategy = cv_strategy,
      train_pairs = length(training_index),
      validation_pairs = length(validation_index),
      validation_positive = sum(validation_labels == 1L),
      validation_negative = sum(validation_labels == 0L)
    )
    TRUE
}

if (identical(cv_strategy, "stratified_pair_oof")) {
  for (repeat_index in seq_len(cv_repeats)) {
    fold_assignment <- integer(nrow(training))
    for (class_label in c(0L, 1L)) {
      class_index <- which(training$label == class_label)
      set.seed(seed + repeat_index * 1009L + class_label * 100003L)
      fold_assignment[class_index] <- sample(
        rep(seq_len(cv_folds), length.out = length(class_index))
      )
    }
    for (fold_index in seq_len(cv_folds)) {
      validation_index <- which(fold_assignment == fold_index)
      training_index <- which(fold_assignment != fold_index)
      fit_cv_split(
        training_index,
        validation_index,
        repeat_index,
        fold_index
      )
    }
  }
} else if (identical(cv_strategy, "repeated_node_disjoint")) {
  nodes <- sort(unique(c(training$cid_a, training$cid_b)))
  for (repeat_index in seq_len(cv_repeats)) {
    set.seed(seed + repeat_index * 1009L)
    assignments <- sample(rep(seq_len(cv_folds), length.out = length(nodes)))
    names(assignments) <- nodes
    fold_a <- unname(assignments[training$cid_a])
    fold_b <- unname(assignments[training$cid_b])
    for (fold_index in seq_len(cv_folds)) {
      validation_index <- which(fold_a == fold_index & fold_b == fold_index)
      training_index <- which(fold_a != fold_index & fold_b != fold_index)
      fit_cv_split(
        training_index,
        validation_index,
        repeat_index,
        fold_index
      )
    }
  }
} else {
  stop("Unsupported CV strategy: ", cv_strategy)
}
if (!length(oof_rows)) {
  stop(
    "No valid OOF split could be constructed for strategy ", cv_strategy, ". ",
    "The mapped Seed set is too small or topologically concentrated."
  )
}

oof_long <- rbindlist(oof_rows)
oof <- oof_long[
  ,
  .(
    cid_a = first(cid_a),
    cid_b = first(cid_b),
    y = first(y),
    p_keep = mean(p_keep),
    votes = .N,
    split_ids = paste(sort(unique(split_id)), collapse = ";")
  ),
  by = row_id
]
setorder(oof, row_id)
threshold_grid <- sort(unique(c(0, oof$p_keep, 1)))
threshold_curve <- rbindlist(lapply(
  threshold_grid,
  function(threshold) classification_metrics(oof$y, oof$p_keep, threshold)
))
setorder(threshold_curve, -balanced_accuracy, -mcc, -f1, threshold)
selected_metrics <- threshold_curve[1]
selected_threshold <- as.numeric(selected_metrics$threshold)

importance <- rbindlist(importance_rows)[
  ,
  .(
    mean_importance = mean(importance, na.rm = TRUE),
    median_importance = stats::median(importance, na.rm = TRUE),
    sd_importance = stats::sd(importance, na.rm = TRUE),
    split_count = .N
  ),
  by = feature
]
setorder(importance, -median_importance, -mean_importance, feature)
selected_features <- if (top_feature_count > 0L) {
  head(importance$feature, min(top_feature_count, nrow(importance)))
} else {
  feature_columns
}
if (!length(selected_features)) stop("Feature selection returned no variables.")

final_y <- factor(training$label, levels = c(0L, 1L))
final_model <- ranger::ranger(
  x = as.data.frame(training[, ..selected_features]),
  y = final_y,
  probability = TRUE,
  num.trees = final_num_trees,
  mtry = max(1L, floor(sqrt(length(selected_features)))),
  importance = "permutation",
  seed = seed,
  num.threads = num_threads,
  write.forest = TRUE
)

model_path <- file.path(outdir, "relational_rf_model.rds")
saveRDS(
  list(
    model = final_model,
    selected_features = selected_features,
    feature_medians = feature_medians[selected_features],
    threshold = selected_threshold
  ),
  model_path
)
fwrite(oof, file.path(outdir, "oof_predictions.tsv"), sep = "\t")
fwrite(
  threshold_curve[order(threshold)],
  file.path(outdir, "threshold_curve_oof.tsv"),
  sep = "\t"
)
fwrite(importance, file.path(outdir, "feature_importance.tsv"), sep = "\t")
fwrite(rbindlist(split_rows), file.path(outdir, "oof_cv_splits.tsv"), sep = "\t")

prediction_path <- normalizePath(
  cfg$prediction_path, winslash = "/", mustWork = FALSE
)
network_path <- normalizePath(cfg$network_path, winslash = "/", mustWork = FALSE)
if (file.exists(prediction_path)) file.remove(prediction_path)
if (file.exists(network_path)) file.remove(network_path)
threshold_retained_path <- file.path(outdir, "threshold_passing_edges.tmp.tsv")
if (file.exists(threshold_retained_path)) file.remove(threshold_retained_path)
chunk_size <- 250000L
candidate_count <- nrow(candidates)
threshold_kept_count <- 0L
first_prediction_chunk <- TRUE
first_retained_chunk <- TRUE
for (start in seq.int(1L, candidate_count, by = chunk_size)) {
  stop_index <- min(candidate_count, start + chunk_size - 1L)
  index <- start:stop_index
  probability <- probability_one(
    predict(
      final_model,
      data = as.data.frame(candidates[index, ..selected_features]),
      num.threads = num_threads
    )$predictions
  )
  prediction <- as.integer(probability >= selected_threshold)
  output <- data.table(
    signal_a = as.character(candidates$cid_a[index]),
    signal_b = as.character(candidates$cid_b[index]),
    signed_correlation = as.numeric(candidates$spearman_r[index]),
    abs_correlation = as.numeric(candidates$spearman_abs_r[index]),
    q_value = if ("spearman_q_value" %in% names(candidates)) {
      as.numeric(candidates$spearman_q_value[index])
    } else {
      NA_real_
    },
    p_keep = probability,
    selected = prediction
  )
  fwrite(
    output,
    prediction_path,
    sep = "\t",
    append = !first_prediction_chunk,
    col.names = first_prediction_chunk
  )
  first_prediction_chunk <- FALSE
  retained <- output[selected == 1L]
  if (nrow(retained)) {
    fwrite(
      retained,
      threshold_retained_path,
      sep = "\t",
      append = !first_retained_chunk,
      col.names = first_retained_chunk
    )
    first_retained_chunk <- FALSE
    threshold_kept_count <- threshold_kept_count + nrow(retained)
  }
}

if (first_retained_chunk) {
  fwrite(
    data.table(
      signal_a = character(),
      signal_b = character(),
      edge_score = numeric(),
      network_type = character(),
      n_matched_peaks = integer()
    ),
    network_path,
    sep = "\t"
  )
  kept_count <- 0L
} else {
  retained <- fread(
    threshold_retained_path,
    sep = "\t",
    colClasses = list(character = c("signal_a", "signal_b"))
  )
  retained[, edge_id := .I]
  if (post_model_topk > 0L && nrow(retained)) {
    directed <- rbindlist(list(
      retained[, .(edge_id, node = signal_a, other = signal_b, p_keep)],
      retained[, .(edge_id, node = signal_b, other = signal_a, p_keep)]
    ))
    setorder(directed, node, -p_keep, other, edge_id)
    directed[, endpoint_rank := seq_len(.N), by = node]
    keep_ids <- unique(
      directed[endpoint_rank <= post_model_topk, edge_id]
    )
    retained <- retained[edge_id %in% keep_ids]
    rm(directed, keep_ids)
    invisible(gc())
  }
  setorder(retained, -p_keep, signal_a, signal_b)
  network <- retained[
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
  kept_count <- nrow(network)
  rm(network, retained)
  invisible(gc())
}
if (file.exists(threshold_retained_path)) file.remove(threshold_retained_path)

model_summary <- list(
  ok = TRUE,
  relational_profile_id = relational_profile_id,
  r_runtime = list(
    r_version = as.character(getRversion()),
    platform = R.version$platform,
    packages = list(
      data.table = as.character(packageVersion("data.table")),
      jsonlite = as.character(packageVersion("jsonlite")),
      ranger = as.character(packageVersion("ranger")),
      Rcpp = as.character(packageVersion("Rcpp")),
      RcppEigen = as.character(packageVersion("RcppEigen")),
      Matrix = as.character(packageVersion("Matrix")),
      lattice = as.character(packageVersion("lattice"))
    )
  ),
  engine = "ranger_probability_random_forest",
  cv_strategy = cv_strategy,
  cv_folds_requested = cv_folds,
  cv_repeats_requested = cv_repeats,
  valid_cv_splits = split_index,
  training_pairs = nrow(training),
  training_positive = sum(training$label == 1L),
  training_negative = sum(training$label == 0L),
  oof_pairs = nrow(oof),
  oof_coverage = nrow(oof) / nrow(training),
  threshold_rule = "maximum pooled OOF balanced accuracy; MCC and F1 tie-breaks",
  selected_threshold = selected_threshold,
  selected_oof_metrics = as.list(selected_metrics),
  available_feature_count = length(feature_columns),
  selected_features = selected_features,
  cv_num_trees = num_trees,
  final_num_trees = final_num_trees,
  candidate_edges = candidate_count,
  threshold_passing_edges = threshold_kept_count,
  post_model_topk_per_feature = post_model_topk,
  post_model_topk_rule = "endpoint union by descending p_keep",
  retained_edges = kept_count,
  model_path = model_path,
  prediction_path = prediction_path,
  network_path = network_path
)
jsonlite::write_json(
  model_summary,
  cfg$model_summary_path,
  pretty = TRUE,
  auto_unbox = TRUE,
  na = "null"
)
cat(
  sprintf(
    paste0(
      "Relational RF complete: training=%d, candidates=%d, ",
      "threshold_passing=%d, retained=%d, threshold=%.6f\n"
    ),
    nrow(training), candidate_count, threshold_kept_count,
    kept_count, selected_threshold
  )
)
