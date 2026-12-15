args <- commandArgs(trailingOnly = TRUE)
out <- args[[1]]
if (!requireNamespace("Maaslin2", quietly = TRUE)) stop("Maaslin2 is not installed")
s <- jsonlite::fromJSON(file.path(out, "settings.json"))
s$targets <- as.character(s$targets)
s$covariates <- as.character(s$covariates)
s$categorical_covariates <- as.character(s$categorical_covariates)
features <- read.csv(file.path(out, "feature_relative_abundance.csv"), row.names = 1, check.names = FALSE)
meta <- read.csv(file.path(out, "aligned_metadata.csv"), row.names = 1, check.names = FALSE, colClasses = "character")
rows <- list()
for (i in seq_along(s$targets)) {
  target <- s$targets[[i]]
  columns <- c(target, s$covariates)
  model_meta <- meta[, columns, drop = FALSE]
  for (column in columns) {
    if (column %in% s$categorical_covariates) model_meta[[column]] <- factor(model_meta[[column]])
    else model_meta[[column]] <- as.numeric(model_meta[[column]])
  }
  model_meta <- model_meta[complete.cases(model_meta), , drop = FALSE]
  # Stable internal names keep metadata names with spaces/punctuation out of formulas.
  names(model_meta) <- paste0("v", seq_along(columns))
  model_meta <- droplevels(model_meta)
  design <- model.matrix(reformulate(names(model_meta)), model_meta)
  if (qr(design)$rank < ncol(design)) stop(paste(target, ": selected variables are collinear"))
  if (nrow(design) <= ncol(design) + 2) stop(paste(target, ": too few complete samples for the selected covariates"))
  input <- t(as.matrix(features[, rownames(model_meta), drop = FALSE]))
  keep <- apply(input, 2, function(x) length(unique(x)) > 1)
  if (!any(keep)) stop(paste(target, ": all features are constant"))
  data <- as.data.frame(input[, keep, drop = FALSE], check.names = FALSE)
  original_ids <- names(data)
  names(data) <- paste0("f", seq_along(original_ids))
  fit <- Maaslin2::Maaslin2(input_data = data, input_metadata = model_meta,
    output = file.path(out, paste0("model_", i)), fixed_effects = names(model_meta),
    normalization = "NONE", transform = "LOG", analysis_method = "LM", standardize = TRUE,
    min_prevalence = 0, min_abundance = 0, min_variance = 0,
    correction = "BH", plot_heatmap = FALSE, plot_scatter = FALSE, cores = 1)
  result <- fit$results[fit$results$metadata == "v1", , drop = FALSE]
  if (!nrow(result)) stop(paste(target, ": no target coefficients returned"))
  feature_ids <- original_ids[match(result$feature, names(data))]
  rows[[i]] <- data.frame(feature = feature_ids, variable = target, effect = result$coef,
                          p_value = result$pval, n = nrow(model_meta), status = "tested")
}
write.csv(do.call(rbind, rows), file.path(out, "model_results.csv"), row.names = FALSE)
s$Maaslin2_version <- as.character(packageVersion("Maaslin2"))
s$effect_units <- "coefficient for standardized target in MaAsLin2 LOG-transformed relative abundance model"
s$R_version <- R.version.string
jsonlite::write_json(s, file.path(out, "settings.json"), auto_unbox = TRUE, pretty = TRUE)
