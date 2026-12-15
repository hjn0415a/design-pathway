library(ggplot2)
library(dplyr)
library(tidyr)
library(scales)

args <- commandArgs(trailingOnly = TRUE)
if (!length(args) %in% c(4, 5)) stop("Usage: Rscript run_taxonomy_composition.R <workspace> <rank> <group_col> <top_n> [options_json]")

workspace <- args[1]
rank <- args[2]
group_col <- args[3]
top_n <- as.integer(args[4])
options <- if (length(args) == 5) jsonlite::fromJSON(args[5]) else list(run_da = FALSE)
run_da <- isTRUE(options$run_da)
covariates <- if (run_da) as.character(options$covariates) else character()
if (group_col %in% covariates) stop("The group column cannot also be a covariate.")
if (anyDuplicated(covariates)) stop("Covariate columns must be unique.")
if ("SampleID" %in% c(group_col, covariates)) stop("SampleID cannot be a group or covariate.")
if (is.na(top_n) || top_n < 1 || top_n > 50) stop("Top N must be between 1 and 50.")
if (run_da && !requireNamespace("Maaslin2", quietly = TRUE)) {
  stop("Maaslin2 is not installed. Install the backend R dependency before running differential abundance.")
}

asv_dir <- file.path(workspace, "asv")
taxonomy_dir <- file.path(workspace, "taxonomy")
metadata_dir <- file.path(workspace, "metadata")
output_dir <- file.path(taxonomy_dir, "composition")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

rel_files <- list.files(file.path(asv_dir, "normalization"), pattern = "^rel_.*\\.csv$", full.names = TRUE)
asv_files <- list.files(asv_dir, pattern = "\\.csv$", full.names = TRUE)
filtered_files <- asv_files[grepl("^filtered_", basename(asv_files))]
asv_path <- if (length(rel_files) > 0) rel_files[1] else if (length(filtered_files) > 0) filtered_files[1] else asv_files[1]
taxonomy_path <- list.files(taxonomy_dir, pattern = "\\.csv$", full.names = TRUE)[1]
metadata_path <- list.files(metadata_dir, pattern = "\\.csv$", full.names = TRUE)[1]

asv <- read.csv(asv_path, row.names = 1, check.names = FALSE)
taxonomy <- read.csv(taxonomy_path, check.names = FALSE)
metadata <- read.csv(metadata_path, check.names = FALSE, colClasses = "character")

if (!grepl("^rel_", basename(asv_path))) {
  asv[is.na(asv)] <- 0
  asv <- as.data.frame(lapply(asv, as.numeric), row.names = rownames(asv), check.names = FALSE)
  asv <- sweep(asv, 2, colSums(asv), "/")
  asv[is.na(asv)] <- 0
}

if (!"SampleID" %in% colnames(metadata)) colnames(metadata)[1] <- "SampleID"
missing_columns <- setdiff(c(group_col, covariates), colnames(metadata))
if (length(missing_columns)) stop(paste("Metadata columns not found:", paste(missing_columns, collapse = ", ")))
if (anyNA(metadata$SampleID) || anyDuplicated(metadata$SampleID)) stop("SampleID must be present and unique.")
metadata <- metadata[!is.na(metadata[[group_col]]) & trimws(as.character(metadata[[group_col]])) != "", , drop = FALSE]

if ("Feature ID" %in% colnames(taxonomy)) {
  rownames(taxonomy) <- taxonomy[["Feature ID"]]
} else if ("#ASV_ID" %in% colnames(taxonomy)) {
  rownames(taxonomy) <- taxonomy[["#ASV_ID"]]
} else {
  rownames(taxonomy) <- taxonomy[[1]]
}

if ("Taxon" %in% colnames(taxonomy)) {
  ranks <- c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species")
  feature_ids <- rownames(taxonomy)
  parsed <- strsplit(as.character(taxonomy$Taxon), ";", fixed = TRUE)
  taxonomy <- as.data.frame(do.call(rbind, lapply(parsed, function(x) {
    x <- sub("^[a-z]__", "", trimws(x))
    out <- setNames(rep(NA_character_, length(ranks)), ranks)
    out[seq_len(min(length(x), length(ranks)))] <- x[seq_len(min(length(x), length(ranks)))]
    out
  })), stringsAsFactors = FALSE)
  rownames(taxonomy) <- feature_ids
}

common_features <- intersect(rownames(asv), rownames(taxonomy))
common_samples <- intersect(colnames(asv), metadata$SampleID)
asv <- asv[common_features, common_samples, drop = FALSE]
taxonomy <- taxonomy[common_features, , drop = FALSE]
metadata <- metadata[match(common_samples, metadata$SampleID), , drop = FALSE]
if (!length(common_samples) || !length(common_features)) stop("No matching samples or taxonomy features.")
if (!rank %in% colnames(taxonomy)) stop(paste("Taxonomy rank not found:", rank))

taxon <- taxonomy[[rank]]
taxon[is.na(taxon) | taxon == "" | taxon == "NA"] <- "Unclassified"

taxon_rel <- as.data.frame(asv, check.names = FALSE) %>%
  mutate(Taxon = taxon) %>%
  group_by(Taxon) %>%
  summarise(across(all_of(common_samples), sum), .groups = "drop")

composition_long <- taxon_rel %>%
  pivot_longer(cols = -Taxon, names_to = "SampleID", values_to = "RelativeAbundance") %>%
  left_join(metadata[, c("SampleID", group_col)], by = "SampleID") %>%
  rename(Group = all_of(group_col))

top_taxa <- composition_long %>%
  group_by(Taxon) %>%
  summarise(mean_abundance = mean(RelativeAbundance), .groups = "drop") %>%
  arrange(desc(mean_abundance)) %>%
  slice_head(n = top_n) %>%
  pull(Taxon)

sample_composition <- composition_long %>%
  mutate(Taxon = ifelse(Taxon %in% top_taxa, Taxon, "Others")) %>%
  group_by(SampleID, Group, Taxon) %>%
  summarise(RelativeAbundance = sum(RelativeAbundance), .groups = "drop")

group_composition <- sample_composition %>%
  group_by(Group, Taxon) %>%
  summarise(RelativeAbundance = mean(RelativeAbundance), .groups = "drop")

sample_plot <- ggplot(sample_composition, aes(x = SampleID, y = RelativeAbundance, fill = Taxon)) +
  geom_col(width = 0.9) +
  facet_grid(~ Group, scales = "free_x", space = "free_x") +
  scale_y_continuous(labels = scales::percent_format()) +
  labs(title = paste(rank, "composition by sample"), x = "Sample", y = "Relative abundance") +
  theme_bw(base_size = 12) +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())

group_plot <- ggplot(group_composition, aes(x = Group, y = RelativeAbundance, fill = Taxon)) +
  geom_col(width = 0.75) +
  scale_y_continuous(labels = scales::percent_format()) +
  labs(title = paste(rank, "composition by group"), x = group_col, y = "Mean relative abundance") +
  theme_bw(base_size = 12)

prefix <- paste0("composition_", rank, "_top", top_n)
sample_csv_path <- file.path(output_dir, paste0(prefix, "_sample.csv"))
group_csv_path <- file.path(output_dir, paste0(prefix, "_group.csv"))
sample_plot_path <- file.path(output_dir, paste0(prefix, "_sample.png"))
group_plot_path <- file.path(output_dir, paste0(prefix, "_group.png"))

run_maaslin2 <- function() {
  min_prevalence <- if (is.null(options$min_prevalence)) 0.1 else options$min_prevalence
  min_abundance <- if (is.null(options$min_abundance)) 0 else options$min_abundance
  fdr_threshold <- if (is.null(options$fdr_threshold)) 0.05 else options$fdr_threshold
  if (!is.finite(min_prevalence) || min_prevalence < 0 || min_prevalence >= 1 ||
      !is.finite(min_abundance) || min_abundance < 0 || min_abundance > 1 ||
      !is.finite(fdr_threshold) || fdr_threshold <= 0 || fdr_threshold > 1) {
    stop("Invalid MaAsLin2 filtering or FDR threshold.")
  }
  group_levels <- sort(unique(metadata[[group_col]]))
  if (length(group_levels) < 2) stop("MaAsLin2 requires at least two groups.")
  reference_group <- options$reference_group
  if (is.null(reference_group)) reference_group <- group_levels[1]
  if (!reference_group %in% group_levels) stop("Reference group not found.")

  # Safe internal IDs avoid collisions when Maaslin2 sanitizes taxa and metadata names.
  group_ids <- paste0("Level", seq_along(group_levels))
  reference_id <- group_ids[match(reference_group, group_levels)]
  model_metadata <- data.frame(
    Group = relevel(factor(group_ids[match(metadata[[group_col]], group_levels)], levels = group_ids),
                    ref = reference_id), row.names = metadata$SampleID
  )
  variable_ids <- c("Group", if (length(covariates)) paste0("Covariate", seq_along(covariates)))
  variable_names <- c(group_col, covariates)
  value_maps <- list(Group = setNames(group_levels, group_ids))
  covariate_types <- character()
  for (i in seq_along(covariates)) {
    value <- metadata[[covariates[i]]]
    value[!is.na(value) & trimws(value) == ""] <- NA
    value <- type.convert(value, as.is = TRUE)
    variable <- variable_ids[i + 1]
    if (is.numeric(value)) {
      value[!is.finite(value)] <- NA
      model_metadata[[variable]] <- value
      covariate_types[i] <- "continuous"
    } else {
      labels <- sort(unique(as.character(value[!is.na(value)])))
      ids <- if (length(labels)) paste0("Category", seq_along(labels)) else character()
      model_metadata[[variable]] <- factor(ids[match(as.character(value), labels)], levels = ids)
      value_maps[[variable]] <- setNames(labels, ids)
      covariate_types[i] <- "categorical"
    }
  }
  feature_ids <- paste0("Taxon", seq_len(nrow(taxon_rel)))
  features <- as.data.frame(t(as.matrix(taxon_rel[, common_samples, drop = FALSE])), check.names = FALSE)
  colnames(features) <- feature_ids
  if (any(!is.finite(as.matrix(features))) || any(as.matrix(features) < 0)) {
    stop("MaAsLin2 requires finite, nonnegative relative abundances.")
  }
  complete <- complete.cases(model_metadata) & rowSums(features) > 0
  model_metadata <- droplevels(model_metadata[complete, , drop = FALSE])
  features <- features[complete, , drop = FALSE]
  if (!reference_id %in% model_metadata$Group) stop("No reference-group samples remain after excluding missing data.")
  if (nlevels(model_metadata$Group) < 2) stop("At least two groups must remain after excluding missing data.")
  for (variable in variable_ids[-1]) {
    if (length(unique(model_metadata[[variable]])) < 2) stop("A selected covariate has fewer than two values after excluding missing data.")
  }
  design <- model.matrix(reformulate(variable_ids), data = model_metadata)
  model_rank <- qr(design)$rank
  if (model_rank < ncol(design)) stop("Group and covariates are linearly dependent; the model is singular.")
  if (nrow(design) <= model_rank) stop("Insufficient samples for the selected MaAsLin2 model.")

  # Match MaAsLin2's prevalence/variance filters; Top N only affects composition plots.
  eligible <- colSums(features > min_abundance) > nrow(features) * min_prevalence &
    vapply(features, var, numeric(1)) > 0
  engine_output <- tempfile("taxonomy-maaslin2-")
  on.exit(unlink(engine_output, recursive = TRUE))
  log_path <- file.path(output_dir, paste0(prefix, "_maaslin2.log"))
  results <- data.frame(feature = character(), metadata = character(), value = character(),
                        coef = numeric(), stderr = numeric(), N = integer(), N.not.zero = integer(),
                        pval = numeric(), qval = numeric())
  if (any(eligible)) {
    set.seed(42)
    fit <- Maaslin2::Maaslin2(
      input_data = features, input_metadata = model_metadata, output = engine_output,
      fixed_effects = variable_ids, random_effects = NULL,
      normalization = "NONE", transform = "LOG", analysis_method = "LM",
      min_abundance = min_abundance, min_prevalence = min_prevalence, min_variance = 0,
      correction = "BH", max_significance = fdr_threshold, standardize = FALSE,
      plot_heatmap = FALSE, plot_scatter = FALSE, cores = 1, save_models = FALSE
    )
    results <- fit$results
    if (is.null(results) || !all(c("feature", "metadata", "value", "coef", "stderr", "pval", "qval") %in% names(results))) {
      stop("MaAsLin2 did not return the expected association results.")
    }
    if (!file.copy(file.path(engine_output, "maaslin2.log"), log_path, overwrite = TRUE)) {
      stop("Could not save the MaAsLin2 analysis log.")
    }
  } else {
    writeLines("No taxa passed the selected prevalence, abundance, and variance filters.", log_path)
  }
  group_results <- results[results$metadata == "Group", , drop = FALSE]
  for (variable in variable_ids) {
    rows <- which(results$metadata == variable)
    if (length(rows) && !is.null(value_maps[[variable]])) {
      results$value[rows] <- unname(value_maps[[variable]][as.character(results$value[rows])])
    }
  }
  if (nrow(group_results)) {
    group_results$value <- unname(value_maps$Group[as.character(group_results$value)])
  }
  annotate_results <- function(table) {
    table$feature <- taxon_rel$Taxon[match(table$feature, feature_ids)]
    table$metadata <- variable_names[match(table$metadata, variable_ids)]
    table$reference_group <- rep(reference_group, nrow(table))
    table$adjusted <- rep(length(covariates) > 0, nrow(table))
    table$significant <- !is.na(table$qval) & table$qval <= fdr_threshold
    table$ci_lower <- table$coef - qt(0.975, nrow(features) - model_rank) * table$stderr
    table$ci_upper <- table$coef + qt(0.975, nrow(features) - model_rank) * table$stderr
    table[order(table$qval, table$pval, na.last = TRUE), , drop = FALSE]
  }
  results <- annotate_results(results)
  group_results <- annotate_results(group_results)
  group_path <- file.path(output_dir, paste0(prefix, "_maaslin2_group.csv"))
  all_path <- file.path(output_dir, paste0(prefix, "_maaslin2_all.csv"))
  settings_path <- file.path(output_dir, paste0(prefix, "_maaslin2_settings.csv"))
  effects_path <- file.path(output_dir, paste0(prefix, "_maaslin2_effects.png"))
  write.csv(group_results, group_path, row.names = FALSE)
  write.csv(results, all_path, row.names = FALSE)

  covariate_references <- vapply(variable_ids[-1], function(variable) {
    if (!is.factor(model_metadata[[variable]])) return("")
    name <- variable_names[match(variable, variable_ids)]
    label <- value_maps[[variable]][levels(model_metadata[[variable]])[1]]
    paste(name, label, sep = ": ")
  }, character(1))
  settings <- data.frame(
    method = "MaAsLin2", package_version = as.character(packageVersion("Maaslin2")),
    R_version = R.version.string, taxonomy_rank = rank, group_column = group_col,
    reference_group = reference_group, covariates = paste(covariates, collapse = ", "),
    covariate_types = paste(paste(covariates, covariate_types, sep = ": "), collapse = "; "),
    covariate_references = paste(covariate_references[nzchar(covariate_references)], collapse = "; "),
    formula = paste("MaAsLin2_LOG(relative abundance) ~", paste(variable_names, collapse = " + ")),
    normalization = "NONE (relative abundance input)", transform = "LOG", analysis_method = "LM",
    zero_handling = "Zeros replaced with half the smallest positive abundance per taxon before log2",
    correction = "BH", q_value_scope = "All modeled taxon-metadata associations",
    fdr_threshold = fdr_threshold, min_prevalence = min_prevalence, min_abundance = min_abundance,
    min_variance = 0,
    standardize = FALSE, n_samples = nrow(features), n_excluded = nrow(metadata) - nrow(features),
    n_taxa_input = ncol(features), n_taxa_passed_filters = sum(eligible),
    n_group_associations = nrow(group_results), n_significant = sum(group_results$significant),
    source_asv = basename(asv_path), source_metadata = basename(metadata_path),
    source_taxonomy = basename(taxonomy_path), seed = 42
  )
  write.csv(settings, settings_path, row.names = FALSE)

  plot_data <- group_results %>%
    filter(is.finite(coef), is.finite(stderr)) %>%
    group_by(value) %>% slice_head(n = 20) %>% ungroup()
  if (nrow(plot_data)) {
    plot_data$comparison <- paste(plot_data$value, "vs", reference_group)
    plot_data$feature <- factor(plot_data$feature, levels = rev(unique(plot_data$feature)))
    effects_plot <- ggplot(plot_data, aes(x = coef, y = feature, color = significant)) +
      geom_vline(xintercept = 0, color = "grey65", linetype = 2) +
      geom_segment(aes(x = ci_lower, xend = ci_upper, yend = feature), linewidth = 0.6) +
      geom_point(size = 2.5) + facet_wrap(~ comparison, scales = "free_y", ncol = 2) +
      scale_color_manual(values = c("FALSE" = "#777777", "TRUE" = "#B33C57"),
                         labels = c("Not significant", paste0("q <= ", fdr_threshold)), drop = FALSE) +
      labs(title = "MaAsLin2 group associations", x = "Coefficient (95% CI)", y = NULL, color = NULL) +
      theme_bw(base_size = 11) + theme(legend.position = "bottom")
  } else {
    effects_plot <- ggplot() + annotate("text", x = 0, y = 0, label = "No estimable group associations") + theme_void()
  }
  comparisons <- max(1, length(unique(plot_data$value)))
  ggsave(effects_path, effects_plot, width = if (comparisons > 1) 12 else 8,
         height = max(4, min(20, nrow(plot_data)) * 0.28 + 1.5) * ceiling(comparisons / 2),
         dpi = 200, limitsize = FALSE)
  c(group_path, all_path, settings_path, effects_path, log_path)
}

da_paths <- if (run_da) run_maaslin2() else character()

write.csv(sample_composition, sample_csv_path, row.names = FALSE)
write.csv(group_composition, group_csv_path, row.names = FALSE)
ggsave(sample_plot_path, sample_plot, width = 12, height = 7, dpi = 200, limitsize = FALSE)
ggsave(group_plot_path, group_plot, width = 8, height = 6, dpi = 200)

cat(sample_csv_path, "\n", sep = "")
cat(group_csv_path, "\n", sep = "")
cat(sample_plot_path, "\n", sep = "")
cat(group_plot_path, "\n", sep = "")
for (path in da_paths) cat(path, "\n", sep = "")
