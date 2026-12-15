library(ggplot2)
library(dplyr)
library(vegan)
library(ape)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) stop("Usage: Rscript run_beta_diversity.R <workspace> <group_col> <distance_method> [covariate_col ...]")

workspace <- args[1]
group_col <- args[2]
distance_method <- args[3]
covariates <- args[-c(1, 2, 3)]
adjust_covariates <- length(covariates) > 0
if (!distance_method %in% c("bray", "jaccard")) stop("Distance method must be bray or jaccard.")
if (group_col %in% covariates) stop("The group column cannot also be a covariate.")
if (anyDuplicated(covariates)) stop("Covariate columns must be unique.")
if ("SampleID" %in% c(group_col, covariates)) stop("SampleID cannot be a group or covariate.")

asv_dir <- file.path(workspace, "asv")
metadata_dir <- file.path(workspace, "metadata")
output_dir <- file.path(asv_dir, "beta_diversity")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

asv_files <- list.files(asv_dir, pattern = "\\.csv$", full.names = TRUE)
filtered_files <- asv_files[grepl("^filtered_", basename(asv_files))]
asv_path <- if (length(filtered_files) > 0) filtered_files[1] else asv_files[1]
metadata_path <- list.files(metadata_dir, pattern = "\\.csv$", full.names = TRUE)[1]

asv <- read.csv(asv_path, row.names = 1, check.names = FALSE)
metadata <- read.csv(metadata_path, check.names = FALSE)
if (!"SampleID" %in% colnames(metadata)) colnames(metadata)[1] <- "SampleID"
missing_columns <- setdiff(c(group_col, covariates), colnames(metadata))
if (length(missing_columns) > 0) {
  stop(paste("Metadata columns not found:", paste(missing_columns, collapse = ", ")))
}
metadata <- metadata[!is.na(metadata[[group_col]]) & trimws(as.character(metadata[[group_col]])) != "", , drop = FALSE]

common_samples <- intersect(colnames(asv), metadata$SampleID)
asv <- asv[, common_samples, drop = FALSE]
metadata <- metadata[match(common_samples, metadata$SampleID), , drop = FALSE]
rownames(metadata) <- metadata$SampleID

asv[is.na(asv)] <- 0
asv <- as.data.frame(lapply(asv, as.numeric), row.names = rownames(asv), check.names = FALSE)
count_mat <- t(asv)
model_metadata <- data.frame(Group = factor(metadata[[group_col]]), row.names = metadata$SampleID)
# Internal names preserve metadata columns named Group or containing spaces.
covariate_terms <- if (adjust_covariates) paste0("Covariate", seq_along(covariates)) else character()
for (i in seq_along(covariates)) {
  value <- metadata[[covariates[i]]]
  if (is.character(value)) value[trimws(value) == ""] <- NA
  model_metadata[[covariate_terms[i]]] <- if (is.numeric(value)) value else factor(value)
}

if (nlevels(model_metadata$Group) < 2) {
  stop("Beta diversity requires at least two groups with metadata values.")
}

dist_mat <- vegan::vegdist(count_mat, method = distance_method, binary = distance_method == "jaccard")
pcoa <- ape::pcoa(dist_mat)
var_exp <- round(100 * pcoa$values$Relative_eig[1:2], 1)

pcoa_df <- data.frame(
  SampleID = rownames(count_mat),
  PCoA1 = pcoa$vectors[, 1],
  PCoA2 = pcoa$vectors[, 2],
  Group = model_metadata[rownames(count_mat), "Group", drop = TRUE]
)

pcoa_plot <- ggplot(pcoa_df, aes(PCoA1, PCoA2, color = Group)) +
  geom_point(size = 3, alpha = 0.9) +
  stat_ellipse(type = "t", linetype = 2, linewidth = 0.7) +
  labs(
    title = paste("PCoA -", distance_method),
    x = paste0("PCoA1 (", var_exp[1], "%)"),
    y = paste0("PCoA2 (", var_exp[2], "%)")
  ) +
  theme_bw(base_size = 13)

complete <- complete.cases(model_metadata)
for (column in names(model_metadata)) {
  if (is.numeric(model_metadata[[column]])) {
    complete <- complete & is.finite(model_metadata[[column]])
  }
}
distance_matrix <- as.matrix(dist_mat)
model_terms <- reformulate(c(covariate_terms, "Group"))

run_permanova <- function(samples, label1 = NA_character_, label2 = NA_character_) {
  kept_samples <- samples[complete[match(samples, rownames(model_metadata))]]
  sub_meta <- droplevels(model_metadata[kept_samples, , drop = FALSE])
  result <- data.frame(
    group1 = label1, group2 = label2,
    test = if (adjust_covariates) "PERMANOVA (covariate-adjusted)" else "PERMANOVA",
    adjusted = adjust_covariates,
    covariates = paste(covariates, collapse = ", "),
    R2 = NA_real_, F = NA_real_, p_value = NA_real_,
    n_samples = length(kept_samples), n_excluded = length(samples) - length(kept_samples),
    status = "ok", message = ""
  )
  calculate <- function() {
    if (nlevels(sub_meta$Group) < 2) {
      stop("At least two groups are required after excluding missing covariates.")
    }
    for (i in seq_along(covariates)) {
      if (length(unique(sub_meta[[covariate_terms[i]]])) < 2) {
        stop(paste("Covariate has fewer than two values:", covariates[i]))
      }
    }
    design <- model.matrix(model_terms, data = sub_meta)
    rank <- qr(design)$rank
    if (rank < ncol(design)) {
      stop("Group and covariates are linearly dependent; the model is singular.")
    }
    if (nrow(design) <= rank) stop("Insufficient samples for the selected model.")

    sub_dist <- as.dist(distance_matrix[kept_samples, kept_samples, drop = FALSE])
    formula <- reformulate(c(covariate_terms, "Group"), response = "sub_dist")
    set.seed(42)
    fit <- vegan::adonis2(formula, data = sub_meta, permutations = 999,
                         by = if (adjust_covariates) "margin" else NULL)
    # Marginal tests report each term; extract Group rather than the overall model.
    group_result <- fit[if (adjust_covariates) "Group" else "Model", , drop = FALSE]
    values <- c(group_result$R2, group_result$F, group_result$`Pr(>F)`)
    if (length(values) != 3 || any(!is.finite(values))) {
      stop("PERMANOVA could not estimate the group effect for these samples.")
    }
    values
  }
  tryCatch({
    values <- calculate()
    result$R2 <- values[1]
    result$F <- values[2]
    result$p_value <- values[3]
    result
  }, error = function(error) {
    if (is.na(label1)) stop(conditionMessage(error), call. = FALSE)
    result$status <- "not_estimable"
    result$message <- conditionMessage(error)
    result
  })
}

global_stats <- run_permanova(rownames(model_metadata)) %>%
  select(-group1, -group2) %>%
  mutate(FDR = p.adjust(p_value, method = "BH"))

pairs <- combn(levels(model_metadata$Group), 2, simplify = FALSE)
pairwise_stats <- bind_rows(lapply(pairs, function(pair) {
  samples <- rownames(model_metadata)[model_metadata$Group %in% pair]
  run_permanova(samples, pair[1], pair[2])
})) %>%
  mutate(FDR = p.adjust(p_value, method = "BH"))

pcoa_csv_path <- file.path(output_dir, paste0("beta_pcoa_", distance_method, ".csv"))
pcoa_plot_path <- file.path(output_dir, paste0("beta_pcoa_", distance_method, ".png"))
global_stats_path <- file.path(output_dir, paste0("beta_global_stats_", distance_method, ".csv"))
pairwise_stats_path <- file.path(output_dir, paste0("beta_pairwise_stats_", distance_method, ".csv"))

write.csv(pcoa_df, pcoa_csv_path, row.names = FALSE)
ggsave(pcoa_plot_path, pcoa_plot, width = 7, height = 6, dpi = 200)
write.csv(global_stats, global_stats_path, row.names = FALSE)
write.csv(pairwise_stats, pairwise_stats_path, row.names = FALSE)

cat(pcoa_csv_path, "\n", sep = "")
cat(pcoa_plot_path, "\n", sep = "")
cat(global_stats_path, "\n", sep = "")
cat(pairwise_stats_path, "\n", sep = "")
