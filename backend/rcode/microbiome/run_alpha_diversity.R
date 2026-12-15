library(ggplot2)
library(dplyr)
library(tidyr)
library(vegan)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) stop("Usage: Rscript run_alpha_diversity.R <workspace> <group_col> [covariate_col ...]")

workspace <- args[1]
group_col <- args[2]
covariates <- args[-c(1, 2)]
adjust_covariates <- length(covariates) > 0
if (group_col %in% covariates) stop("The group column cannot also be a covariate.")
if (anyDuplicated(covariates)) stop("Covariate columns must be unique.")
if ("SampleID" %in% c(group_col, covariates)) stop("SampleID cannot be a group or covariate.")

asv_dir <- file.path(workspace, "asv")
metadata_dir <- file.path(workspace, "metadata")
output_dir <- file.path(asv_dir, "alpha_diversity")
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

common_samples <- intersect(colnames(asv), metadata$SampleID)
asv <- asv[, common_samples, drop = FALSE]
metadata <- metadata[match(common_samples, metadata$SampleID), , drop = FALSE]
rownames(metadata) <- metadata$SampleID
for (column in c(group_col, covariates)) {
  if (is.character(metadata[[column]])) {
    metadata[[column]][trimws(metadata[[column]]) == ""] <- NA
  }
}

asv[is.na(asv)] <- 0
asv <- as.data.frame(lapply(asv, as.numeric), row.names = rownames(asv), check.names = FALSE)
count_mat <- t(asv)

alpha_df <- data.frame(
  SampleID = rownames(count_mat),
  Observed_ASV = vegan::specnumber(count_mat),
  Shannon = vegan::diversity(count_mat, index = "shannon"),
  Simpson = vegan::diversity(count_mat, index = "simpson"),
  Reads = rowSums(count_mat),
  Group = factor(metadata[rownames(count_mat), group_col, drop = TRUE])
)

alpha_long <- alpha_df %>%
  select(SampleID, Group, Observed_ASV, Shannon, Simpson) %>%
  pivot_longer(cols = c(Observed_ASV, Shannon, Simpson), names_to = "Metric", values_to = "Value")

alpha_plot <- ggplot(alpha_long, aes(x = Group, y = Value, fill = Group)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.7) +
  geom_jitter(width = 0.15, size = 2, alpha = 0.8) +
  facet_wrap(~ Metric, scales = "free_y") +
  labs(title = "Alpha diversity", x = group_col, y = NULL) +
  theme_bw(base_size = 13) +
  theme(legend.position = "none")

alpha_csv_path <- file.path(output_dir, "alpha_diversity.csv")
alpha_plot_path <- file.path(output_dir, "alpha_diversity.png")
global_stats_path <- file.path(output_dir, "alpha_diversity_global_stats.csv")
pairwise_stats_path <- file.path(output_dir, "alpha_diversity_pairwise_stats.csv")

alpha_metrics <- c("Observed_ASV", "Shannon", "Simpson")

make_test_df <- function(metric) {
  test_df <- alpha_df[, c(metric, "Group")]
  colnames(test_df) <- c("Value", "Group")
  test_df <- test_df[!is.na(test_df$Value) & !is.na(test_df$Group), , drop = FALSE]
  if (length(unique(test_df$Group)) < 2) stop("At least two groups are required for comparison.")
  test_df
}

run_global <- function(metric) {
  test_df <- make_test_df(metric)
  if (length(unique(test_df$Group)) == 2) {
    p_value <- wilcox.test(Value ~ Group, data = test_df)$p.value
    test_name <- "Wilcoxon rank-sum"
  } else {
    p_value <- kruskal.test(Value ~ Group, data = test_df)$p.value
    test_name <- "Kruskal-Wallis"
  }

  data.frame(Metric = metric, test = test_name, p_value = p_value)
}

run_pairwise <- function(metric) {
  test_df <- make_test_df(metric)
  pairs <- combn(sort(unique(as.character(test_df$Group))), 2, simplify = FALSE)
  bind_rows(lapply(pairs, function(pair) {
    pair_df <- test_df[test_df$Group %in% pair, , drop = FALSE]
    data.frame(
      Metric = metric,
      group1 = pair[1],
      group2 = pair[2],
      test = "Wilcoxon rank-sum",
      p_value = wilcox.test(Value ~ Group, data = pair_df)$p.value
    )
  }))
}

run_adjusted <- function(metric) {
  test_df <- alpha_df[, c(metric, "Group")]
  colnames(test_df) <- c("Value", "Group")
  # Internal names allow metadata columns with spaces or names like Value/Group.
  covariate_terms <- paste0("Covariate", seq_along(covariates))
  for (i in seq_along(covariates)) {
    value <- metadata[[covariates[i]]]
    test_df[[covariate_terms[i]]] <- if (is.numeric(value)) value else factor(value)
  }
  complete <- complete.cases(test_df)
  for (column in names(test_df)) {
    if (is.numeric(test_df[[column]])) complete <- complete & is.finite(test_df[[column]])
  }
  test_df <- droplevels(test_df[complete, , drop = FALSE])
  if (nlevels(test_df$Group) < 2) {
    stop(paste(metric, "requires at least two groups after excluding missing covariates."))
  }
  for (i in seq_along(covariates)) {
    if (length(unique(test_df[[covariate_terms[i]]])) < 2) {
      stop(paste("Covariate has fewer than two values after excluding missing data:", covariates[i]))
    }
  }

  full_model <- lm(reformulate(c("Group", covariate_terms), response = "Value"), data = test_df)
  if (full_model$rank < length(coef(full_model))) {
    stop(paste(metric, "model is singular: group and covariates are linearly dependent."))
  }
  if (df.residual(full_model) <= 0) {
    stop(paste(metric, "has insufficient samples for the selected covariates."))
  }
  # Compare nested models on the same complete cases to test Group after adjustment.
  reduced_model <- lm(reformulate(covariate_terms, response = "Value"), data = test_df)
  comparison <- anova(reduced_model, full_model)
  global <- data.frame(
    Metric = metric,
    test = "lm adjusted F-test",
    p_value = comparison$`Pr(>F)`[2],
    covariates = paste(covariates, collapse = ", "),
    n_samples = nrow(test_df),
    n_excluded = nrow(alpha_df) - nrow(test_df)
  )

  pairs <- combn(levels(test_df$Group), 2, simplify = FALSE)
  covariance <- vcov(full_model)
  pairwise <- bind_rows(lapply(pairs, function(pair) {
    newdata <- test_df[rep(1, 2), , drop = FALSE]
    newdata$Group <- factor(pair, levels = levels(test_df$Group))
    design <- model.matrix(delete.response(terms(full_model)), newdata,
                           contrasts.arg = full_model$contrasts, xlev = full_model$xlevels)
    # Additive-model contrasts cancel identical covariate values in both rows.
    contrast <- design[1, ] - design[2, ]
    estimate <- sum(contrast * coef(full_model))
    standard_error <- sqrt(drop(t(contrast) %*% covariance %*% contrast))
    p_value <- if (standard_error > 0) {
      2 * pt(abs(estimate / standard_error), df = df.residual(full_model), lower.tail = FALSE)
    } else {
      NA_real_
    }
    data.frame(
      Metric = metric,
      group1 = pair[1],
      group2 = pair[2],
      test = "lm adjusted t-test",
      p_value = p_value,
      estimate_group1_minus_group2 = estimate,
      standard_error = standard_error,
      covariates = paste(covariates, collapse = ", "),
      n_samples = nrow(test_df),
      n_excluded = nrow(alpha_df) - nrow(test_df)
    )
  }))
  list(global = global, pairwise = pairwise)
}

if (adjust_covariates) {
  adjusted_results <- lapply(alpha_metrics, run_adjusted)
  global_stats <- bind_rows(lapply(adjusted_results, function(result) result$global))
  pairwise_stats <- bind_rows(lapply(adjusted_results, function(result) result$pairwise))
} else {
  global_stats <- bind_rows(lapply(alpha_metrics, run_global))
  pairwise_stats <- bind_rows(lapply(alpha_metrics, run_pairwise))
}

global_stats <- global_stats %>%
  mutate(FDR = p.adjust(p_value, method = "BH"))

pairwise_stats <- pairwise_stats %>%
  group_by(Metric) %>%
  mutate(FDR = p.adjust(p_value, method = "BH")) %>%
  ungroup()

write.csv(alpha_df, alpha_csv_path, row.names = FALSE)
ggsave(alpha_plot_path, alpha_plot, width = 10, height = 6, dpi = 200)
write.csv(global_stats, global_stats_path, row.names = FALSE)
write.csv(pairwise_stats, pairwise_stats_path, row.names = FALSE)

cat(alpha_csv_path, "\n", sep = "")
cat(alpha_plot_path, "\n", sep = "")
cat(global_stats_path, "\n", sep = "")
cat(pairwise_stats_path, "\n", sep = "")
