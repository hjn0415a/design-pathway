args <- commandArgs(trailingOnly = TRUE)
out <- args[[1]]
suppressPackageStartupMessages({
  library(ggpicrust2)
  library(ggplot2)
  library(jsonlite)
})
if (!requireNamespace("MicrobiomeStat", quietly = TRUE)) stop("MicrobiomeStat is required for LinDA")
settings <- fromJSON(file.path(out, "settings.json"))
table <- read.csv(file.path(out, "pathways.csv"), check.names = FALSE, row.names = 1)
descriptions <- setNames(table$description, rownames(table))
table$description <- NULL
abundance <- as.matrix(table)
storage.mode(abundance) <- "double"
metadata <- read.csv(file.path(out, "metadata.csv"), check.names = FALSE, colClasses = "character")
metadata <- metadata[match(colnames(abundance), metadata$SampleID), , drop = FALSE]
stopifnot(identical(metadata$SampleID, colnames(abundance)))
metadata$Group <- factor(metadata$Group, levels = c(settings$reference, settings$comparison))
set.seed(207)
daa <- pathway_daa(abundance = abundance, metadata = metadata, group = "Group",
                   daa_method = "LinDA", reference = settings$reference,
                   p_adjust_method = "BH", include_abundance_stats = TRUE,
                   linda_winsor = FALSE, linda_adaptive = FALSE, linda_pseudocount = 0.5)
daa$description <- unname(descriptions[daa$feature])
missing <- is.na(daa$description) | !nzchar(daa$description)
daa$description[missing] <- daa$feature[missing]
daa <- daa[order(daa$p_adjust, na.last = TRUE), , drop = FALSE]
write.csv(daa, file.path(out, "differential_pathways.csv"), row.names = FALSE)
relative <- sweep(abundance, 2, colSums(abundance), "/") * 100
means <- sapply(levels(metadata$Group), function(g) rowMeans(relative[, metadata$Group == g, drop = FALSE]))
summary <- data.frame(pathway = rownames(abundance), description = unname(descriptions[rownames(abundance)]),
                      means, check.names = FALSE)
write.csv(summary, file.path(out, "group_mean_relative_abundance.csv"), row.names = FALSE)
significant <- head(unique(daa$feature[!is.na(daa$p_adjust) & daa$p_adjust < settings$fdr]), settings$top_n)
settings$tested_pathways <- nrow(daa)
settings$significant_pathways <- sum(!is.na(daa$p_adjust) & daa$p_adjust < settings$fdr)
settings$ggpicrust2_version <- as.character(packageVersion("ggpicrust2"))
settings$MicrobiomeStat_version <- as.character(packageVersion("MicrobiomeStat"))
settings$R_version <- R.version.string
write_json(settings, file.path(out, "settings.json"), auto_unbox = TRUE, pretty = TRUE)
save_plot <- function(plot, name, height) {
  ggsave(file.path(out, paste0(name, ".png")), plot, width = 13, height = height, dpi = 160, bg = "white")
  ggsave(file.path(out, paste0(name, ".pdf")), plot, width = 13, height = height, bg = "white")
}
if (length(significant)) {
  group_labels <- setNames(as.character(metadata$Group), metadata$SampleID)
  errorbar <- pathway_errorbar(abundance = abundance, daa_results_df = daa,
                               Group = group_labels, select = significant,
                               p_values_threshold = settings$fdr, order = "p_values",
                               x_lab = "description", max_features = settings$top_n)
  if (is.null(errorbar)) stop("ggpicrust2 did not produce the pathway comparison plot")
  save_plot(errorbar, "pathway_comparison", max(4, 0.35 * length(significant) + 2))
  if (length(significant) >= 2) {
    heatmap <- pathway_heatmap(abundance = relative[significant, , drop = FALSE],
                               metadata = metadata, group = "Group")
    save_plot(heatmap, "pathway_heatmap", max(4, 0.3 * length(significant) + 2))
  }
}
