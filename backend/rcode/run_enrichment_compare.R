args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 8) stop("Expected: sources.csv output_dir org_db p_cut categories width height database [readable]")
sources <- read.csv(args[1], stringsAsFactors = FALSE)
output_dir <- args[2]
org_db <- args[3]
p_cut <- as.numeric(args[4])
show_category <- as.integer(args[5])
plot_width <- as.numeric(args[6])
plot_height <- as.numeric(args[7])
database <- args[8]
readable <- if (length(args) >= 9) args[9] == "true" else TRUE

suppressPackageStartupMessages({
  library(clusterProfiler)
  library(enrichplot)
  library(ggplot2)
  library(org_db, character.only = TRUE)
})
key_type <- if (org_db == "org.At.tair.db") "TAIR" else "ENTREZID"

read_genes <- function(path) {
  data <- read.csv(path, colClasses = "character", check.names = FALSE)
  names(data) <- trimws(names(data))
  if (!key_type %in% names(data)) {
    stop("Required ID column '", key_type, "' is missing in: ", path)
  }
  ids <- unique(data[[key_type]][!is.na(data[[key_type]]) & nzchar(data[[key_type]])])
  if (!length(ids)) stop("No valid ", key_type, " IDs in: ", path)
  ids
}

gene_sets <- setNames(lapply(sources$path, read_genes), sources$label)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
write.csv(data.frame(label = sources$label, genes = lengths(gene_sets)),
          file.path(output_dir, "input_sets.csv"), row.names = FALSE)
write.csv(data.frame(org_db, database, keyType = key_type, pvalueCutoff = p_cut,
                     showCategory = show_category, readable = readable),
          file.path(output_dir, "parameters.csv"), row.names = FALSE)

targets <- if (database == "Reactome") "Reactome" else c("BP", "CC", "MF")
for (target in targets) {
  if (database == "Reactome") {
    organism <- switch(org_db, org.Hs.eg.db = "human", org.Mm.eg.db = "mouse")
    if (is.null(organism)) stop("Reactome supports human and mouse.")
    result <- compareCluster(gene_sets, fun = ReactomePA::enrichPathway,
                             organism = organism, pvalueCutoff = p_cut,
                             pAdjustMethod = "BH", qvalueCutoff = 1, readable = readable)
  } else {
    result <- compareCluster(gene_sets, fun = "enrichGO", OrgDb = get(org_db),
                             keyType = key_type, ont = target, pvalueCutoff = p_cut,
                             pAdjustMethod = "BH", qvalueCutoff = 1, readable = readable)
  }
  prefix <- file.path(output_dir, paste0(target, "_compare"))
  table <- as.data.frame(result)
  write.csv(table, paste0(prefix, "_result.csv"), row.names = FALSE)
  saveRDS(result, paste0(prefix, "_compareClusterResult.rds"))
  if (!nrow(table)) next
  plot <- dotplot(result, x = "Cluster", color = "p.adjust", by = "geneRatio",
                  showCategory = show_category, includeAll = TRUE) +
    ggtitle(paste(database, target, "Enrichment Comparison")) +
    scale_x_discrete(labels = function(x) gsub(" | ", "\n", x, fixed = TRUE))
  ggsave(paste0(prefix, "_dotplot.svg"), plot, width = plot_width,
         height = plot_height, device = "svg")
}
