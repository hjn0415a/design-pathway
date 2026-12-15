# RStudio test version of run_enrichment_compare.R.
# Edit the values below and run this single script.

args <- c(
  "/Users/jaekwan/designpathway/design-pathway/backend/rcode/test/enrichment_compare_sources.csv",
  "/Users/jaekwan/designpathway/design-pathway/backend/users/6b06a434-bd6e-11f1-9251-cedc7002a1c3/csv-files/enrichment_compare_test/GO",
  "org.Hs.eg.db", "0.05", "10", "10", "8", "GO"
)

#sources에서는 
#label: filtered_genes.csv의 경로가 저장이 되어 있다.



if (length(args) < 8) stop("Expected: sources.csv output_dir org_db p_cut categories width height database")
sources <- read.csv(args[1], stringsAsFactors = FALSE)
output_dir <- args[2]
org_db <- args[3]
p_cut <- as.numeric(args[4])
show_category <- as.integer(args[5])
plot_width <- as.numeric(args[6])
plot_height <- as.numeric(args[7])
database <- args[8]

suppressPackageStartupMessages({
  library(clusterProfiler)
  library(enrichplot)
  library(ggplot2)
  library(org_db, character.only = TRUE)
})
key_type <- if (org_db == "org.At.tair.db") "TAIR" else "ENTREZID"

#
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



#gene sets 검토했을 때 잘 들어왔음(검토 완료)
gene_sets <- setNames(lapply(sources$path, read_genes), sources$label)

gene_sets_df <- data.frame(
  label = rep(names(gene_sets), lengths(gene_sets)),
  gene = unlist(gene_sets, use.names = FALSE)
)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

write.csv(
  gene_sets_df,
  file.path(output_dir, "gene_sets2.csv"),
  row.names = FALSE
)




dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
write.csv(data.frame(label = sources$label, genes = lengths(gene_sets)), file.path(output_dir, "input_sets.csv"), row.names = FALSE)
write.csv(data.frame(org_db, database, pvalueCutoff = p_cut, showCategory = show_category), file.path(output_dir, "parameters.csv"), row.names = FALSE)

targets <- if (database == "Reactome") "Reactome" else c("BP", "CC", "MF")
for (target in targets) {
  if (database == "Reactome") {
    organism <- switch(org_db, org.Hs.eg.db = "human", org.Mm.eg.db = "mouse")
    if (is.null(organism)) stop("Reactome supports human and mouse.")
    result <- compareCluster(gene_sets, fun = ReactomePA::enrichPathway, organism = organism, pvalueCutoff = p_cut, pAdjustMethod = "BH", qvalueCutoff = 1, readable = TRUE)
  } else {
    result <- compareCluster(gene_sets, fun = "enrichGO", OrgDb = get(org_db), keyType = key_type, ont = target, pvalueCutoff = p_cut, pAdjustMethod = "BH", qvalueCutoff = 1, readable = TRUE)
  }
  prefix <- file.path(output_dir, paste0(target, "_compare"))
  table <- as.data.frame(result)
  write.csv(table, paste0(prefix, "_result.csv"), row.names = FALSE)
  saveRDS(result, paste0(prefix, "_compareClusterResult.rds"))
  if (!nrow(table)) next
  plot <- dotplot(result, x = "Cluster", color = "p.adjust", by = "geneRatio", showCategory = show_category, includeAll = TRUE) +
    ggtitle(paste(database, target, "Enrichment Comparison")) +
    scale_x_discrete(labels = function(x) gsub(" | ", "\n", x, fixed = TRUE))
  ggsave(paste0(prefix, "_dotplot.svg"), plot, width = plot_width, height = plot_height, device = "svg")
}
