# Run from the backend root: Rscript tests/test_multi_pathway_heatmap.R
source("rcode/run_multi_pathway_heatmap.R")
suppressPackageStartupMessages({
  library(clusterProfiler)
  library(SummarizedExperiment)
})

workspace <- tempfile("multi-heatmap-test-")
dir.create(workspace)
tryCatch({
  method_dir <- file.path(workspace, "csv-files/output/test_method")
  combo_dir <- file.path(method_dir, "deg/test_combo")
  dir.create(combo_dir, recursive = TRUE)
  expression <- matrix(c(1, 2, 4, 4, 2, 1, 2, 4, 1), nrow = 3, byrow = TRUE,
                       dimnames = list(c("ensA", "ensB", "ensC"), c("S1", "S2", "S3")))
  saveRDS(SummarizedExperiment(assays = list(expression)), file.path(method_dir, "rld_test_method.rds"))
  write.csv(data.frame(ENSEMBL = c("ensA", "ensB", "ensC"),
                       ENTREZID = c("1", "2", "3"), SYMBOL = c("A", "B", "C")),
            file.path(combo_dir, "filtered_gene_list.csv"), row.names = FALSE)

  for (database in c("GO", "Reactome")) {
    ontology <- if (database == "GO") "BP" else "Reactome"
    ids <- if (database == "GO") c("GO:1", "GO:2") else c("R-HSA-1", "R-HSA-2")
    suffix <- if (database == "GO") "GO_BP" else "Reactome"
    analysis <- file.path(combo_dir, ontology)
    dir.create(analysis)
    ego <- new("enrichResult", result = data.frame(
      ID = ids, Description = c("First pathway", "Second pathway"), geneID = c("1/2", "2/3")
    ))
    saveRDS(ego, file.path(analysis, paste0("test_method_test_combo_", suffix, "_enrichResult.rds")))
    result <- run_multi_pathway_heatmap(workspace, "test_method", "test_combo", ontology,
                                       database, rev(ids), "ENTREZID")
    stopifnot(
      nrow(result$matrix) == 4L,
      identical(result$rows$expression_id, c("ensB", "ensC", "ensA", "ensB")),
      identical(result$rows$pathway_id, rep(rev(ids), each = 2)),
      identical(unname(result$matrix[1, ]), unname(result$matrix[4, ])),
      !anyDuplicated(rownames(result$matrix)),
      file.info(file.path(result$output_dir, "multi_pathway_heatmap.svg"))$size > 0,
      nrow(read.csv(file.path(result$output_dir, "heatmap_rows.csv"))) == 4L
    )
  }
  cat("PASS: GO/Reactome rendering, shared genes repeated, selection order and CSV output\n")
}, finally = unlink(workspace, recursive = TRUE))
