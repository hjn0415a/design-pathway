args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 6) {
  stop("Usage: Rscript run_Ppatens_GSEA.R <workspace> <method> <orgdb> <min_gs_size> <max_gs_size> <pvalue_cutoff>")
}

workspace     <- args[[1]]
method        <- args[[2]]
orgdb         <- args[[3]]
min_gs_size   <- as.numeric(args[[4]])
max_gs_size   <- as.numeric(args[[5]])
pvalue_cutoff <- as.numeric(args[[6]])

set.seed(123) # for reproducibility


out_dir <- file.path(workspace, "csv-files", "output", method, "gsego")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# 디버그용 출력
cat("Output directory is:", out_dir, "\n")
message("Output directory (message): ", out_dir)




suppressPackageStartupMessages({
  library(clusterProfiler)
  library(dplyr)
})





# ---------------------------------------------------------
# 2) CSV 로드
# ---------------------------------------------------------

file_path <- file.path(workspace, "csv-files", "output", method, sprintf("merged_results_%s.csv", method))
df <- read.csv(file_path, check.names = FALSE, stringsAsFactors = FALSE)






geneList <- df$stat
id_column <- if (orgdb == "Paralichthys_olivaceus") "ENTREZID" else "GENE"
if (!id_column %in% names(df)) stop("Required gene ID column is missing: ", id_column)
names(geneList) <- df[[id_column]]

geneList <- geneList[!is.na(names(geneList)) & !is.na(geneList)]
geneList_max <- tapply(geneList, names(geneList), function(x) x[which.max(abs(x))])
geneList_max <- setNames(as.numeric(geneList_max), names(geneList_max))
geneList_max <- sort(geneList_max, decreasing = TRUE)

# GO BP GSEA 수행
if (!orgdb %in% c("Ppatens", "Ccamphora", "Sthermophilus_ASCC1275", "Paralichthys_olivaceus")) stop("Unsupported GO species: ", orgdb)
script_path <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])
database_dir <- file.path(dirname(normalizePath(script_path)), "..", "database")
rds_path <- file.path(database_dir, paste0(orgdb, ".rds"))
my_full_data <- readRDS(rds_path)
onts <- c("BP", "CC", "MF")
for (ont in onts) {
  # keyType 설정: Arabidopsis의 경우 TAIR, 그 외는 ENTREZID
  
  
  bp_t2g <- my_full_data %>% dplyr::filter(ontology == ont) %>% dplyr::select(go_id, gene_id)
  bp_t2n <- my_full_data %>% dplyr::filter(ontology == ont) %>% dplyr::select(go_id, name) %>% dplyr::distinct()
  
  gsea_res <- tryCatch(
    suppressMessages(
      GSEA(geneList     = geneList_max, 
           TERM2GENE    = bp_t2g, 
           TERM2NAME    = bp_t2n, 
           pvalueCutoff = pvalue_cutoff, 
           minGSSize    = min_gs_size, 
           maxGSSize    = max_gs_size,
           pAdjustMethod = "BH",
           verbose      = FALSE)
    ),
    error = function(e) {
      cat(sprintf("    ❌ Error in GSEA %s: %s\n", ont, e$message))
      return(NULL)
    }
  )
  
  # 결과가 있을 때만 저장
  if (!is.null(gsea_res) && nrow(gsea_res@result) > 0) {
    saveRDS(gsea_res, file = file.path(out_dir, paste0(method,"_gse_", ont, ".rds")))
    write.csv(as.data.frame(gsea_res), 
              file = file.path(out_dir, paste0(method,"_gse_", ont, ".csv")), 
              row.names = FALSE)
  }
}
