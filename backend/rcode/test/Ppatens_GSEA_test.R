workspace     <- "C:\\Users\\qlcsk\\Desktop\\Designpathway\\design-pathway/backend\\users\\b824f228-3ee0-11f1-980e-0242ac120002"
method        <- "wald_ppsag_Con"
orgdb    <- "ppatens"
min_gs_size   <- 10
max_gs_size   <- 1000
pvalue_cutoff <- 0.9

set.seed(123) # for reproducibility


out_dir <- file.path(workspace, "csv-files", "output", method, "gsego")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# 디버그용 출력
cat("Output directory is:", out_dir, "\n")
message("Output directory (message): ", out_dir)




library(clusterProfiler)





# ---------------------------------------------------------
# 2) CSV 로드
# ---------------------------------------------------------

file_path <- file.path(workspace, "csv-files", "output", method, sprintf("merged_results_%s.csv", method))
df <- read.csv(file_path, check.names = FALSE, stringsAsFactors = FALSE)






geneList <- df$stat
names(geneList) <- df$GENE

geneList <- geneList[!is.na(names(geneList)) & !is.na(geneList)]
geneList_max <- tapply(geneList, names(geneList), function(x) x[which.max(abs(x))])
geneList_max <- setNames(as.numeric(geneList_max), names(geneList_max))
geneList_max <- sort(geneList_max, decreasing = TRUE)

# GO BP GSEA 수행
rds_path <- "./database/Ppatens.rds"
my_full_data <- readRDS(rds_path)
onts <- c("BP", "CC", "MF")
for (ont in onts) {
  # keyType 설정: Arabidopsis의 경우 TAIR, 그 외는 ENTREZID
  
  
  bp_t2g <- my_full_data %>% filter(ontology == ont) %>% dplyr::select(go_id, gene_id)
  bp_t2n <- my_full_data %>% filter(ontology == ont) %>% dplyr::select(go_id, name)
  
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
