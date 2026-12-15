#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(clusterProfiler)
  library(readr)
  

})
set.seed(123) # for reproducibility
args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 6) {
  stop("Usage: Rscript run_gsego.R")
}

workspace     <- args[[1]]
method        <- args[[2]]
orgdb    <- args[[3]]
min_gs_size   <- as.numeric(args[[4]])
max_gs_size   <- as.numeric(args[[5]])
pvalue_cutoff <- as.numeric(args[[6]])

library(orgdb, character.only = TRUE)
# ---------------------------------------------------------
# 0) Output dir 준비
# ---------------------------------------------------------

out_dir <- file.path(workspace, "csv-files", "output", method, "gsego")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# 디버그용 출력
cat("Output directory is:", out_dir, "\n")
message("Output directory (message): ", out_dir)

# ---------------------------------------------------------
# 1) OrgDb 로딩 (정답)
# ---------------------------------------------------------
tryCatch({
  OrgDb <- eval(parse(text = orgdb))
}, error = function(e) {
  stop(paste("Failed to load OrgDb:", orgdb, "-", e$message))
})

# ---------------------------------------------------------
# 2) CSV 로드
# ---------------------------------------------------------

file_path <- file.path(workspace, "csv-files", "output", method, sprintf("merged_results_%s.csv", method))
df <- read.csv(file_path, check.names = FALSE, stringsAsFactors = FALSE)



id_map_table <- c(
  "org.At.tair.db" = "TAIR",
  "org.Hs.eg.db"   = "ENTREZID",
  "org.Mm.eg.db"   = "ENTREZID",
  "org.Ss.eg.db"   = "ENTREZID",
  "org.Gg.eg.db"   = "ENTREZID",
  "org.Rn.eg.db"   = "ENTREZID",
  "org.Dr.eg.db"   = "ENTREZID",
  "org.Ce.eg.db"   = "WORMBASE"
)
target_id_type <- id_map_table[orgdb]

#   if (!target_id_type %in% names(df) || all(is.na(df[[target_id_type]]))) {
#     cat(sprintf("⚠️ '%s' column not found or is empty in %s. Trying to convert from the first column.\n", target_id_type, file_path))
  
#   sym_col <- names(df)[1]

#   # 컬럼 이름에 따라 fromType 결정
#   from_type <- "ENSEMBL" # 기본값
#   if (tolower(sym_col) == "ensembl") {
#     from_type <- "ENSEMBL"
#   } else if (tolower(sym_col) == "symbol") {
#     from_type <- "SYMBOL"
#   }

#   cat(sprintf("   → Using column '%s' with fromType '%s' for EntrezID conversion.\n", sym_col, from_type))

#   conv <- tryCatch(
#     bitr(df[[sym_col]], fromType = from_type, toType = target_id_type, OrgDb = OrgDb),
#     error = function(e) {
#       cat(sprintf("   ❌ Error during ID conversion: %s\n", e$message))
#       return(NULL)
#     }
#   )

#   if (is.null(conv) || nrow(conv) == 0) {
#     stop(sprintf("   ⚠️ Could not convert any symbols to Entrez IDs from column '%s'.\n", sym_col))
#   }

#   # 변환된 ID를 원래 데이터프레임에 병합
#   names(conv) <- c(sym_col, target_id_type)
#   df <- merge(df, conv, by = sym_col, all.x = TRUE)
  
#   cat(sprintf("   ✓ Successfully converted %d symbols to %s IDs.\n", nrow(conv), target_id_type))
# }

# write.csv(df, file.path(workspace, "csv-files", "output", method,"gsego",sprintf("%s_df_%s.csv", method, target_id_type)), row.names = FALSE)

# GSEA용 벡터: stat 사용
geneList <- df$stat
names(geneList) <- df[[target_id_type]]

geneList <- geneList[!is.na(names(geneList)) & !is.na(geneList)]
geneList_max <- tapply(geneList, names(geneList), function(x) x[which.max(abs(x))])
geneList_max <- setNames(as.numeric(geneList_max), names(geneList_max))
geneList_max <- sort(geneList_max, decreasing = TRUE)

# GO BP GSEA 수행

onts <- c("BP", "CC", "MF")
for (ont in onts) {
  # keyType 설정: Arabidopsis의 경우 TAIR, 그 외는 ENTREZID

  
  gsea_go <- gseGO(
    geneList     = geneList_max,
    OrgDb        = OrgDb,
    ont          = ont,
    keyType      = target_id_type,
    minGSSize    = min_gs_size,
    maxGSSize    = max_gs_size,
    pvalueCutoff = pvalue_cutoff,
    verbose      = TRUE
  )
  
  # 결과가 있을 때만 저장
  if (!is.null(gsea_go) && nrow(gsea_go@result) > 0) {
    saveRDS(gsea_go, file = file.path(out_dir, paste0(method,"_gse_", ont, ".rds")))
    write.csv(as.data.frame(gsea_go), 
              file = file.path(out_dir, paste0(method,"_gse_", ont, ".csv")), 
              row.names = FALSE)
  }
}