
  library(clusterProfiler)
  library(readr)


workspace     <- "C:\\Users\\qlcsk\\Desktop\\Designpathway\\design-pathway/backend\\users\\f07db4aa-ed2a-11f0-ba48-0242ac120002"
method        <- "arabidopsis"
orgdb_name    <- "org.At.tair.db"
min_gs_size   <- 10
max_gs_size   <- 500
pvalue_cutoff <- 0.5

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
  library(orgdb_name, character.only = TRUE)
  OrgDb <- eval(parse(text = orgdb_name))
}, error = function(e) {
  stop(paste("Failed to load OrgDb:", orgdb_name, "-", e$message))
})

# ---------------------------------------------------------
# 2) CSV 로드
# ---------------------------------------------------------

file_path <- file.path(workspace, "csv-files", "output", method, sprintf("merged_results_%s.csv", method))
df <- read.csv(file_path, check.names = FALSE, stringsAsFactors = FALSE)

if (!"Entrez.ID" %in% names(df) || all(is.na(df$Entrez.ID))) {
  cat(sprintf("⚠️ 'Entrez.ID' column not found or is empty in %s. Trying to convert from the first column.\n", file_path))

  sym_col <- names(df)[1]

  # 컬럼 이름에 따라 fromType 결정
  from_type <- "SYMBOL" # 기본값
  if (tolower(sym_col) == "gene_id") {
    from_type <- "ENSEMBL"
  } else if (tolower(sym_col) == "gene_name") {
    from_type <- "SYMBOL"
  }

  cat(sprintf("   → Using column '%s' with fromType '%s' for EntrezID conversion.\n", sym_col, from_type))

  conv <- tryCatch(
    bitr(df[[sym_col]], fromType = from_type, toType = "ENTREZID", OrgDb = OrgDb),
    error = function(e) {
      cat(sprintf("   ❌ Error during ID conversion: %s\n", e$message))
      return(NULL)
    }
  )

  if (is.null(conv) || nrow(conv) == 0) {
    stop(sprintf("   ⚠️ Could not convert any symbols to Entrez IDs from column '%s'.\n", sym_col))
  }

  # 변환된 ID를 원래 데이터프레임에 병합
  names(conv) <- c(sym_col, "Entrez.ID")
  df <- merge(df, conv, by = sym_col, all.x = TRUE)
  
  cat(sprintf("   ✓ Successfully converted %d symbols to Entrez IDs.\n", nrow(conv)))
}

write.csv(df, file.path(workspace, "csv-files", "output", method,"gsego","df_entrezid.csv"), row.names = FALSE)

# GSEA용 벡터: stat 사용
geneList <- df$stat
names(geneList) <- df$Entrez.ID

geneList <- geneList[!is.na(names(geneList)) & !is.na(geneList)]
geneList_max <- tapply(geneList, names(geneList), function(x) x[which.max(abs(x))])
geneList_max <- setNames(as.numeric(geneList_max), names(geneList_max))
geneList_max <- sort(geneList_max, decreasing = TRUE)

# GO BP GSEA 수행

onts <- c("BP", "CC", "MF")
for (ont in onts) {
  # keyType 설정: Arabidopsis의 경우 TAIR, 그 외는 ENTREZID
  key_type <- if (orgdb_name == "org.At.tair.db") "TAIR" else "ENTREZID"
  
  gsea_go <- gseGO(
    geneList     = geneList_max,
    OrgDb        = orgdb_name,
    ont          = ont,
    keyType      = key_type,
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