args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 5) {
  stop("Usage: Rscript run_heatmap.R <workspace> <method> <width> <height> <top_n_genes>")
}

workspace <- "C:\\Users\\qlcsk\\Desktop\\Designpathway\\design-pathway/backend\\users\\e85f1dec-031c-11f1-863c-0242ac120002"
method <- "wald_case_control"
width <- 10
height <- 10
top_n_genes <- 30


library(pheatmap)
library(DESeq2 )
outputdir <- file.path(workspace,"csv-files/output",method,"heatmap")
csvdir<- file.path(workspace,"csv-files/output",method)
merged_results <- read.csv(file.path(csvdir, paste0("merged_results_", method, ".csv")))
res <- readRDS(file.path(csvdir, paste0("res_", method, ".rds")))
rld <- readRDS(file.path(csvdir, paste0("rld_", method, ".rds")))

# ... (상단 데이터 로드 부분은 동일) ...

res_df <- as.data.frame(res)
# padj 기준 상위 유전자 추출
top_indices <- order(res_df$padj)[1:top_n_genes]
top_ids <- rownames(res_df)[top_indices]

# merged_results에서 해당 ID들에 대응하는 SYMBOL 추출
# merged_results의 행 순서가 res와 다를 수 있으므로 match 함수 사용이 안전합니다.
top_symbols <- merged_results$SYMBOL[match(top_ids, merged_results$ENSEMBL)] 
# 만약 merged_results의 첫 번째 열이 gene_id라면: merged_results[top_indices, "SYMBOL"]
annotation_col <- data.frame(
  Condition = colData(rld)$condition,
  row.names = colnames(rld)
)
# 만약 SYMBOL이 비어있거나(NA) 없는 경우를 대비해 ID를 백업으로 사용
top_labels <- ifelse(is.na(top_symbols) | top_symbols == "", top_ids, top_symbols)
outfile <- file.path(outputdir, paste0("heatmap_", method, "_top", top_n_genes, ".svg")) 
# 저장 부분
svg(outfile, width = width, height = height)
pheatmap(assay(rld)[top_ids, ], 
         scale = "row",
         show_rownames = TRUE,
         labels_row = top_labels,  # 이 부분이 핵심입니다!
         annotation_col = annotation_col,
         fontsize_row = 6,
         color = colorRampPalette(c("#6699e0", "white", "#e06666"))(100),
         main = paste0("Top ", top_n_genes, " genes by padj"))
dev.off()
