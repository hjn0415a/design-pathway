#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
csv_path <- args[1]
width <- as.numeric(args[2])
height <- as.numeric(args[3])
top_n_genes <- as.numeric(args[4])
output_path <- args[5]

library(pheatmap)
library(readr)
library(svglite)

data <- read_csv(csv_path)
print(head(data))
# --- 2. 유전자 이름 추출 ---
gene_names <- data[[1]]

# --- 3. 샘플 데이터 추출 (4번째 열부터) ---
mat <- as.matrix(sapply(data[2:nrow(data), 4:ncol(data)], as.numeric))
rownames(mat) <- gene_names[-1]  # 첫 두 행은 헤더+그룹

# --- 4. 그룹 정보 추출 (두 번째 행) ---
group_info <- as.character(data[1, 4:ncol(data)])
annotation_col <- data.frame(
  Group = factor(group_info),
  row.names = colnames(mat)
)
print(head(gene_names))
print(head(mat))
print(head(annotation_col))

svglite(output_path, width = width, height = height)
pheatmap(
  mat[order(data$pvalue)[1:top_n_genes], , drop = FALSE],
  scale = "row",
  clustering_distance_rows = "euclidean",
  clustering_distance_cols = "euclidean",
  clustering_method = "complete",
  show_rownames = TRUE,
  show_colnames = TRUE,
  annotation_col = annotation_col,
  color = colorRampPalette(c("#6699e0", "white", "#e06666"))(100)
)
dev.off()