# 라이브러리 로드
library(DESeq2)
library(ggplot2)
library(ggrepel)

# 커맨드라인 인자 받기
args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 9) {
  stop(paste0(
    "Usage: Rscript run_pca.R \\\n",
    "<workspace> <method> <width> <height> <top_n_genes> \\\n",
    "<point_shape> <point_size> <label_size> <show_sample_label> #<show_ellipse>"
  ))
}

workspace <- args[[1]]
method <- args[[2]]
width <- as.numeric(args[[3]])
height <- as.numeric(args[[4]])
top_n_genes <- as.integer(args[[5]])

# 고급 디자인 설정
point_shape <- as.integer(args[[6]])        # (점 모양: 16 = 원, 17 = 삼각형, 15 = 사각형, 18 = 다이아몬드, # 21 = 테두리 있는 원)
point_size <- as.integer(args[[7]])          # 점 크기
label_size <- as.integer(args[[8]])          # sample 이름 크기
show_sample_label <- as.logical(args[[9]])  # sample 이름 표시 여부
# show_ellipse <- as.logical(args[[10]])  # 그룹별 타원 표시 여부

csvdir <- file.path(workspace,"csv-files/output",method)
outputdir <-file.path(workspace,"csv-files/output",method,"pca")

if (file.exists(file.path(csvdir, paste0("rld_", method, ".rds")))) {
rld <- readRDS(file.path(csvdir, paste0("rld_", method, ".rds")))

# PCA 데이터 생성
pcaData <- plotPCA(rld, intgroup = "condition", ntop = top_n_genes, returnData = TRUE)
percentVar <- round(100 * attr(pcaData, "percentVar"))
}else{
  
  merged_results <- read.csv(file.path(csvdir, paste0("merged_results_", method, ".csv")))
  group_row <- unlist(merged_results[1, ])
  valid_col_indices <- which(!is.na(group_row) & group_row != "")
  data_body<-merged_results[-1,]
  
  plot_matrix <-data_body[,valid_col_indices]
  plot_matrix <- apply(plot_matrix, 2, function(x) as.numeric(as.character(x)))
  rv<-apply(plot_matrix,1,var)
  ntop <-min(top_n_genes,length(rv))
  select <-order(rv, decreasing=TRUE)[1:ntop]
  plot_matrix[select,]
  pca_res <-prcomp(t(plot_matrix[select,]),scale. =TRUE)
  pcaData <-as.data.frame(pca_res$x)
  pcaData$name <-rownames(pcaData)
  pcaData$condition <- group_row[valid_col_indices]
  percentVar <- round(100 * (pca_res$sdev^2 / sum(pca_res$sdev^2)), 1)
  
}

#ds
# 사용자가 선택한 색상
# 선택하지 않으려면 c()로 비워둠
# user_colors <- c()

# 예시: 사용자가 색상을 선택한 경우
# user_colors <- c("#00FFFF", "#FFFF00")
# user_colors <- c("#2166AC", "#B2182B", "#4DAF4A")

# 기본 색상
# default_colors <- c(
#   "#2166AC",
#   "#B2182B",
#   "#4DAF4A",
#   "#984EA3",
#   "#FF7F00",
#   "#A65628",
#   "#F781BF",
#   "#999999"
# )

# 실제 condition 그룹 확인
condition_levels <- unique(as.character(pcaData$condition))

# 사용자가 색상을 선택했으면 user_colors 사용, 아니면 default_colors 사용
# plot_colors <- if (length(user_colors) > 0) {
#   user_colors
# } else {
#   default_colors
# }

# 그룹 개수에 맞춰 색상 자동 생성
# condition_colors <- setNames(
#   colorRampPalette(plot_colors)(length(condition_levels)),
#   condition_levels
# )

# PCA plot 생성 (샘플 이름 라벨링 포함)
a <- ggplot(pcaData, aes(x = PC1, y = PC2, color = condition, label = name)) +
  geom_point(size = point_size,shape = point_shape) + #ds
  # {if (show_ellipse) stat_ellipse(aes(group = condition), linetype = "dashed")} +
  {if (show_sample_label) geom_text_repel(size = label_size,max.overlaps = Inf,
      box.padding = 0.8,
      point.padding = 0.5,
      force = 3,
      min.segment.length = 0
    )
  } +
  # scale_color_manual(values = condition_colors) +
  xlab(paste0("PC1: ", percentVar[1], "% variance")) +
  ylab(paste0("PC2: ", percentVar[2], "% variance")) +
  coord_fixed()

# 파일 경로 지정 (method와 top_n_genes 반영)
outfile <- file.path(
  outputdir,
  paste0("pca_", method, "_top", top_n_genes, ".svg")
)

# 저장
ggsave(filename = outfile,
       plot = a,
       width = width,
       height = height,
       units = "in")
