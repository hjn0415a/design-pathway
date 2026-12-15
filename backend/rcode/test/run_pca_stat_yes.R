library(ggplot2)
library(ggrepel)
workspace    <- "C:\\Users\\qlcsk\\Desktop\\Designpathway\\design-pathway/backend\\users\\925e03ac-120f-11f1-878a-0242ac120002"
method       <- "wald_control_case"  # "wald" 또는 "LRT"
width        <- 10
height       <- 20
top_n_genes  <- 5000


csvdir<- file.path(workspace,"csv-files/output",method)
outputdir<-file.path(workspace,"csv-files/output",method,"pca")


if (file.exists(file.path(csvdir, paste0("rld_", method, ".rds")))) {
rld <- readRDS(file.path(outputdir, paste0("rld_", method, ".rds")))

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



########################내가파일 직접 검증##########


csvdir<- file.path(workspace,"csv-files/output",method)
rld <- readRDS(file.path(outputdir, paste0("rld_", method, ".rds")))





















# PCA plot 생성 (샘플 이름 라벨링 포함)
a <- ggplot(pcaData, aes(x = PC1, y = PC2, color = condition, label = name)) +
  geom_point(size = 3) +
  geom_text_repel() +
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
