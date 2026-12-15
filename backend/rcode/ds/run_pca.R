library(DESeq2)
library(ggplot2)
library(ggrepel)

workspace <- "C:/Users/dspark/design-pathway/backend/users/cc5a163e-4f38-11f1-ad64-0242ac120003"
method <- "wald_case_control"
width        <- 8
height       <- 5
top_n_genes  <- 5000

# ds plot option
point_shape <- 16
point_size <- 3
label_size <- 3
show_sample_label <- TRUE
show_ellipse <- TRUE

# ds color option
color_1  <- "#2166AC"
color_2  <- "#B2182B"
color_3  <- "#4DAF4A"
color_4  <- "#984EA3"
color_5  <- "#FF7F00"
color_6  <- "#A65628"
color_7  <- "#F781BF"
color_8  <- "#999999"
color_9  <- "#00A6D6"
color_10 <- "#FFD92F"

csvdir <- file.path(workspace, "csv-files/output", method)
outputdir <- file.path(workspace, "csv-files/output", method, "pca")

dir.create(outputdir, recursive = TRUE, showWarnings = FALSE)

if (file.exists(file.path(csvdir, paste0("rld_", method, ".rds")))) {
  
  rld <- readRDS(file.path(csvdir, paste0("rld_", method, ".rds")))
  
  # PCA 데이터 생성
  pcaData <- plotPCA(rld,intgroup = "condition", ntop = top_n_genes,returnData = TRUE)
  
  percentVar <- round(100 * attr(pcaData, "percentVar"))
  
} else {
  
  merged_results <- read.csv(file.path(csvdir, paste0("merged_results_", method, ".csv")))
  group_row <- unlist(merged_results[1, ])
  valid_col_indices <- which(!is.na(group_row) & group_row != "")
  data_body <- merged_results[-1, ]
  
  plot_matrix <- data_body[, valid_col_indices]
  plot_matrix <- apply(plot_matrix, 2, function(x) as.numeric(as.character(x)))
  
  rv <- apply(plot_matrix, 1, var)
  ntop <- min(top_n_genes, length(rv))
  select <- order(rv, decreasing = TRUE)[1:ntop]
  
  pca_res <- prcomp(t(plot_matrix[select, ]), scale. = TRUE)
  
  pcaData <- as.data.frame(pca_res$x)
  pcaData$name <- rownames(pcaData)
  pcaData$condition <- group_row[valid_col_indices]
  
  percentVar <- round(100 * (pca_res$sdev^2 / sum(pca_res$sdev^2)), 1)
}

# ds group color mapping
condition_levels <- unique(as.character(pcaData$condition))

base_colors <- c(
  color_1, color_2, color_3, color_4, color_5,
  color_6, color_7, color_8, color_9, color_10
)

condition_colors <- setNames(
  colorRampPalette(base_colors)(length(condition_levels)),
  condition_levels
)

# PCA plot 생성
a <- ggplot(
  pcaData,
  aes(x = PC1, y = PC2, color = condition, label = name)) +
  geom_point(size = point_size,shape = point_shape) +
  {if (show_ellipse) {
      stat_ellipse(
        aes(group = condition),
        linetype = "dashed"
      )
    }
  } +
  {
    if (show_sample_label) {
      geom_text_repel(size = label_size,max.overlaps = Inf,box.padding = 0.8,point.padding = 0.5,
        force = 3,
        min.segment.length = 0
      )
    }
  } +
  scale_color_manual(values = condition_colors) +
  xlab(paste0("PC1: ", percentVar[1], "% variance")) +
  ylab(paste0("PC2: ", percentVar[2], "% variance")) +
  coord_fixed()

# 파일 경로 지정
outfile <- file.path(
  outputdir,
  paste0("pca_", method, "_top", top_n_genes, ".svg")
)

# 저장
ggsave(
  filename = outfile,
  plot = a,
  width = width,
  height = height,
  units = "in"
)