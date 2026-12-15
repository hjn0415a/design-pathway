#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 8) {
  stop(paste0(
    "Usage: Rscript run_ridgeplot.R \\\n",
    "<workspace> <method> <width> <height> <label_form> <color_low> <color_high> <fill_by>"
  ))
}

workspace <- args[[1]]
method <- args[[2]]
width <- as.numeric(args[[3]])
height <- as.numeric(args[[4]])

# 고급 디자인 설정
label_format <- as.integer(args[[5]])           # term 이름 줄바꿈 길이
color_low <- args[[6]]         # 낮은 값 색상
color_high <- args[[7]]        # 높은 값 
fill_by <- args[[8]]        # "pvalue", "p.adjust", "qvalue"

library(clusterProfiler)
library(enrichplot)
library(ggplot2)

ont_files <- c(
  BP = paste0(method, "_gse_BP.rds"),
  CC = paste0(method, "_gse_CC.rds"),
  MF = paste0(method, "_gse_MF.rds")
)
input_dir <- file.path(workspace, "csv-files", "output", method, "gsego")
output_dir <- file.path(input_dir,"ridgeplot")

for (ont in names(ont_files)) {
  
  # RDS 경로 지정
  rds_path <- file.path(input_dir, ont_files[[ont]])
  
  # GSEA 결과 불러오기
  gsea_res <- readRDS(rds_path)
  
  # 플롯 생성
  p <- ridgeplot(gsea_res, showCategory = 10, fill = fill_by, label_format = label_format) +
    scale_fill_gradient(
      low = color_low,
      high = color_high,
      name = fill_by
    ) +
    ggtitle(paste0("Ridgeplot - ", ont)) +
    theme_minimal()
  
  # SVG 저장 경로
  svg_path <- file.path(output_dir, paste0("ridgeplot_", ont, ".svg"))
  
  # SVG 저장
  ggsave(svg_path, plot = p, device = "svg", width = width, height = height)
  message("Saved: ", svg_path)
}