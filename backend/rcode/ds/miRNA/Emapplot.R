workspace <- "C:/Users/dspark/design-pathway/backend/users/e2d5b0f0-691c-11f1-b52e-0242ac120003"
method <- "wald_case_control"

# =========================
# miRNA target enrichment 선택 옵션
# =========================

filter_mode <- "TopN" # "Statistical" 또는 "TopN"


combo_select <- "Top200_padj"
# Statistical 예시: "FC1.5_p0.05", "FC1.5_p0.01", "FC2_p0.05", "FC2_p0.01"
# TopN 예시: "Top50_padj", "Top100_padj", "Top200_padj"

search_strategy <- "validated_first_missing_predicted"
# "validated_only"
# "predicted_only"
# "validated_predicted"
# "validated_first_missing_predicted"

show_n <- 5
org_db <- org.Hs.eg.db

width <- 8
height <- 6

# 고급 디자인 옵션
layout_type <- "kk"
# "kk", "fr", "nicely", "circle"

node_color_by <- "p.adjust"
# "p.adjust", "pvalue", "qvalue"

node_color_low <- "#2C7FB8"
node_color_high <- "#D95F5F"

size_category <- 1.0
color_edge <- "#BEBEBE"
size_edge <- 1.0

node_label_size <- 4
label_format <- 25
min_edge <- 0.2

suppressPackageStartupMessages({
  library(clusterProfiler)
  library(enrichplot)
  library(ggplot2)
  library(svglite)
})

find_ego_rds <- function(combo_dir, ont, file_prefix) {
  direct <- file.path(
    combo_dir,
    ont,
    paste0(file_prefix, "_enrichResult.rds")
  )
  
  if (file.exists(direct)) return(direct)
  
  return(NA)
}

# =========================
# Path
# =========================

result_root <- file.path(
  workspace,
  "csv-files",
  "output",
  method,
  "miRNA_deg",
  filter_mode,
  combo_select,
  "target",
  "enrich",
  search_strategy
)

combo_dir <- result_root

out_dir <- file.path(combo_dir, "emapplot")

if (!dir.exists(out_dir)) {
  dir.create(out_dir, recursive = TRUE)
}

# =========================
# Run emapplot
# =========================

for (ont in c("BP", "CC", "MF")) {
  
  file_prefix <- paste0("GO_", ont)
  
  rds_path <- find_ego_rds(
    combo_dir,
    ont,
    file_prefix
  )
  
  if (is.na(rds_path)) {
    cat("RDS 파일 없음:", ont, "\n")
    next
  }
  
  ego <- readRDS(rds_path)
  
  if (is.null(ego) || is.null(ego@result) || nrow(ego@result) < 2) {
    cat("emapplot을 그리기에 GO term 수가 부족합니다:", ont, "\n")
    next
  }
  
  # pairwise_termsim 에러 처리
  ego_sim <- tryCatch(
    pairwise_termsim(ego),
    error = function(e) NULL
  )
  
  if (is.null(ego_sim)) {
    cat("pairwise_termsim 실패:", ont, "\n")
    next
  }
  
  k <- min(show_n, nrow(ego@result))
  
  p <- emapplot(
    ego_sim,
    showCategory = k,
    layout = layout_type,
    color = node_color_by,
    size_category = size_category,
    color_edge = color_edge,
    size_edge = size_edge,
    label_format = label_format,
    min_edge = min_edge
  ) +
    scale_color_gradient(
      low = node_color_low,
      high = node_color_high,
      name = node_color_by
    )
  
  for (i in seq_along(p$layers)) {
    if ("label" %in% names(p$layers[[i]]$mapping)) {
      p$layers[[i]]$aes_params$size <- node_label_size
    }
  }
  
  ggsave(
    file.path(
      out_dir,
      sprintf("%s_emapplot.svg", file_prefix)
    ),
    p,
    width = width,
    height = height,
    device = svglite::svglite
  )
  
  cat("emapplot 저장 완료:", ont, "\n")
}

cat("\nmiRNA target emapplot 완료\n")