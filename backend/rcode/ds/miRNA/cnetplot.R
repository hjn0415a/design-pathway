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

# 고급 디자인 설정
layout_type <- "circle"
# "kk", "fr", "circle", "nicely"

color_edge <- "#BEBEBE"
size_edge <- 0.5

color_category <- "#E5C494"
size_category <- 1.2

color_item <- "#BEBEBE"
size_item <- 1.0

suppressPackageStartupMessages({
  library(clusterProfiler)
  library(enrichplot)
  library(ggplot2)
  library(svglite)
})

# =========================
# Functions
# =========================

find_ego_rds <- function(enrich_root, ont) {
  
  rds_path <- file.path(
    enrich_root,
    ont,
    paste0("GO_", ont, "_enrichResult.rds")
  )
  
  if (file.exists(rds_path)) {
    return(rds_path)
  }
  
  cat("RDS 파일 없음:", rds_path, "\n")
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

if (!dir.exists(result_root)) {
  stop("Enrichment 결과 폴더를 찾지 못했습니다: ", result_root)
}

out_dir <- file.path(
  result_root,
  "cnetplot"
)

if (!dir.exists(out_dir)) {
  dir.create(
    out_dir,
    recursive = TRUE,
    showWarnings = FALSE
  )
}

if (!dir.exists(out_dir)) {
  stop("cnetplot 폴더 생성 실패: ", out_dir)
}

# 기존 enrichment 저장 코드와 맞춘 prefix
# 예:
# wald_case_control_FC1.5_p0.01_predicted_only_GO_BP_enrichResult.rds

file_prefix_base <- paste(
  method,
  combo_select,
  search_strategy,
  sep = "_"
)

# =========================
# Run cnetplot
# =========================

for (ont in c("BP", "CC", "MF")) {
  
  file_prefix <- paste0("GO_", ont)
  
  rds_path <- find_ego_rds(
    enrich_root = result_root,
    ont = ont
  )
  
  if (is.na(rds_path)) {
    cat("RDS 파일 없음:", ont, "\n")
    next
  }
  
  ego <- readRDS(rds_path)
  
  if (is.null(ego) || is.null(ego@result) || nrow(ego@result) == 0) {
    cat("유의한 GO 결과 없음:", ont, "\n")
    next
  }
  
  k <- min(show_n, nrow(ego@result))
  
  p <- cnetplot(
    ego,
    showCategory = k,
    layout = layout_type,
    color_category = color_category,
    size_category = size_category,
    color_item = color_item,
    size_item = size_item,
    color_edge = color_edge,
    size_edge = size_edge
  )
  
  ggsave(
    filename = file.path(
      out_dir,
      paste0(file_prefix, "_cnetplot.svg")
    ),
    plot = p,
    width = width,
    height = height,
    device = svglite::svglite
  )
  
  cat("cnetplot 저장 완료:", ont, "\n")
}