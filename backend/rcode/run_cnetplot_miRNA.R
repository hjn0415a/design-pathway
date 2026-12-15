args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 16) {
  stop(paste0(
    "Usage: Rscript run_cnetplot_miRNA.R \\\n",
    "<workspace> <method> <combo_select> <search_strategy> \\\n",
    "<source_mode> <share_threshold> <show_n> \\\n",
    "<width> <height> <layout_type> <color_edge> <size_edge> \\\n",
    "<color_category> <size_category> <color_item> <size_item>"
  ))
}

workspace <- args[[1]]
method <- args[[2]]
combo_select <- args[[3]]
search_strategy <- args[[4]]

# "target" 또는 "network"
source_mode <- args[[5]]

# source_mode == "network"일 때 사용
share_threshold <- as.integer(args[[6]])

show_n <- as.numeric(args[[7]])

width <- as.numeric(args[[8]])
height <- as.numeric(args[[9]])

layout_type <- args[[10]]
color_edge <- args[[11]]
size_edge <- as.numeric(args[[12]])

color_category <- args[[13]]
size_category <- as.numeric(args[[14]])

color_item <- args[[15]]
size_item <- as.numeric(args[[16]])

source_mode <- tolower(trimws(source_mode))

if (!source_mode %in% c("target", "network")) {
  stop("source_mode는 'target' 또는 'network'만 가능합니다: ", source_mode)
}

suppressPackageStartupMessages({
  library(clusterProfiler)
  library(enrichplot)
  library(ggplot2)
  library(svglite)
})

# =========================
# Functions
# =========================

get_strategy_folder_name <- function(search_strategy) {
  strategy_name <- search_strategy

  if (strategy_name == "validated_only") {
    strategy_name <- "validated"
  } else if (strategy_name == "predicted_only") {
    strategy_name <- "predicted"
  }

  strategy_name
}

get_enrich_root <- function(
  workspace,
  method,
  combo_select,
  search_strategy,
  source_mode,
  share_threshold
) {
  base_dir <- file.path(
    workspace,
    "csv-files",
    "output",
    method,
    "deg-miRNA",
    combo_select
  )

  target_dir <- file.path(base_dir, "target")
  strategy_folder <- get_strategy_folder_name(search_strategy)

  if (source_mode == "network") {
    enrich_root <- file.path(
      target_dir,
      paste0(strategy_folder, "_share_", share_threshold)
    )
  } else {
    enrich_root <- file.path(
      target_dir,
      strategy_folder
    )
  }

  enrich_root
}

find_ego_rds <- function(enrich_root, ont) {
  rds_path <- file.path(
    enrich_root,
    ont,
    paste0("GO_", ont, "_enrichResult.rds")
  )

  if (file.exists(rds_path)) {
    return(rds_path)
  }

  message("RDS 파일 없음: ", rds_path)
  return(NA_character_)
}

make_dir <- function(path) {
  dir.create(
    path,
    recursive = TRUE,
    showWarnings = FALSE
  )

  if (!dir.exists(path)) {
    stop("폴더 생성 실패: ", path)
  }
}

# =========================
# Path
# =========================

result_root <- get_enrich_root(
  workspace = workspace,
  method = method,
  combo_select = combo_select,
  search_strategy = search_strategy,
  source_mode = source_mode,
  share_threshold = share_threshold
)

if (!dir.exists(result_root)) {
  stop("GO Enrichment 결과 폴더를 찾지 못했습니다: ", result_root)
}

out_dir <- file.path(
  result_root,
  "cnetplot"
)

make_dir(out_dir)

message("Cnetplot input root: ", result_root)
message("Cnetplot output dir: ", out_dir)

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
    message("RDS 파일 없음. Skip: ", ont)
    next
  }

  ego <- readRDS(rds_path)

  if (is.null(ego) || is.null(ego@result) || nrow(ego@result) == 0) {
    message("유의한 GO 결과 없음. Skip: ", ont)
    next
  }

  k <- min(show_n, nrow(ego@result))

  if (k <= 0) {
    message("show_n 값이 0 이하입니다. Skip: ", ont)
    next
  }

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

  output_file <- file.path(
    out_dir,
    paste0(file_prefix, "_cnetplot.svg")
  )

  ggsave(
    filename = output_file,
    plot = p,
    width = width,
    height = height,
    device = svglite::svglite
  )

  message("cnetplot 저장 완료: ", output_file)
}

message("Cnetplot 완료")
