args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 19) {
  stop(paste0(
    "Usage: Rscript run_emapplot_miRNA.R \\\n",
    "<workspace> <method> <combo_select> <search_strategy> \\\n",
    "<source_mode> <share_threshold> <show_n> \\\n",
    "<width> <height> <layout_type> <node_color_by> \\\n",
    "<node_color_low> <node_color_high> <size_category> \\\n",
    "<color_edge> <size_edge> <node_label_size> <label_format> <min_edge>"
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

show_n <- as.integer(args[[7]])

width <- as.numeric(args[[8]])
height <- as.numeric(args[[9]])

layout_type <- args[[10]]
# "kk", "fr", "nicely", "circle"

node_color_by <- args[[11]]
# "p.adjust", "pvalue", "qvalue"

node_color_low <- args[[12]]
node_color_high <- args[[13]]

size_category <- as.numeric(args[[14]])
color_edge <- args[[15]]
size_edge <- as.numeric(args[[16]])

node_label_size <- as.numeric(args[[17]])
label_format <- as.integer(args[[18]])
min_edge <- as.numeric(args[[19]])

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
  "emapplot"
)

make_dir(out_dir)

message("Emapplot input root: ", result_root)
message("Emapplot output dir: ", out_dir)

# =========================
# Run emapplot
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

  if (is.null(ego) || is.null(ego@result) || nrow(ego@result) < 2) {
    message("emapplot을 그리기에 GO term 수가 부족합니다. Skip: ", ont)
    next
  }

  if (!node_color_by %in% colnames(ego@result)) {
    message("node_color_by 컬럼이 enrichResult에 없습니다. Skip: ", node_color_by)
    next
  }

  ego_sim <- tryCatch(
    pairwise_termsim(ego),
    error = function(e) {
      message("pairwise_termsim 실패: ", ont)
      message(conditionMessage(e))
      NULL
    }
  )

  if (is.null(ego_sim)) {
    next
  }

  k <- min(show_n, nrow(ego@result))

  if (k <= 0) {
    message("show_n 값이 0 이하입니다. Skip: ", ont)
    next
  }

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

  output_file <- file.path(
    out_dir,
    paste0(file_prefix, "_emapplot.svg")
  )

  ggsave(
    filename = output_file,
    plot = p,
    width = width,
    height = height,
    device = svglite::svglite
  )

  message("emapplot 저장 완료: ", output_file)
}

message("miRNA target emapplot 완료")
