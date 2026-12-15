#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 15) {
  stop(paste0(
    "Usage: Rscript run_emapplot.R \\\n",
    "<workspace> <method> <combo> <show_n> <width> <height> \\\n",
    "<layout_type> <node_color_by> <node_color_low> <node_color_high> \\\n",
    "<size_category> <color_edge> <size_edge> <node_label_size> <label_format> [database]"
  ))
}

workspace <- args[[1]]
method <- args[[2]]
combo       <- args[[3]]
show_n      <- as.integer(args[[4]])
width       <- as.numeric(args[[5]])
height      <- as.numeric(args[[6]])

# 고급 디자인 옵션
layout_type <- args[[7]]          # "kk", "fr", "nicely", "circle"
node_color_by <- args[[8]]  # "p.adjust", "pvalue", "qvalue"
node_color_low <- args[[9]]  #ds
node_color_high <- args[[10]] #ds
size_category <- as.numeric(args[[11]])         # node 크기
color_edge <- args[[12]]       # edge 색상
size_edge <- as.numeric(args[[13]])             # edge 두께
node_label_size <- as.integer(args[[14]])           # label 글자 크기
label_format <- as.integer(args[[15]])            # 긴 term 이름 줄바꿈 길이
database <- if (length(args) >= 16) args[[16]] else "GO"

if (!database %in% c("GO", "Reactome")) {
  stop(paste("Unsupported enrichment database:", database))
}

suppressPackageStartupMessages({
  library(clusterProfiler)
  library(enrichplot)
  library(ggplot2)
  library(svglite)
})

find_ego_rds <- function(combo_dir, analysis_dir, file_prefix) {
  direct <- file.path(combo_dir, analysis_dir, paste0(file_prefix, "_enrichResult.rds"))
  if (file.exists(direct)) return(direct)
  return(NA)
}

result_root <- file.path(workspace, "csv-files", "output", method, "deg")
combo_dir <- file.path(result_root, combo)
out_dir   <- file.path(combo_dir, "emapplot")

if (!dir.exists(out_dir)) dir.create(out_dir, recursive=TRUE)

analysis_targets <- if (database == "Reactome") {
  data.frame(
    directory = "Reactome",
    prefix_suffix = "Reactome",
    stringsAsFactors = FALSE
  )
} else {
  data.frame(
    directory = c("BP", "CC", "MF"),
    prefix_suffix = c("GO_BP", "GO_CC", "GO_MF"),
    stringsAsFactors = FALSE
  )
}

created_count <- 0L

for (target_index in seq_len(nrow(analysis_targets))) {
    analysis_dir <- analysis_targets$directory[[target_index]]
    prefix_suffix <- analysis_targets$prefix_suffix[[target_index]]
    file_prefix <- paste(method, combo, prefix_suffix, sep = "_")
    rds_path <- find_ego_rds(combo_dir, analysis_dir, file_prefix)
    if (is.na(rds_path)) next
    
    ego <- readRDS(rds_path)
    if (is.null(ego) || nrow(ego@result) < 2) next
    
    # pairwise_termsim 에러 처리 추가
    ego_sim <- tryCatch(pairwise_termsim(ego), error = function(e) NULL)
    if (is.null(ego_sim)) next
    
    k <- min(show_n, nrow(ego@result))
    p <- emapplot(ego_sim,  
                  showCategory = k,
                  layout = layout_type,
                  color = node_color_by,
                  size_category = size_category,
                  color_edge = color_edge,
                  size_edge = size_edge,
                  #label_format = label_format,
    )+
                  scale_color_gradient(
                    low = node_color_low,
                    high = node_color_high,
                    name = node_color_by)
    
    for (i in seq_along(p$layers)) {
      if ("label" %in% names(p$layers[[i]]$mapping)) {
        p$layers[[i]]$aes_params$size <- node_label_size
      }
    }
 
    ggsave(file.path(out_dir, sprintf("%s_emapplot.svg",file_prefix)), p,
            width=width, height=height, device=svglite::svglite)
    created_count <- created_count + 1L
}

if (created_count == 0L) {
  stop(paste("No", database, "emapplots were created. Run the selected enrichment analysis first."))
}
