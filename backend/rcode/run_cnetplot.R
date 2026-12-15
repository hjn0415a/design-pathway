args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 13) {
  stop(paste0(
    "Usage: Rscript run_cnetplot.R \\\n",
    "<workspace> <method> <combo_vec> <show_n> \\\n",
    # "<width> <height> <layout_type> <circular_plot> <color_edge_log> \\\n",
    "<width> <height> <layout_type> <color_edge_log> \\\n",
    "<color_category> <size_category> <color_item> <size_item> [database]"
  ))
}

workspace <- args[[1]]
method <- args[[2]]
combo_vec <- unlist(strsplit(args[[3]], ",")) # 콤마 기준 분리
show_n <- as.numeric(args[[4]])
width <- as.numeric(args[[5]])
height <- as.numeric(args[[6]])

# 고급 디자인 설정
layout_type <- args[[7]] # "kk", "fr", "circle", "nicely"
# circular_plot <- as.logical(args[[8]]) # TRUE면 원형 네트워크
color_edge <- args[[8]] # edge 색상 표시
size_edge <- as.numeric(args[[9]]) # edge 크기
color_category <- args[[10]] # pathway node 색상
size_category <- as.numeric(args[[11]]) # pathway node 크기
color_item <- args[[12]] # gene node 색상
size_item <- as.numeric(args[[13]]) # gene node 크기
database <- if (length(args) >= 14) args[[14]] else "GO"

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
nm<-combo_vec[1]
combo_dir <- file.path(result_root, nm)
out_dir   <- file.path(combo_dir, "cnetplot")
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
  file_prefix <- paste(method, nm, prefix_suffix, sep = "_")
  rds_path <- find_ego_rds(combo_dir, analysis_dir, file_prefix)
  if (is.na(rds_path)) next
  ego <- readRDS(rds_path)
  if (is.null(ego) || is.null(ego@result) || nrow(ego@result) == 0) next
  k <- min(show_n, nrow(ego@result))
  p <- cnetplot(ego, #ds
                showCategory = k,
                layout = layout_type,
                color_category = color_category,
                size_category = size_category,
                color_item = color_item,
                size_item = size_item,
                color_edge = color_edge,
                size_edge = size_edge
  )
  ggsave(file.path(out_dir, sprintf("%s_cnetplot.svg",file_prefix)), p,
          width=width, height=height, device=svglite::svglite)
  created_count <- created_count + 1L
}

if (created_count == 0L) {
  stop(paste("No", database, "cnetplots were created. Run the selected enrichment analysis first."))
}
