

workspace <- "C:/Users/dspark/design-pathway/backend/users/cc5a163e-4f38-11f1-ad64-0242ac120003"
method <- "wald_case_control"
topN <- 10
width <- 10
height <- 14
#ds
color_1  <- "#2166AC"  # 파랑
color_2  <- "#B2182B"  # 빨강
color_3  <- "#4DAF4A"  # 초록
color_4  <- "#984EA3"  # 보라
color_5  <- "#FF7F00"  # 주황
color_6  <- "#A65628"  # 갈색
color_7  <- "#F781BF"  # 분홍
color_8  <- "#999999"  # 회색
color_9  <- "#00A6D6"  # 청록
color_10 <- "#FFD92F"  # 노랑

base_size <- 12
ES_geom <- "dot" #dot

library(clusterProfiler)
library(enrichplot)
library(ggplot2)


input_dir <- file.path(workspace, "csv-files", "output", method, "gsego")
output_dir <- file.path(workspace, "csv-files", "output", method, "gsego", "gseaplot_total")
ont_files <- c(
  BP = paste0(method, "_gse_BP.rds"),
  CC = paste0(method, "_gse_CC.rds"),
  MF = paste0(method, "_gse_MF.rds")
)

dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

for (ont in names(ont_files)) {
  rds_path <- file.path(input_dir, ont_files[[ont]])
  if (!file.exists(rds_path)) next

  gse <- try(readRDS(rds_path), silent=TRUE)
  if (inherits(gse, "try-error") || !inherits(gse, "gseaResult")) next
  if (is.null(gse@result) || nrow(gse@result) == 0) next

  res <- as.data.frame(gse@result)
  res[] <- lapply(res, function(x) if (inherits(x, "Rle")) as.vector(x) else x)
  if (!all(c("ID","p.adjust") %in% names(res))) next
  res$p.adjust <- suppressWarnings(as.numeric(res$p.adjust))
  ord <- order(res$p.adjust, na.last = NA)
  if (!length(ord)) next
  sel <- ord[ seq_len(min(topN, length(ord))) ]
  ids <- res$ID[sel]
  
  base_colors <- c(
    color_1, color_2, color_3, color_4, color_5,
    color_6, color_7, color_8, color_9, color_10
  )
  
  plot_colors <- colorRampPalette(base_colors)(length(ids))
  

  p <- gseaplot2(gse, geneSetID=ids, ES_geom = ES_geom, pvalue_table=TRUE,  color = plot_colors,
                 base_size = base_size,
                 title=sprintf("Top %d enriched GO:%s terms", length(ids), ont))
  ggsave(file.path(output_dir, sprintf("gseaplot2_%s_top%d.png", ont, length(ids))),
         plot=p, width=width, height=height)
}