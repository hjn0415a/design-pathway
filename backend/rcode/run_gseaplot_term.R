args <- commandArgs(trailingOnly=TRUE)

if (length(args) < 6) {
  stop("Usage: Rscript run_gseaplot_term.R workspace method width height ont pathway_id")
}

workspace <- args[[1]]
method <- args[[2]]
width <- as.numeric(args[[3]])
height <- as.numeric(args[[4]])
ont <- args[[5]]
pathway_id <- args[[6]]

plot_color <- args[[7]]
base_size <- as.integer(args[[8]])
ES_geom <- args[[9]]

library(clusterProfiler)
library(enrichplot)
library(ggplot2)

input_dir <- file.path(workspace, "csv-files", "output", method, "gsego")
output_dir <- file.path(workspace, "csv-files", "output", method, "gsego", "gseaplot_term")

ont_files <- c(
  BP = paste0(method, "_gse_BP.rds"),
  CC = paste0(method, "_gse_CC.rds"),
  MF = paste0(method, "_gse_MF.rds")
)
rds_path <- file.path(input_dir, ont_files[[ont]])
if (!file.exists(rds_path)) stop("File does not exist: ", rds_path)

gse <- readRDS(rds_path)
if (!inherits(gse, "gseaResult")) stop("Object is not gseaResult")
res <- as.data.frame(gse@result)
if (!(pathway_id %in% res$ID)) {
  stop(sprintf("Pathway ID '%s'를 결과에서 찾을 수 없습니다.", pathway_id))
}

term_desc <- res$Description[res$ID == pathway_id]

p <- gseaplot2(gse, 
               geneSetID = pathway_id, 
               color = plot_color, 
               base_size = base_size,
               ES_geom = ES_geom,
               title = term_desc)
clean_id <- gsub("[:/\\\\]+", "_", pathway_id)
out_name <- sprintf("gseaplot_%s_%s.svg", ont, clean_id)
ggsave(file.path(output_dir, out_name), plot=p, width=width, height=height)