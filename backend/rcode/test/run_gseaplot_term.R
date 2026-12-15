# Usage:
# Rscript run_gseaplot_term.R input_dir output_dir width height ont idx

#args <- commandArgs(trailingOnly=TRUE)
workspace <- "C:\\Users\\qlcsk\\Desktop\\Designpathway\\design-pathway/backend\\users\\e51ecb78-0641-11f1-8df8-0242ac120002\\"
method <- "stat_yes_example"
width <- 12
height <- 8
ont <- "BP"
pathway_id <- "GO:0000422"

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

p <- gseaplot2(gse, geneSetID = pathway_id, title = term_desc)
clean_id <- gsub("[:/\\\\]+", "_", pathway_id)
out_name <- sprintf("gseaplot_%s_%s.svg", ont, clean_id)
ggsave(file.path(output_dir, out_name), plot=p, width=width, height=height)