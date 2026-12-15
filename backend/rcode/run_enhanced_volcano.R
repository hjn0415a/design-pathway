# Args: 1) csv_path, 2) fc_cutoff, 3) pval_cutoff, 4) output_svg
args <- commandArgs(trailingOnly = TRUE)

if (length(args) != 4) stop("Usage: Rscript run_enhanced_volcano.R <csv_path> <fc_cutoff> <pval_cutoff> <output_svg>")

csv_path <- args[[1]]
fc_cutoff <- as.numeric(args[[2]])
pval_cutoff <- as.numeric(args[[3]])
output_svg <- args[[4]]

library(readr)
library(EnhancedVolcano)

data <- read_csv(csv_path)
data <- data[!is.na(data$foldchange) & data$foldchange > 0, ]
data$log2FC <- log2(data$foldchange)

res <- data.frame(log2FoldChange=data$log2FC, pvalue=data$pvalue)
rownames(res) <- data$Gene_Symbol
res <- res[!is.na(res$log2FoldChange) & is.finite(res$log2FoldChange), ]

svg(output_svg, width=10, height=8)
EnhancedVolcano(res,
    lab=NA,
    x='log2FoldChange',
    y='pvalue',
    pCutoff=pval_cutoff,
    FCcutoff=fc_cutoff,
    title='Enhanced Plot',
    subtitle='Sample',
    pointSize=2.5,
    labSize=2.5)
dev.off()