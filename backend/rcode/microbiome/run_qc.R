library(ggplot2)
library(scales)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) stop("Usage: Rscript run_qc.R <workspace> <group_col>")

workspace <- args[1]
group_col <- args[2]

asv_path <- list.files(file.path(workspace, "asv"), pattern = "\\.csv$", full.names = TRUE)[1]
metadata_path <- list.files(file.path(workspace, "metadata"), pattern = "\\.csv$", full.names = TRUE)[1]
output_dir <- file.path(workspace, "asv", "QC")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

asv <- read.csv(asv_path, row.names = 1, check.names = FALSE)
metadata <- read.csv(metadata_path, check.names = FALSE)

if (!"SampleID" %in% colnames(metadata)) colnames(metadata)[1] <- "SampleID"

common_samples <- intersect(colnames(asv), metadata$SampleID)
asv <- asv[, common_samples, drop = FALSE]
metadata <- metadata[match(common_samples, metadata$SampleID), , drop = FALSE]
rownames(metadata) <- metadata$SampleID

asv[is.na(asv)] <- 0
asv <- as.data.frame(lapply(asv, as.numeric), row.names = rownames(asv), check.names = FALSE)
metadata[[group_col]] <- factor(metadata[[group_col]])

# 4. QC: read count by sample and metadata group
sample_depth <- data.frame(
  SampleID = colnames(asv),
  ReadCount = colSums(asv),
  Group = metadata[colnames(asv), group_col, drop = TRUE]
)

sample_depth$Group <- factor(sample_depth$Group)

# 4-1. Sample별 read count
sample_read_count_plot <- ggplot(sample_depth, aes(x = reorder(SampleID, ReadCount), y = ReadCount, fill = Group)) +
  geom_col() +
  coord_flip() +
  scale_y_continuous(labels = scales::comma) +
  labs(x = "Sample", y = "Read count", title = "Read count per sample", fill = group_col) +
  theme_bw(base_size = 13) +
  theme(axis.text.y = element_text(size = 6))

ggsave(
  file.path(output_dir, "sample_read_count.png"),
  sample_read_count_plot,
  width = 10,
  height = min(40, max(5, length(common_samples) * 0.28)),
  dpi = 200,
  limitsize = FALSE
)

# 4-2. Metadata group별 read count boxplot
read_count_group_boxplot <- ggplot(sample_depth, aes(x = Group, y = ReadCount, fill = Group)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.75) +
  geom_jitter(width = 0.15, size = 2, alpha = 0.85) +
  scale_y_continuous(labels = scales::comma) +
  labs(x = group_col, y = "Read count", title = paste("Read count distribution by", group_col)) +
  theme_bw(base_size = 13) +
  theme(legend.position = "none")

ggsave(
  file.path(output_dir, "group_read_count_boxplot.png"),
  read_count_group_boxplot,
  width = min(40, max(7, length(levels(sample_depth$Group)) * 1.2)),
  height = 6,
  dpi = 200,
  limitsize = FALSE
)
