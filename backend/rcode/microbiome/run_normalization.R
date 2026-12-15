args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) stop("Usage: Rscript run_normalization.R <workspace> <clr_method>")

workspace <- args[1]
clr_method <- args[2]

asv_dir <- file.path(workspace, "asv")
output_dir <- file.path(asv_dir, "normalization")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

asv_files <- list.files(asv_dir, pattern = "\\.csv$", full.names = TRUE)
filtered_files <- asv_files[grepl("^filtered_", basename(asv_files))]
asv_path <- if (length(filtered_files) > 0) filtered_files[1] else asv_files[1]

asv <- read.csv(asv_path, row.names = 1, check.names = FALSE)
asv[is.na(asv)] <- 0
asv <- as.data.frame(lapply(asv, as.numeric), row.names = rownames(asv), check.names = FALSE)

rel_mat <- sweep(asv, 2, colSums(asv), "/")
rel_mat[is.na(rel_mat)] <- 0

clr_input <- if (clr_method == "relative") rel_mat else asv
pseudo <- if (clr_method == "relative") 1e-6 else 0.5
clr_mat <- log(clr_input + pseudo)
clr_mat <- sweep(clr_mat, 2, colMeans(clr_mat), "-")

rel_path <- file.path(output_dir, paste0("rel_", basename(asv_path)))
clr_path <- file.path(output_dir, paste0("clr_", clr_method, "_", basename(asv_path)))

write.csv(rel_mat, rel_path)
write.csv(clr_mat, clr_path)

cat(rel_path, "\n", sep = "")
cat(clr_path, "\n", sep = "")
