args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) stop("Usage: Rscript run_filtering.R <workspace> <min_total_count> <min_prevalence> [asv_filename]")

workspace <- args[1]
min_total_count <- as.numeric(args[2])
min_prevalence <- as.numeric(args[3])
asv_filename <- if (length(args) >= 4) args[4] else NA

asv_dir <- file.path(workspace, "asv")
asv_path <- if (!is.na(asv_filename)) {
  file.path(asv_dir, asv_filename)
} else {
  list.files(asv_dir, pattern = "\\.csv$", full.names = TRUE)[1]
}

asv <- read.csv(asv_path, row.names = 1, check.names = FALSE)
asv[is.na(asv)] <- 0
asv <- as.data.frame(lapply(asv, as.numeric), row.names = rownames(asv), check.names = FALSE)

prevalence_cutoff <- ceiling(ncol(asv) * min_prevalence)
keep_asv <- rowSums(asv) >= min_total_count & rowSums(asv > 0) >= prevalence_cutoff
asv_filt <- asv[keep_asv, , drop = FALSE]

output_path <- file.path(asv_dir, paste0("filtered_", basename(asv_path)))
write.csv(asv_filt, output_path)

cat(output_path, "\n", sep = "")
