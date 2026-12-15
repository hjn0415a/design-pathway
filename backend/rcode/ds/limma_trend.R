args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 3) {
  stop("Usage: Rscript limma_trend.R <csv_path> <control_group> <log_transform>")
}

csv_path <- args[1]
control_group <- args[2]
log_transform <- args[3]

library(limma)

df <- read.csv(csv_path)
df[is.na(df[,1]), 1] <- ""

rownames(df) <- df[,1]

folder <- dirname(csv_path)
dir.create(file.path(folder, "output"), showWarnings = FALSE)
filename <- basename(csv_path)
filename <- tools::file_path_sans_ext(filename)

outputdir <- file.path(folder,"output",filename)
dir.create(outputdir,showWarnings = FALSE)

analysis_info <- data.frame(
  analysis_type = filename,
  row.names = NULL)

write.csv(analysis_info, file.path(folder, "output/analysis_info.csv"), row.names = FALSE)





group_row <- unlist(df[1, ])
valid_col_indices <- which(!is.na(group_row) & group_row != "")
group<-group_row[valid_col_indices]
min_group_size <- min(table(group))


unique_groups <-unique(group)
group_design<- factor(group,levels = c(control_group,setdiff(unique_groups,control_group)))
design <- model.matrix(~group_design)
design <- as.matrix(design)




normalized_data <- df[-1,valid_col_indices]
clean_matrix <- matrix(as.numeric(as.matrix(normalized_data)), nrow=nrow(normalized_data))
rownames(clean_matrix) <- df[-1,1]
colnames(clean_matrix) <- paste0("log2_", colnames(normalized_data))



if(log_transform=="False"){
  log2_data <- log2(clean_matrix + 1)
  
}else{
  log2_data <- clean_matrix
}

keep <-rowSums(log2_data >1)>=min_group_size
filtered_data <- log2_data[keep,]

rownames(filtered_data)




fit <- lmFit(filtered_data, design)
fit <- eBayes(fit,trend = TRUE)



results <- topTable(fit, coef = 2, number =Inf, sort.by = "P")


matched_expression <-filtered_data[rownames(results),]
df_matched <- df[rownames(results),]


final_table <- cbind(df_matched, results,matched_expression)
colnames(final_table)[colnames(final_table) == "logFC"] <- "log2FoldChange"
colnames(final_table)[colnames(final_table) == "adj.P.Val"] <- "padj"
colnames(final_table)[colnames(final_table) == "t"] <- "stat"

new_row <-c(rep("", ncol(df_matched) + 6), group)
final_table <-rbind(new_row,final_table)

write.csv(final_table, file.path(outputdir,paste0("merged_results_", filename, ".csv")), row.names = FALSE)

