# 커맨드라인 인자 받기
args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 12) {
  stop(paste0(
    "Usage: Rscript run_volcano.R \\\n",
    " <workspace> <method> <fc_cutoff> <pval_cutoff> \\\n",
    " <color_ns> <color_down> <color_up> \\\n",
    " <point_size> <point_alpha> <label_top_n> \\\n",
    " <label_size> <base_text_size>"))
}

workspace <- args[[1]]
method <- args[[2]]
fc_cutoff <- as.numeric(args[[3]])
pval_cutoff <- as.numeric(args[[4]])
color_ns <- args[[5]]
color_down <- args[[6]]
color_up <- args[[7]]
point_size <- as.numeric(args[[8]])
point_alpha <- as.numeric(args[[9]])
label_top_n <- as.integer(args[[10]])
label_size <- as.integer(args[[11]])         # 유전자 이름 글자 크기
base_text_size <- as.integer(args[[12]])    # 전체 plot 글자 크기

library(ggplot2)
library(dplyr)
library(ggrepel)

outputdir <- file.path(workspace, "csv-files/output", method)
df <- read.csv(file.path(outputdir, paste0("merged_results_", method, ".csv")))

# fold change 기준 (배수로 입력: 예 2 → 2배 변화)
log2_cutoff <- log2(fc_cutoff)

# 상위 유전자 라벨 데이터 생성 #ds
label_df <- df %>%
  filter(
    padj < pval_cutoff,
    abs(log2FoldChange) > log2_cutoff
  ) %>%
  arrange(padj) %>%
  slice_head(n = label_top_n)

# 기본 ID를 표시하되, 유효한 SYMBOL이 있는 행만 대체
label_df$display_label <- as.character(label_df[[1]])
if ("SYMBOL" %in% names(label_df)) {
  symbols <- as.character(label_df$SYMBOL)
  has_symbol <- !is.na(symbols) & trimws(symbols) != ""
  label_df$display_label[has_symbol] <- symbols[has_symbol]
}

# Volcano plot 객체 생성
volcano <- ggplot(df, aes(x = log2FoldChange, y = -log10(padj))) +
  geom_point(aes(
    color = case_when(
      padj < pval_cutoff & log2FoldChange > log2_cutoff  ~ "Up",    # 고발현 유의미
      padj < pval_cutoff & log2FoldChange < -log2_cutoff ~ "Down",  # 저발현 유의미
      TRUE ~ "NS" # 비유의미
    )
  ),
  #ds
  size = point_size,
  alpha = point_alpha
  ) +
  scale_color_manual(
    values = c(
      "NS" = color_ns,
      "Down" = color_down,
      "Up" = color_up) #ds
  ) +
  theme_minimal(base_size = base_text_size) + #ds
  labs(
    title = paste0("Volcano Plot (Fold Change >", fc_cutoff, "x, padj<", pval_cutoff, ")"),
    x = "log2 Fold Change",
    y = "-log10 adjusted p-value",
    color = "Group"
  )
  #ds
  if (label_top_n > 0 && nrow(label_df) > 0) {
    volcano <- volcano +
      geom_text_repel(
        data = label_df,
        aes(label = display_label),
        size = label_size,
        max.overlaps = Inf,
        box.padding = 0.5,
        point.padding = 0.3
      )
  }

# 파일명 - FastAPI와 동일하게 단순화
outfile <- file.path(outputdir, paste0("volcano_", method, ".svg"))

# 저장
ggsave(filename = outfile,
       plot = volcano,
       width = 8,
       height = 10,
       units = "in")

cat("Volcano plot saved to:", outfile, "\n")
