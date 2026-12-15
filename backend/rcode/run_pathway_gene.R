args <- commandArgs(trailingOnly=TRUE)
csv_path <- args[[1]]
edox_dir <- args[[2]]
output_dir <- args[[3]]
top_pathways <- as.numeric(args[[4]])
top_genes <- as.numeric(args[[5]])
width <- as.numeric(args[[6]])
height <- as.numeric(args[[7]])
max_setsize <- as.numeric(args[[8]])

library(clusterProfiler)
library(enrichplot)
library(ggplot2)
library(cowplot)
library(org.Hs.eg.db)

# ----------------- 디렉토리 준비 -----------------
dir.create(edox_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# ----------------- CSV 로딩 -----------------
df <- read.csv(csv_path, check.names = FALSE, stringsAsFactors = FALSE)
stopifnot("Geneid" %in% names(df), "foldchange" %in% names(df))

# foldchange → log2 변환
fc_vec <- setNames(log2(df$foldchange + 1e-8), df$Geneid)
fc_vec <- fc_vec[is.finite(fc_vec)]

if (length(fc_vec) == 0) {
  stop("❌ foldchange 값이 모두 유효하지 않습니다.")
}

# ----------------- ID 자동 매핑 -----------------
harmonize_fc <- function(edox, fc_named) {
  core_ids <- unique(unlist(strsplit(edox@result$core_enrichment, "/")))
  if (length(core_ids) == 0 || all(is.na(core_ids))) return(fc_named)

  # 이미 매칭되는 SYMBOL 존재하면 매핑 불필요
  if (sum(names(fc_named) %in% core_ids) > 0) return(fc_named)

  # core gene이 숫자면 ENTREZID
  is_entrez <- all(grepl("^[0-9]+$", head(core_ids[!is.na(core_ids)], 50)))

  if (is_entrez) {
    mp <- suppressMessages(bitr(names(fc_named),
                                fromType="SYMBOL",
                                toType="ENTREZID",
                                OrgDb=org.Hs.eg.db))
    if (!nrow(mp)) return(numeric(0))
    mp <- mp[!duplicated(mp$SYMBOL), ]
    out <- fc_named[mp$SYMBOL]; names(out) <- mp$ENTREZID
    return(out[!is.na(names(out))])
  } else {
    mp <- suppressMessages(bitr(names(fc_named),
                                fromType="ENTREZID",
                                toType="SYMBOL",
                                OrgDb=org.Hs.eg.db))
    if (!nrow(mp)) return(numeric(0))
    mp <- mp[!duplicated(mp$ENTREZID), ]
    out <- fc_named[mp$ENTREZID]; names(out) <- mp$SYMBOL
    return(out[!is.na(names(out))])
  }
}

# ----------------- RDS 파일 이름 -----------------
files <- c(BP="gse_BP.rds", CC="gse_CC.rds", MF="gse_MF.rds")

# ----------------- 메인 반복 -----------------
for (ont in names(files)) {

  rds_path <- file.path(edox_dir, files[ont])
  if (!file.exists(rds_path)) {
    message("❗ Missing RDS → ", ont, ": ", rds_path)
    next
  }

  edox <- try(readRDS(rds_path), silent = TRUE)
  if (inherits(edox, "try-error") || nrow(edox@result) == 0) {
    message("❗ Failed to read or empty result for ", ont)
    next
  }

  # --- max_setsize 필터 ---
  if (!is.null(max_setsize) && "setSize" %in% names(edox@result)) {
    edox@result <- edox@result[edox@result$setSize <= max_setsize, , drop = FALSE]
    if (nrow(edox@result) == 0) {
      message("❗ No terms remain after setSize filter for ", ont)
      next
    }
  }

  # --- ID 자동 매핑 적용 ---
  fc_use <- harmonize_fc(edox, fc_vec)
  if (!length(fc_use)) {
    message("❗ No FC values matched after ID harmonization for ", ont)
    next
  }

  # --- top pathways의 core gene만 사용 ---
  res_top <- head(edox@result[order(edox@result$p.adjust), , drop = FALSE],
                  top_pathways)

  core_top <- unique(unlist(strsplit(res_top$core_enrichment, "/")))
  fc_use <- fc_use[names(fc_use) %in% core_top]
  fc_use <- fc_use[order(abs(fc_use), decreasing = TRUE)]
  fc_use <- head(fc_use, top_genes)

  if (!length(fc_use)) {
    message("❗ No core genes found for heatplot after filtering for ", ont)
    next
  }

  # ----------------- heatplot 생성 -----------------
  p1 <- heatplot(edox, showCategory = top_pathways) +
        theme(axis.text.x = element_text(angle=45, hjust=1, size=7))

  p2 <- heatplot(edox, foldChange = fc_use, showCategory = top_pathways) +
        theme(axis.text.x = element_text(angle=45, hjust=1, size=7))

  g <- cowplot::plot_grid(p1, p2, ncol = 1, labels = c("A", "B"))

  # ----------------- 저장 -----------------
  svg_file <- file.path(output_dir,
                        sprintf("heatplot_%s_top%dgenes.svg", ont, top_genes))

  ggsave(svg_file, g, width = width, height = height)
  message("✔ Saved SVG for ", ont, ": ", svg_file)
}