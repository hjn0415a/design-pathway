
# --- 라이브러리 로드 ---

  library(readr)
  library(factoextra)
  library(ggrepel)
  library(svglite)
  library(data.table)

# --- 명령줄 인자 받기 ---
csv_path   <- "C:\\Users\\ku/Desktop/new_example_data.csv"
width      <- 8
height     <- 6
pointshape <- 16
pointsize  <- 3.5
text_size  <- 4
output_svg <- "C:\\Users\\ku\\Desktop/abc.svg"

# --- 데이터 로드 ---
df <- fread(csv_path)

group_labels <- as.character(df[1, -(1:3)])   # 앞 3개는 Geneid, foldchange, pvalue라 제외
sample_groups <- unlist(group_labels)          # 벡터로 변환

df <- df[-1, ]


sample_cols <- colnames(df)[-(1:3)]
X <- t(as.matrix(df[, ..sample_cols]))
storage.mode(X) <- "numeric"

# NA 제거 후 표준화
Xz <- scale(X, center = TRUE, scale = TRUE)
Xz <- Xz[, colSums(is.na(Xz)) == 0, drop = FALSE]

# --- PCA 계산 ---
pca_res <- prcomp(Xz, center = FALSE, scale. = FALSE)
rownames(pca_res$x) <- rownames(X)


df <- data.frame(
  PC1 = pca_res$x[,1],
  PC2 = pca_res$x[,2],
  sample = rownames(pca_res$x),
  group = sample_groups
)

# --- SVG 파일 생성 ---
svglite(output_svg, width = width, height = height)

p <- fviz_pca_ind(
  pca_res,
  geom.ind   = "point",
  col.ind    = sample_groups,
  pointshape = pointshape,
  pointsize  = pointsize,
  mean.point = FALSE,
  addEllipses= FALSE
) +
  geom_text_repel(
    data = df,
    aes(PC1, PC2, label = sample, color = group),
    size = text_size,
    show.legend = FALSE
  )

print(p)
dev.off()