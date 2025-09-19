## RStudioに移動する前の準備
* MASCOT検索から、csvファイルをExport
* csvファイルから、必要な情報（**Accession**と**Score**）を、新しいシートにコピー＆ペースト
* 「Score」をサンプル名がわかるように修正（例：ScoreA）
* csv形式で保存、Rで扱うフォルダ（ディレクトリ）にカット（またはコピー）＆ペースト

## RStudioに移動
* ディレクトリの確認
```r
getwd()
```
* （必要に応じて）ディレクトリの移動
```r
setwd(　ここにディレクトリを入力　)
```
* 【左下】Rマークの右の現ディレクトリを確認
* 【右下】「Files」から、csvファイルが、同じディレクトリにあることを確認

## csvファイルの結合
* パッケージの読み込み
```r
library(dplyr)
library(readr)
library(purrr)
```
* csvファイルをリスト化
```r
files <- c("**サンプル名1**.csv", "**サンプル名2**.csv", "**サンプル名3**.csv", "**サンプル名4**.csv", "**サンプル名5**.csv", "**サンプル名6**.csv", "**サンプル名7**.csv", "**サンプル名8**.csv")
```
* csvファイルの読み込み→リスト化
```r
dfs <- lapply(files, read_csv)
```
* ファイルを「Accession」列で結合
```r
merged <- reduce(dfs, full_join, by = "Accession")
```
* 空欄（NA）を0で置換
```r
merged[is.na(merged)] <- 0
```
* 行頭を確認
```r
head(merged)
```
* ファイルのダウンロード（ファイル名は任意）
```r
write.csv(merged, file = "merged_proteome.csv", row.names = FALSE)
```
## Venn図でサンプル間比較
* パッケージの読み込み
```r
library(VennDiagram)
```
* サンプルごとのタンパク質をそれぞれ指定（Score > 0）
```r
set1 <- merged$Accession[merged$ScoreA > 0]
set2 <- merged$Accession[merged$ScoreB > 0]
```
以下略

* Venn図の描画（サンプル数に合わせて適宜修正）
```r
venn.plot <- venn.diagram(
  x = list(
    Set1 = set1,
    Set2 = set2,
    Set3 = set3,
    Set4 = set4
  ),
  filename = NULL,  # Keep in memory for display
  fill = c("skyblue", "pink1", "mediumorchid", "lightgreen"),
  alpha = 0.5,
  cex = 1.2,
  cat.cex = 1.2,
  cat.col = c("blue", "red", "purple", "darkgreen"),
  main = "Proteome Overlap (4 sets)"
)

grid.newpage()
grid.draw(venn.plot)
```
### 【参考】Rにおける色指定
* [統計グラフの色（三重大学名誉教授 奥村晴彦 先生）](https://okumuralab.org/~okumura/stat/colors.html?utm_source=chatgpt.com)
## PCA解析
* Log2変換
```r
# Log2-transform first (add +1 to avoid log(0))
log_data <- log2(merged %>% select(-Accession) + 1)
```
* 行／列の変換（入れ換え）
```r
# Transpose so rows = samples
log_data_t <- t(as.matrix(log_data))
rownames(log_data_t) <- colnames(merged)[-1]
```
* 分散をそろえてPCAを実行
```r
# PCA with scaling (recommended if raw intensity differences are huge)
pca_res <- prcomp(log_data_t, center = TRUE, scale. = TRUE)
summary(pca_res)
```
* PCA結果の図示
```r
library(ggplot2)

pca_df <- as.data.frame(pca_res$x)
pca_df$Sample <- rownames(pca_res$x)

ggplot(pca_df, aes(x = PC1, y = PC2, color = Sample, label = Sample)) +
  geom_point(size = 4) +
  geom_text(vjust = -1.2, size = 4) +
  theme_minimal() +
  labs(
    title = "PCA of Proteome Data (log2 + scaled)",
    x = paste0("PC1 (", round(summary(pca_res)$importance[2,1]*100, 1), "%)"),
    y = paste0("PC2 (", round(summary(pca_res)$importance[2,2]*100, 1), "%)")
  )
```
## 階層的クラスタリング
* マトリックス（数値だけの行列）に変換
```r
mat <- merged %>%
  tibble::column_to_rownames("Accession") %>% 
  as.matrix()

mat_log <- log2(mat + 1)
```
* 階層的クラスタリングの図示
```r
library(pheatmap)

pheatmap(
  mat_log,
  scale = "row",                       # row-wise z-score (pattern重視)
  clustering_distance_rows = "correlation",
  clustering_distance_cols  = "correlation",
  clustering_method = "average",
  show_rownames = FALSE
)
```
* 階層的クラスタリングの図示（2回以上検出）
```r
# 検出数でフィルタ（>=2 サンプルで検出など）
det_cnt <- rowSums(mat > 0, na.rm = TRUE)
mat_log <- mat_log[det_cnt >= 2, , drop = FALSE]

# 行の分散ゼロを除外（zスコアでNaN回避）
row_sd <- apply(mat_log, 1, sd, na.rm = TRUE)
mat_log <- mat_log[row_sd > 0, , drop = FALSE]

# オプション：行方向 z-score（パターン重視）
# 欠損が出たら灰色で表示
pheatmap(mat_log,
         scale = "row",
         clustering_distance_rows = "correlation",
         clustering_distance_cols  = "correlation",
         clustering_method = "average",
         show_rownames = FALSE,
         na_col = "grey90",
         annotation_row = data.frame(Detected = det_cnt[rownames(mat_log)]))
```