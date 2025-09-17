## RStudioに移動する前の準備
* MASCOT検索から、csvファイルをExport
* csvファイルから、必要な情報（**Accession**と**Score**）を、新しいシートにコピー＆ペースト
* 「Score」をサンプル名がわかるように修正（例：ScoreA）
* csv形式で保存、Rで扱うフォルダ（ディレクトリ）にカット（またはコピー）＆ペースト

## RStudioに移動
* ディレクトリの確認

getwd()<br>

* （必要に応じて）ディレクトリの移動

setwd(　ここにディレクトリを入力　)<br>

* 【左下】Rマークの右の現ディレクトリを確認
* 【右下】「Files」から、csvファイルが、同じディレクトリにあることを確認

## csvファイルの結合
### パッケージの読み込み
library(dplyr)<br>
library(readr)<br>
library(purrr)

### csvファイルをリスト化
files <- c("**サンプル名1**.csv", "**サンプル名2**.csv", "**サンプル名3**.csv", "**サンプル名4**.csv", "**サンプル名5**.csv", "**サンプル名6**.csv", "**サンプル名7**.csv", "**サンプル名8**.csv")

### csvファイルの読み込み→リスト化
dfs <- lapply(files, read_csv)

### ファイルを「Accession」列で結合
merged <- reduce(dfs, full_join, by = "Accession")

### 空欄（NA）を0で置換
merged[is.na(merged)] <- 0

### 行頭を確認
head(merged)