## 用意するもの

・カウントデータ(.csvまたは.tsv形式、ここではfeaturecountsからの出力を想定)

・パッケージのインストール

```
#DESeq2
if (!require("BiocManager", quietly = TRUE))
    install.packages("BiocManager")

BiocManager::install("DESeq2")

#tidyverse
install.packages("tidyverse")
```

## 解析手順

* DESeq2に読み込ませる為の前処理


ここでは、7行目から12行目までにそれぞれのリードカウント数が書かれている


```
 #パッケージの読み込み
library("DESeq2")
library(tidyverse)

#カウントデータの読み込み
data <- read_tsv("./A549/A549_GRCh38_counts.tsv") %>%
  select(1,7:12) %>%
  as.data.frame()

 #行名をgeneIDに
data2 <- column_to_rownames(data,var = "Geneid") %>%
   as.matrix()
 ```


これで行名がgeneID、列は各サンプルのカウントデータを表すmatrixデータができる


***


* 正規化、発現解析


ここでは、mock群とinf群それぞれtriplicateで、data2の列はmock-infの順に並んでいる


```
#group データの作成
group <- data.frame(con = factor(c("mock","mock","mock","inf","inf","inf")))

#正規化
dds <- DESeqDataSetFromMatrix(countData = data2, colData = group, design = ~ con)
dds <- DESeq(dds)
res <- results(dds)
result <- as.data.frame(res)
```

これでresultにDESeq2による正規化後、各遺伝子におけるmock群とinf群の発現変動比やpadjが算出される


## 注意点

* 低発現量遺伝子の扱い

著しく発現量が低い遺伝子については正規化の邪魔になるらしいので除く必要があるが、どのくらいのしきい値なのかはデータ次第?


