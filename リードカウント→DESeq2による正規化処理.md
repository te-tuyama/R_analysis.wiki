## データ

・行に配列名、各列にサンプルごとのリード数が書かれたファイル


[例](https://github.com/te-tuyama/supercomputer/wiki/FeatureCounts%E3%81%AB%E3%82%88%E3%82%8B%E3%83%AA%E3%83%BC%E3%83%89%E6%95%B0%E3%81%AE%E3%82%AB%E3%82%A6%E3%83%B3%E3%83%88)



## パッケージ

・DESeq2(1.36.0)

・tidyverse(1.3.1)

## 実行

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
#group
group <- data.frame(con = factor(c("mock","mock","mock","inf","inf","inf")))

#正規化
dds <- DESeqDataSetFromMatrix(countData = data2, colData = group, design = ~ con)
dds <- DESeq(dds)
res <- results(dds)
result <- as.data.frame(res)
```

これでresultにDESeq2による正規化後、各遺伝子におけるmock群とinf群の発現変動比やpadjが算出される


![image](https://user-images.githubusercontent.com/66586471/218946966-f310b777-d117-4ce1-a7e6-7951596f679e.png)


## 注意点

* 低発現量遺伝子の扱い

著しく発現量が低い遺伝子については正規化の邪魔になるらしいので除く必要があるが、具体的に何リード以下を除くのかは分からない。


