## 流れ

1. DESeq2の結果から、しきい値をしいて発現変動遺伝子(DEGs)のgene IDを取り出す

1. GO解析用にgene IDの小数点以下を削る

1. clusterprofilerで解析、プロットする


***

## データ

[これのresultファイルから](https://github.com/te-tuyama/R_analysis/wiki/%E3%83%AA%E3%83%BC%E3%83%89%E3%82%AB%E3%82%A6%E3%83%B3%E3%83%88%E2%86%92DESeq2%E3%81%AB%E3%82%88%E3%82%8B%E6%AD%A3%E8%A6%8F%E5%8C%96%E5%87%A6%E7%90%86)


## パッケージ

* clusterprofiler(4.4.1)

* org.Hs.eg.db(3.15.0)

↑ヒトのアノテーションデータベース。他の生物は別。　e.g.ウシ : org.Bt.eg.db

## 実行

・ここではしきい値に log2Foldchange > 1, padj < 0.05 を用いる。

```
#データフレームに変換
result <- as.data.frame(res)

#行名を一列目に
result <- rownames_to_column(result)

#DEG抽出
DEGlist <- result %>%
  filter(padj < 0.05 & log2FoldChange > 1)
```

* DEGsのリストができるので保存しておく。


***


* GO解析にはgene IDのみを用いるので、それ以外を削除して書き出す

```
#1列目のみ
DEGid <- DEGlist %>%
  select(1)

#書き出す(列名や行名は不要なので削る)
write.table(DEGid, "./DEGid.csv", sep = ",",row.names = FALSE,col.names=FALSE)
```

* DEGのgene IDのみが書かれたファイルができる。

***


* gene IDの小数点以下は不要なので削る。(featurecountsは遺伝子ごとのカウントなので削っても問題ない)

* 一つずつ消していっても良いですが面倒くさいのでコマンドで。

* このコマンドはRではなくターミナルで行う。ここではubuntuで実行している。(遺伝研スパコンでもいける)

```
 cat DEGid.csv | awk -F '\.' '{print$1}' > DEGid_trim.csv
```

* 小数点以下が削られたファイルができる。


***

* ファイルを取り込んでGO解析する

* 今回はENSEMBL gene IDなので keyType = "ENSEMBL"

* cutoff値を設定。ont = BP とすればBP(biological process)のみの結果が出てくる。

```
library(clusterProfiler)
library(org.Hs.eg.db)
list <- read.csv("./DEGid_trim.csv", header = 0)
ego <- enrichGO(gene = list$V1, 
                OrgDb= org.Hs.eg.db,
                keyType = "ENSEMBL",
                ont = "ALL",  
                pvalueCutoff = 0.01, qvalueCutoff = 0.05,
                readable = TRUE)
```


***


* 結果をプロットする。

```
#dotplot
clusterProfiler::dotplot(ego)
```

画像が出力される。

***


他にもいろんなプロットができる。

[マニュアル](https://yulab-smu.top/biomedical-knowledge-mining-book/index.html)