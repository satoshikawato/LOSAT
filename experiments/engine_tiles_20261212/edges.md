# 異なる配列長と境界条件での照合

全14件・合計3,510行で、NCBI 1スレッド・dev 4スレッド・変更版1および4スレッドの終了コード、行数、出力のSHA-256が一致した。速度の集計には含めていない。

BLASTN の短い語、配列長のばらつき、曖昧文字、逆鎖、部分的に同じ配列、重複ヒット、翻訳結果のページ境界を含める。TBLASTN には570件のクエリと1,065件のDBを使い、DBの0始まりの位置31・32、511・512、1,023・1,024に同一配列を配置した。

出力列は `qseqid sseqid qstart qend sstart send score evalue bitscore frames btop`。結果の並べ替えや数値の丸めはしていない。

|検索と入力（共通引数を省略）|行数|一致|
|---|---:|:---:|
|`blastn -task blastn -query dna.fa -db direct`|190|○|
|`blastn -task megablast -query dna.fa -db direct`|190|○|
|`blastn -task blastn-short -query short.fa -db direct`|190|○|
|`blastn -task blastn-short -word_size 6 -query short.fa -db direct`|190|○|
|`blastn -task blastn-short -word_size 8 -query short.fa -db direct`|190|○|
|`blastn -task blastn-short -reward 2 -penalty -3 -gapopen 5 -gapextend 2 -query short.fa -db direct`|156|○|
|`blastp -task blastp-short -query peptides.fa -db ref`|128|○|
|`blastx -task blastx-fast -query x.fa -db ref`|54|○|
|`blastx -task blastx-fast -strand minus -query x.fa -db ref`|24|○|
|`tblastn -query aa.fa -db translated`|601|○|
|`tblastn -task tblastn-fast -query aa.fa -db translated`|600|○|
|`tblastx -query x.fa -db translated`|611|○|
|`tblastx -strand plus -query x.fa -db translated`|294|○|
|`psiblast -num_iterations 3 -query iter.fa -db ref`|92|○|

[実行ログ](https://github.com/satoshikawato/LOSAT/actions/runs/48932222514/job/150497009379) ・ [照合値](edge-results.json) ・ [入力生成と照合コード](edges.py)
