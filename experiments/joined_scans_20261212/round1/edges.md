# 異なる配列長と境界条件での照合

全18件・合計4,132行で、NCBI 1スレッド・dev 4スレッド・変更版1および4スレッドの終了コード、行数、出力のSHA-256が一致した。速度の集計には含めていない。

BLASTN の短い語、配列長のばらつき、曖昧文字、逆鎖、部分的に同じ配列、重複ヒット、翻訳結果のページ境界を含める。TBLASTN には570件のクエリと1,065件のDBを使い、DBの0始まりの位置31・32、511・512、1,023・1,024に同一配列を配置した。

joined と joined4 は37件の長さが異なるクエリで標準の outfmt 6 を使用。ほかの条件の出力列は `qseqid sseqid qstart qend sstart send score evalue bitscore frames btop`。結果の並べ替えや数値の丸めはしていない。

|ケース|検索と入力（共通引数を省略）|行数|一致|
|---|---|---:|:---:|
|dc|`blastn -task dc-megablast -query dna.fa -db direct`|190|○|
|rm|`blastn -task rmblastn -query dna.fa -db direct`|190|○|
|n|`blastn -task blastn -query dna.fa -db direct`|190|○|
|m|`blastn -task megablast -query dna.fa -db direct`|190|○|
|s|`blastn -task blastn-short -query short.fa -db direct`|190|○|
|s6|`blastn -task blastn-short -word_size 6 -query short.fa -db direct`|190|○|
|s8|`blastn -task blastn-short -word_size 8 -query short.fa -db direct`|190|○|
|s_custom|`blastn -task blastn-short -reward 2 -penalty -3 -gapopen 5 -gapextend 2 -query short.fa -db direct`|156|○|
|ps|`blastp -task blastp-short -query peptides.fa -db ref`|128|○|
|xf|`blastx -task blastx-fast -query x.fa -db ref`|54|○|
|xf_minus|`blastx -task blastx-fast -strand minus -query x.fa -db ref`|24|○|
|tn|`tblastn -query aa.fa -db translated`|601|○|
|tf|`tblastn -task tblastn-fast -query aa.fa -db translated`|600|○|
|tx|`tblastx -query x.fa -db translated`|611|○|
|tx_plus|`tblastx -strand plus -query x.fa -db translated`|294|○|
|joined|`psiblast -num_iterations 3 -query unequal.fa -db ref`|120|○|
|joined4|`psiblast -num_iterations 4 -query unequal.fa -db ref -comp_based_stats 0`|122|○|
|psi|`psiblast -num_iterations 3 -query iter.fa -db ref`|92|○|

[実行ログ](https://github.com/satoshikawato/LOSAT/actions/runs/48938329796/job/150516961289) ・ [照合値](edge-results.json) ・ [入力生成と照合コード](../edges.py)
