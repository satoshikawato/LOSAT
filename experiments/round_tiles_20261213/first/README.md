# LOSAT　TBLASTXのシード走査とPSI-BLASTの反復処理　2026年12月13日

合成入力の両規模で、NCBI BLAST+ 2.17.0+ との出力一致、2倍以上の速度、ピークRSS削減の3条件を同時に満たしたのは **11/17タスク**。同じマシンで再計測した前回版は9/17、devは5/17。ゼブラフィッシュの実配列では6/8条件で3条件を満たした。

[実装](https://github.com/satoshikawato/LOSAT/tree/8bc6be417da9c9fe77855fbd4f25b00ee4370983/LOSAT/src) ・ [測定ジョブ](https://github.com/satoshikawato/LOSAT/actions/runs/49080952189) ・ [全件の集計表](tasks.tsv) ・ [検算コード](audit.py)

|入力|出力一致|ピークRSS低下|匿名メモリ低下|3条件達成|範囲全体で達成|前回版の3条件達成|devの3条件達成|
|---|---:|---:|---:|---:|---:|---:|---:|
|[合成 A](main.md)|17/17|17/17|12/17|14/17|10/17|12/17|6/17|
|[合成 B](large.md)|17/17|17/17|13/17|11/17|10/17|11/17|5/17|
|[実配列](fish.md)|8/8|8/8|8/8|6/8|6/8|6/8|5/8|
|[多様なスコア行](diverse.md)|2/2|2/2|2/2|0/2|0/2|0/2|0/2|

両規模で達成したタスクはMegaBLAST、DC-MegaBLAST、BLASTN-short、RMBlastN、BLASTP、BLASTP-fast、BLASTP-short、BLASTX、BLASTX-fast、TBLASTN-fast、RPSTBLASTN。測定範囲全体でも両規模で達成したのはMegaBLAST、DC-MegaBLAST、BLASTN-short、RMBlastN、BLASTP-fast、BLASTX、BLASTX-fast、TBLASTN-fast。

前回版と今回版で両規模にわたる達成状況が異なったタスクを同じジョブで比較すると、今回のみ達成はBLASTP-short、RPSTBLASTN、前回のみ達成は該当なし。前回の別マシンの集計とは区別する。

## TBLASTXとPSI-BLAST

時間は秒、ピークRSSはMiBで、各値は3回の中央値。最終列はNCBIの半分の所要時間に届くまでに必要な短縮率。

|タスク|入力|NCBI|前回|今回|前回比|NCBI比|RSS NCBI→今回|追加短縮率|
|---|---|---:|---:|---:|---:|---:|---:|---:|
|TBLASTX|合成A|2.185|1.490|1.611|0.925×|1.356×|31.4 → 24.5|32.2%|
|TBLASTX|合成B|45.709|35.677|37.929|0.941×|1.205×|37.6 → 30.1|39.7%|
|TBLASTX|実配列|30.783|16.604|17.823|0.932×|1.727×|166.0 → 55.5|13.6%|
|PSI-BLAST|合成A|27.282|16.796|14.871|1.130×|1.835×|31.3 → 27.3|8.3%|
|PSI-BLAST|合成B|49.933|32.750|29.179|1.122×|1.711×|33.3 → 27.6|14.4%|
|PSI-BLAST|実配列|32.404|27.597|27.732|0.995×|1.168×|88.9 → 29.6|41.6%|

## 全17タスク

速度比は大きいほど速い。対前回は同一ジョブの前回版の所要時間を今回版で割った値。◎は3回の範囲全体で達成、○は中央値で達成、×は未達。A・Bの各表には全実行時間・メモリの中央値と最小値・最大値がある。

|タスク|A 対NCBI|B 対NCBI|B 対前回|B 対dev|B 時間 NCBI→今回（秒）|B RSS NCBI→今回（MiB）|
|---|---:|---:|---:|---:|---:|---:|
|MegaBLAST|◎ 2.726×|◎ 2.794×|1.200×|1.236×|6.19 → 2.22|888.81 → 113.27|
|BLASTN|○ 2.101×|× 1.956×|1.048×|1.265×|11.68 → 5.97|115.33 → 39.14|
|DC-MegaBLAST|◎ 2.561×|◎ 2.921×|1.000×|2.071×|23.80 → 8.15|714.83 → 101.07|
|BLASTN-short|◎ 3.119×|◎ 2.772×|1.004×|2.551×|26.74 → 9.65|2860.86 → 56.52|
|RMBlastN|◎ 2.145×|◎ 2.034×|0.995×|1.870×|41.76 → 20.53|56.56 → 21.25|
|BLASTP|○ 2.095×|◎ 2.326×|0.998×|0.995×|79.11 → 34.01|59.78 → 38.84|
|BLASTP-fast|◎ 3.943×|◎ 3.911×|1.001×|0.985×|46.31 → 11.84|189.08 → 75.01|
|BLASTP-short|○ 2.254×|◎ 2.241×|1.004×|1.113×|23.67 → 10.56|74.59 → 48.05|
|BLASTX|◎ 2.210×|◎ 2.326×|1.002×|1.011×|64.22 → 27.61|42.14 → 29.14|
|BLASTX-fast|◎ 3.587×|◎ 2.174×|1.013×|1.249×|29.24 → 13.45|177.42 → 33.12|
|TBLASTN|× 1.889×|× 1.933×|0.929×|0.951×|22.52 → 11.65|50.53 → 33.04|
|TBLASTN-fast|◎ 2.304×|◎ 2.608×|1.027×|1.378×|13.16 → 5.05|179.75 → 140.75|
|TBLASTX|× 1.356×|× 1.205×|0.941×|1.036×|45.71 → 37.93|37.55 → 30.09|
|PSI-BLAST|× 1.835×|× 1.711×|1.122×|1.203×|49.93 → 29.18|33.30 → 27.59|
|DELTA-BLAST|◎ 2.115×|× 1.924×|1.003×|1.532×|45.15 → 23.46|512.07 → 500.72|
|RPS-BLAST|○ 2.045×|× 1.919×|1.064×|1.428×|58.27 → 30.36|776.71 → 202.72|
|RPSTBLASTN|◎ 2.551×|○ 2.068×|1.078×|1.335×|42.25 → 20.44|776.07 → 196.08|

## 実配列と追加対照

|タスク|出力行|対NCBI|対前回|時間 NCBI→今回（秒）|RSS NCBI→今回（MiB）|
|---|---:|---:|---:|---:|---:|
|MegaBLAST|417,858|◎ 2.924×|1.009×|15.36 → 5.25|2923.12 → 242.96|
|BLASTN|267,720|◎ 4.145×|0.998×|24.29 → 5.86|490.50 → 91.52|
|BLASTN-short|68,593|◎ 3.104×|1.004×|31.33 → 10.09|307.91 → 53.32|
|BLASTP|50,373|◎ 3.163×|0.998×|29.50 → 9.33|118.54 → 44.09|
|BLASTP-short|139,274|◎ 2.751×|0.999×|24.16 → 8.78|182.98 → 72.79|
|TBLASTN|19,087|◎ 2.093×|0.904×|21.36 → 10.20|194.82 → 40.41|
|TBLASTX|70,886|× 1.727×|0.932×|30.78 → 17.82|166.05 → 55.50|
|PSI-BLAST|76,473|× 1.168×|0.995×|32.40 → 27.73|88.91 → 29.57|
|RPS-BLAST|769|× 1.546×|1.052×|66.66 → 43.12|764.52 → 233.40|
|RPSTBLASTN|256|× 1.840×|1.261×|39.78 → 21.63|760.64 → 223.81|

末尾のRPS・RPSTは、合成Bのスコア行の種類を増やした追加対照である。実配列の8条件には含めていない。

## 前回版と比較した変化

- 合成Aで3回とも前回版の最短時間を下回ったのはBLASTN-short、BLASTP-fast、BLASTX-fast、PSI-BLAST、RPS-BLAST。逆に3回とも前回版の最長時間を上回ったのはTBLASTX。
- 合成Bで3回とも前回版の最短時間を下回ったのはMegaBLAST、BLASTN、BLASTP-short、BLASTX-fast、TBLASTN-fast、PSI-BLAST、RPSTBLASTN。逆に3回とも前回版の最長時間を上回ったのはTBLASTN、TBLASTX。
- 実配列で3回とも前回版の最短時間を下回ったのはMegaBLAST。逆に3回とも前回版の最長時間を上回ったのはTBLASTN、TBLASTX、PSI-BLAST。
- 追加対照で3回とも前回版の最短時間を下回ったのはRPS-BLAST、RPSTBLASTN。逆に3回とも前回版の最長時間を上回ったのは該当なし。

## CPU時間と経過時間の内訳

1検索あたりのCPU時間は全スレッドのユーザー時間とシステム時間の合計。平均使用コア数は各回のCPU時間を経過時間で割った値の中央値。4コアの実行枠をすべて使っても現在のCPU時間のまま2倍に届かないケースでは、計算量かCPU上での処理コストを下げる必要がある。

|タスク|入力|CPU秒 前回→今回|平均使用コア数 前回→今回|2倍達成の上限秒数|今回の経過秒|CPU秒の削減が最低限必要な割合¹|
|---|---|---:|---:|---:|---:|---:|
|TBLASTX|合成A|5.63 → 6.05|3.78 → 3.75|1.092|1.611|27.7%|
|TBLASTX|合成B|137.75 → 146.76|3.86 → 3.87|22.854|37.929|37.7%|
|TBLASTX|実配列|65.54 → 70.23|3.95 → 3.94|15.391|17.823|12.3%|
|PSI-BLAST|合成A|61.50 → 56.30|3.66 → 3.78|13.641|14.871|3.1%|
|PSI-BLAST|合成B|121.96 → 111.75|3.73 → 3.83|24.966|29.179|10.6%|
|PSI-BLAST|実配列|71.45 → 71.41|2.59 → 2.57|16.202|27.732|9.2%|

¹ CPU時間の中央値を用いた目安。4 vCPUを完全に使えると仮定し、所要時間の上限の4倍と現在のCPU時間を比べた。0%でも直列処理、待機、負荷の偏りがあるので目標に届く保証はない。特定の関数の処理時間を計測した値ではない。

## メモリと追加の入力形式

- 合成Aで、NCBI以上のピークRSSを示したタスクは該当なし。サンプリングした匿名メモリが下がらなかったのはBLASTP-short、BLASTX、TBLASTN、TBLASTX、PSI-BLAST。両メモリ指標が低下し、出力一致と2倍以上の速度も満たしたのは12/17。
- 合成Bで、NCBI以上のピークRSSを示したタスクは該当なし。サンプリングした匿名メモリが下がらなかったのはBLASTP-short、BLASTX、TBLASTX、PSI-BLAST。両メモリ指標が低下し、出力一致と2倍以上の速度も満たしたのは9/17。
- 実配列で、NCBI以上のピークRSSを示したタスクは該当なし。サンプリングした匿名メモリが下がらなかったのは該当なし。両メモリ指標が低下し、出力一致と2倍以上の速度も満たしたのは6/8。

入力方式を変えた4条件は、通常の17タスクと分けて集計した。個々の実行時間とメモリの範囲は[合成Aの末尾](main.md)に記録した。

|追加条件|出力行数|一致|速度比|ピークRSS NCBI→今回（MiB）|
|---|---:|---|---:|---:|
|PHI-BLAST|98|一致|1.285×|29.1 → 20.1|
|PSI-BLAST 入力PSSM|1|一致|1.454×|31.5 → 19.3|
|PSI-BLAST 入力MSA|1|一致|3.991×|36.2 → 19.3|
|TBLASTN 入力PSSM|1|一致|1.521×|28.6 → 19.3|

## この版での判断

PSI-BLASTは合成Aで実行時間を11.5%、Bで10.9%短縮した。BでのピークRSSは前回の23.9 MiBから27.6 MiBに増えたものの、NCBIの33.3 MiBを下回った。実配列ではCPU時間、経過時間ともにほぼ変わらず、平均使用コア数は2.57だった。

TBLASTXはAで8.2%、Bで6.3%、実配列で7.3%遅くなった。BではCPU時間も137.75秒から146.76秒に増えた。TBLASTNもBで7.7%、実配列で約11%遅くなった。このため[修正版](../README.md)ではTBLASTXのデータ配置、PSIの再アラインメントと並行処理を変更し、TBLASTNは従来の処理に戻した。

## 検索エンジンの変更

[前回の報告コミット](https://github.com/satoshikawato/LOSAT/tree/ccecd0f630bf98c9348d0b83be37d7383161be0c)から分岐した。[前回の実行版からの差分](https://github.com/satoshikawato/LOSAT/compare/f93ab2318ac9d138a25101823ac0dfe571c36914...9e47ff8af98f961f0bb37f1ec364d5ca024f8781)はRustの36ファイル。[devからの累積差分](https://github.com/satoshikawato/LOSAT/compare/b86a9f5e6cc8a45364b72d080e2947888c995a67...9e47ff8af98f961f0bb37f1ec364d5ca024f8781)はRustの73ファイル。検索時にNCBIの実行ファイルを呼ぶ処理やAVX-512を必要とする処理は加えていない。

### TBLASTX

[シード走査](https://github.com/satoshikawato/LOSAT/blob/9e47ff8af98f961f0bb37f1ec364d5ca024f8781/LOSAT/src/algorithm/tblastx/x_tbx_word_start.rs)で、同じ3残基語に対応する異なる対角線4本を一度に更新する。各対角線の状態を16ビットで保持し、64ビットの整数演算で範囲内かを判定する。伸長する候補は元の列挙順で取り出し、次の語に進む前に処理する。同じ位置が重複する表や16ビットに収まらない条件では[従来の処理](https://github.com/satoshikawato/LOSAT/blob/9e47ff8af98f961f0bb37f1ec364d5ca024f8781/LOSAT/src/algorithm/tblastx/x_tbx_hitbf.rs)を使う。

BLOSUM62では、3残基語の得点から順方向の最良位置と逆方向の初期状態を確定できる。得点が−4〜11で合計が2以上の組合せは252通りの状態に集約でき、候補のたびに同じ語を読み直す処理を省いた。表の範囲を外れる語やX-dropが9〜127を外れる場合などは通常の伸長を使う。対応する表では出現位置ごとに1バイト、クエリの相対位置ごとに1バイトを追加する。構築時には重複検査に相対位置ごとにさらに2バイトを使う。

### PSI-BLAST

- [反復処理](https://github.com/satoshikawato/LOSAT/blob/9e47ff8af98f961f0bb37f1ec364d5ca024f8781/LOSAT/src/algorithm/blastp/blast_engine/psi_round/joined.rs)は、先頭のクエリを単独で処理し、以降は最大2件が同じスレッドプールを共有する。反復ごとの待ち合わせをなくし、片方の再計算中にもう片方がDBを走査できる。採用するヒット、PSSM、収束判定はクエリごとに保持する。2件分の出力を入力順に渡してから次の組へ進む。
- この並行処理の対象は、通常の連番IDを持つDB、複数反復、独立したFASTAクエリ、標準の出力形式6などの条件を満たす検索。出力が1件あたり256 KiBまたは操作記録の上限を超えた場合やエラーが起きた場合は、未出力の該当クエリから通常処理でやり直す。出力ファイルを共有する処理や入力PSSMなどは従来の経路を保つ。
- [初回の通常検索](https://github.com/satoshikawato/LOSAT/blob/9e47ff8af98f961f0bb37f1ec364d5ca024f8781/LOSAT/src/algorithm/blastp/blast_engine/prelim_kernel.rs)でも、条件を満たす3残基語を[位置特異的検索の表](https://github.com/satoshikawato/LOSAT/blob/9e47ff8af98f961f0bb37f1ec364d5ca024f8781/LOSAT/src/algorithm/pssm_search/prelim.rs)で扱えるようにした。短い位置列を1語に格納し、収まらないリストは元の表から全件読む。
- [組成補正](https://github.com/satoshikawato/LOSAT/blob/9e47ff8af98f961f0bb37f1ec364d5ca024f8781/LOSAT/src/core/composition_adjustment/compo_scale.rs)では反復内で不変な得点範囲と対数を再利用する。対数表は1 MiBが上限。[行列の倍率調整](https://github.com/satoshikawato/LOSAT/blob/9e47ff8af98f961f0bb37f1ec364d5ca024f8781/LOSAT/src/core/psi/stages.rs)では、分布の範囲・平均・各確率の全ビットが一致した場合に統計量を再利用する。直近の異なる2分布だけを保存し、倍率ごとの丸め、得点の検証、加算順を保つ。

### その他のタスク

|タスク|変更と適用範囲|
|---|---|
|[BLASTN・MegaBLAST](https://github.com/satoshikawato/LOSAT/blob/9e47ff8af98f961f0bb37f1ec364d5ca024f8781/LOSAT/src/algorithm/blastn/x_dc_csr.rs)|11・12塩基語の検索表で、圧縮した語の順位計算と位置列の展開を分けた。4塩基の両端の照合から必要な長さに届かないと証明できる候補を除外する。|
|[BLASTX-fast・TBLASTN-fast](https://github.com/satoshikawato/LOSAT/blob/9e47ff8af98f961f0bb37f1ec364d5ca024f8781/LOSAT/src/algorithm/tblastx/lookup/x_clut_direct.rs)|AVX2とPOPCNTに対応する環境で、対象となる5残基語を8件並列で計算する。20ビットの表位置と12ビットのブロック内位置をまとめた。|
|[TBLASTN](https://github.com/satoshikawato/LOSAT/blob/9e47ff8af98f961f0bb37f1ec364d5ca024f8781/LOSAT/src/algorithm/tblastn/search_init.rs)|標準の3残基語のうち対象になる密な表で、BLASTPのAVX2対角判定を共用する。中間ヒット列への書き出しを省く。|
|[RPS-BLAST・RPSTBLASTN](https://github.com/satoshikawato/LOSAT/blob/9e47ff8af98f961f0bb37f1ec364d5ca024f8781/LOSAT/src/algorithm/rps_search/score_rows.rs)|全値を16ビットで正確に表せる場合に得点表を圧縮する。加算は32ビットのまま。補助表は対象ボリュームごとに最大48 MiBを追加し得る。DELTAにはこの表を使わない。|

複数の変更を合わせた実験で、変更ごとの寄与は分離していない。製品版への採用、切替機構の登録、全プラットフォームでの検証は別途必要になる。

## 測定条件と解釈

- Linux x86-64 の4 vCPUで、NCBI BLAST+ 2.17.0+、dev、前回版、今回版を同一ジョブ内で直列実行した。タスク間ではCPUが異なる場合があり、各表の末尾に記録した。Rust 1.92.0、通常の release プロファイルを使用。NCBIの配布物の検証方法は[前回と同じ](../../joined_scans_20261212/oracle.sh)。
- 同一の事前構築済みDBを使う。DB作成時間は検索時間から除外した。各版で1回のウォームアップと3回の本計測を行った。測定記録のN、D、P、LはそれぞれNCBI、dev、前回、今回を示す。計時順はNDPL、LPND、PLDN。起動からファイル出力を含むプロセス終了までを測った。
- 4スレッドを指定し、標準の表形式（outfmt 6）、E-value 0.001で比較した。通常入力のPSIとDELTAは3反復を指定。別にNCBI 1スレッドを1回実行した。出力の行数、バイト数、SHA-256で全行の順序を含めて照合し、並べ替えや数値丸めを行っていない。標準エラーは別に記録した。その他の出力形式の互換性は判定していない。
- 速度比は比較元の経過時間の中央値を今回版の中央値で割った値。ピークRSSは Linux の wait4 で取得した。3条件はNCBI 1・4スレッドとの出力一致、2倍以上の速度、ピークRSS中央値がNCBI未満。厳しい判定ではNCBIの最小時間と今回版の最大時間、NCBIの最小RSSと今回版の最大RSSで比較した。範囲は信頼区間ではない。
- RSSにはファイル由来のページも含む。匿名メモリとファイル由来の常駐量は約2 msごとのサンプリング値で、同時刻の最大値とは限らない。短いピークを見逃す可能性がある。小規模な測定では呼び出し元のメモリがRSSの下限になることもある。
- [合成入力](../../joined_scans_20261212/inputs.py)は前回と同じ固定シード。Bは全17タスクでAよりクエリと主DBの件数・総長が大きい。DELTAの補助DBは6,400件に固定した。RPS用の[合成プロファイル](../../joined_scans_20261212/profile_inputs.py)は実際のCDDとは異なる。
- [実配列の抽出](../reference.py)には Ensembl release 113 のゼブラフィッシュ GRCz11 の[タンパク質](https://ftp.ensembl.org/pub/release-113/fasta/danio_rerio/pep/)と[cDNA](https://ftp.ensembl.org/pub/release-113/fasta/danio_rerio/cdna/)を使った。DBには全レコードを収録し、識別子を連番に置き換えた。クエリは必要長を満たすレコードから固定シードで抽出した一定長の連続区間。TBLASTNはタンパク質断片とcDNA、他は同じ集合からの検索。異種間の検索、巨大な単一配列、core_ntやUniRef50のI/Oは再現していない。

## 検証記録

- [ネイティブのビルドとテスト](https://github.com/satoshikawato/LOSAT/actions/runs/49079211688)で全機能を有効にしたライブラリテスト6,371件が成功。失敗0件、無視指定28件。同じ実行の整形検査はRPS単体テストの改行1か所で失敗した。そのアサーションだけを整形した[修正版](https://github.com/satoshikawato/LOSAT/commit/9e47ff8af98f961f0bb37f1ec364d5ca024f8781)で[WASIコンパイル、全ターゲット・全機能のClippy、整形検査](https://github.com/satoshikawato/LOSAT/actions/runs/49079611761)を再実行して通過した。リリースビルドの検索コードに差分はない。
- [リポジトリ全体の検査とWASI試験](https://github.com/satoshikawato/LOSAT/actions/runs/49079223801)で、プログラム間の依存、ソースの引用、浮動小数点の扱いなどを確認。引用の指摘は0件。NCBIの参照用ミラーの指定コミットを直接取得できなかったため、実装の照合には[NCBI公開ソース](https://github.com/ncbi/ncbi-cxx-toolkit-public/tree/af393bc9ff24bdd0ac77a8d88a8adf66c887cacb/src/algo/blast/core)とリポジトリの行番号表を使った。ソースツリー全体の同一性は未確認。
- [ネイティブ境界試験](edge.json)は18条件、4,132行。NCBI 1スレッド、dev 4スレッド、今回版1・4スレッドで一致。[シリアルWASI](wasi.json)は7条件、1,263行すべてでNCBI 1スレッドに一致。WASIには開発用プロファイルで最適化レベル1を指定し、性能値には含めていない。WASIの全タスクとマルチスレッド版、他OS、全結合テストは対象外。
- [反復と翻訳の追加試験](rounds.py)では、NCBIの1・4スレッド、前回版4スレッド、今回版1・2・4スレッドを比較した。反復上限2〜5、ヒットのないクエリ、単一クエリ出力270,400バイト、TBLASTXの逆鎖と遺伝暗号表4など計8条件19,461行。結果は[edge.json](edge.json)の `round` に収録。これらは速度の集計に含めていない。
- 今回版のLinux実行ファイルのSHA-256は `d7c6e9045cb199e5dfeea69bbff5df94f1dd6844f8dee30e4032ea1154a3fff5`。[比較バイナリと実配列の検証](https://github.com/satoshikawato/LOSAT/actions/runs/49073503841)からdevと配列データを、[前回のリリースビルド](https://github.com/satoshikawato/LOSAT/actions/runs/49073855700)から前回版を取得し、ハッシュを照合した。
- 同じ条件の4実装の実行記録を[合成A・追加形式](main.json)、[合成B](large.json)、[実配列](fish.json)、[多様なスコア行](diverse.json)に収めた。各ジョブの `raw` はウォームアップ4回、本計測12回、NCBIだけの1スレッド照合1回。計48条件で816プロセス。診断メッセージはSHA-256を別に記録した。

## 再現方法

この実験ブランチを履歴ごと取得し、本ディレクトリから `python3 audit.py` を実行すると記録を検算し、MarkdownとTSVを再生成できる。TSVの所要時間とCPU時間は秒、メモリはKiB。前回の測定値の読み込みは配列と実行ファイルのハッシュ、NCBI 1スレッド出力の一致を調べるために限る。

再計測はLinux、Python 3.11以上、Rust 1.92.0をインストールしたrustup、PATH上のNCBI BLAST+ 2.17.0+を使う。各コマンドに新規の作業ディレクトリを指定する。[reproduce.sh](reproduce.sh)は3つのコミットを個別に展開してビルドする。実配列を選択したときはEnsemblから取得し、SHA-256を確認する。

```bash
bash reproduce.sh tx /tmp/losat-tx-b large
bash reproduce.sh psi /tmp/losat-psi-a main
bash reproduce.sh psi /tmp/losat-psi-fish fish
bash reproduce.sh rps /tmp/losat-rps-wide diverse
```

- 合成Aでは `mega nucl dc short rm p pf ps x xf tn tf tx psi delta profiles extra`、合成Bでは `extra` を外し `profiles` を `rps` と `rpst` に分ける。実配列では `mega nucl short p ps tn tx psi` を使う。各コマンドの引数は[run.py](../run.py)に記載した。
- [ビルド時](https://github.com/satoshikawato/LOSAT/blob/8bc6be417da9c9fe77855fbd4f25b00ee4370983/.github/workflows/experimental-round-tiles.yml)と[比較時](https://github.com/satoshikawato/LOSAT/blob/27d59a40262aaf124df8c8025bde1d8909165df2/.github/workflows/experimental-round-tiles.yml)の実行設定をコミットで固定した。実験専用の自動実行設定は計測後に除去した。
- 変更を確認するには次のコマンドでRustソースだけを抽出できる。devからの差分を逆適用・再適用し、全変更ファイルのGitオブジェクトIDを照合した。

```bash
git diff --full-index b86a9f5e6cc8a45364b72d080e2947888c995a67 9e47ff8af98f961f0bb37f1ec364d5ca024f8781 -- LOSAT/src > round-tiles.patch
git diff --full-index f93ab2318ac9d138a25101823ac0dfe571c36914 9e47ff8af98f961f0bb37f1ec364d5ca024f8781 -- LOSAT/src > round-tiles-increment.patch
```
