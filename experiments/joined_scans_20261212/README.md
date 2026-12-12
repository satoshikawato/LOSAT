# LOSAT 大規模検索の実装と比較

**最終版は、大小2規模の各17タスクでNCBIと出力が一致し、ピークRSSの中央値もすべて下回った。2倍以上の速度を含む3条件を満たしたのは各10件、両規模に共通するのは7件。全モード2倍の目標には届かなかった。**

2026年12月12日、Linux x86-64、4 vCPU、NCBI BLAST+ 2.17.0+。同じ [dev b86a9f5](https://github.com/satoshikawato/LOSAT/tree/b86a9f5e6cc8a45364b72d080e2947888c995a67) を基準とした。[計測した実装](https://github.com/satoshikawato/LOSAT/tree/d887b57a85d9ea3a0a70398603c2fba583ba6121/LOSAT/src/algorithm) ・ [変更差分](https://github.com/satoshikawato/LOSAT/compare/b86a9f5e6cc8a45364b72d080e2947888c995a67...d887b57a85d9ea3a0a70398603c2fba583ba6121) ・ [最終計測37ジョブ](https://github.com/satoshikawato/LOSAT/actions/runs/48941100571) ・ [タスク別TSV](tasks.tsv)

|固定シードの合成入力|NCBI 1・4スレッドと一致|ピークRSS削減|3条件達成|最も厳しい時間・RSSの組合せでも達成|同じジョブのdevが3条件達成|
|---|---:|---:|---:|---:|---:|
|[A](A.md)|17/17|17/17|10/17|8/17|5/17|
|[B](B.md)|17/17|17/17|10/17|8/17|4/17|

各タスクでBはAよりクエリと主DBの件数、総長ともに大きい。Bはクエリ192〜48,000件、主DB 12,800〜600,000件で、最大の塩基配列DBは2億8,800万塩基。長さ・件数は各表に記載した。合成配列を使った試験で、実際のcore_nt、UniRef50、CDDや任意の入力についての保証はない。

- 両規模で3条件を満たしたのは **DC-MegaBLAST、RMBlastN、BLASTP、BLASTP-fast、BLASTX、BLASTX-fast、TBLASTN-fast**。全測定範囲で両規模とも達成したのは、このうちTBLASTN-fastを除く6件。
- Bで新たに3条件を満たしたのは、同じジョブのdevと比べてDC-MegaBLAST、RMBlastN、BLASTX-fast、TBLASTN、TBLASTN-fast、RPSTBLASTNの6件。BのDC-MegaBLASTはdev比2.085倍、RMBlastNは1.841倍、TBLASTN-fastは1.497倍。BLASTP-fastのNCBI比4.190倍は主に既存実装の性能で、dev比は1.004倍。
- Bの通常のTBLASTNはdevの102.5 MiBから33.8 MiBに減った。時間はdevより約0.5%長い。NCBI比は中央値で2.003倍、全範囲では1.985倍。AのBLASTNは2.000372倍、MegaBLASTは1.999305倍。表示を丸める前に判定した。CPUや負荷が異なる環境で再現できる余裕は小さい。
- BのピークRSS削減率は2.19%（DELTA）〜98.02%（BLASTN-short）。DELTAはdev比で高速化し、ピークRSSはdevの446.4 MiBから500.9 MiBに増えた。NCBIは512.1 MiB。メモリの比較はファイル由来の常駐量も含む。
- 追加の入力形式4件、スコア行の多様性を高めたRPS系2件も出力一致。計40条件・520プロセスを記録した。1条件ごとに標準出力のハッシュ、バイト数、行数と、別記録の標準エラーのハッシュも全実行で照合した。これとは別に[境界試験18件、計4,132行](edges.md)で標準出力が一致した。

## 全タスクの比較

速度比は比較元の実時間の中央値を変更版の中央値で割った値。1を上回るほど変更版が速い。◎ は全測定範囲、○ は中央値で3条件を達成、× は未達。絶対時間、RSS、匿名メモリ、ファイル由来の常駐量の最小値・最大値を [A](A.md) と [B](B.md) に収録した。

|検索|A 速度比|B 速度比|B NCBI 秒|B 変更版 秒|B NCBI MiB|B 変更版 MiB|B 速度比 対dev|B 3条件|
|---|---:|---:|---:|---:|---:|---:|---:|:---:|
|MegaBLAST|1.999×|2.233×|6.109|2.736|888.7|113.5|1.022×|○|
|BLASTN|2.000×|1.869×|12.069|6.458|115.5|39.3|1.194×|×|
|DC-MegaBLAST|2.637×|2.348×|16.760|7.137|715.1|101.6|2.085×|◎|
|BLASTN-short|1.705×|1.442×|34.146|23.687|2860.8|56.6|1.335×|×|
|RMBlastN|2.028×|2.021×|41.430|20.501|56.7|21.0|1.841×|◎|
|BLASTP|2.195×|2.306×|79.545|34.491|60.2|39.2|0.984×|◎|
|BLASTP-fast|3.355×|4.190×|50.156|11.971|191.0|74.6|1.004×|◎|
|BLASTP-short|2.403×|1.843×|31.050|16.845|75.4|48.3|1.079×|×|
|BLASTX|2.489×|2.299×|57.641|25.067|42.2|29.1|1.002×|◎|
|BLASTX-fast|4.692×|2.061×|34.247|16.619|177.5|33.0|1.382×|◎|
|TBLASTN|1.979×|2.003×|22.603|11.283|50.7|33.8|0.995×|○|
|TBLASTN-fast|2.234×|2.681×|16.763|6.253|184.1|140.5|1.497×|◎|
|TBLASTX|1.607×|1.498×|36.507|24.371|37.7|29.9|1.168×|×|
|PSI-BLAST|1.677×|1.623×|47.121|29.029|33.4|21.5|1.087×|×|
|DELTA-BLAST|2.159×|1.772×|44.950|25.368|512.1|500.9|1.410×|×|
|RPS-BLAST|1.400×|1.426×|65.279|45.782|776.3|201.5|1.040×|×|
|RPSTBLASTN|1.618×|2.403×|51.915|21.603|775.4|194.7|1.650×|◎|

## 同一ジョブ内の dev との差（B）

秒数とMiBは3回の中央値。時間とRSSの変化率は負の方が小さい。時間範囲は変更版と dev の3回の最小〜最大の重なりを示す。

|タスク|dev 秒|変更版 秒|時間増減|dev MiB|変更版 MiB|RSS増減|時間範囲|
|---|---:|---:|---:|---:|---:|---:|---|
|MegaBLAST|2.796|2.736|-2.2%|127.0|113.5|-10.6%|重なりあり|
|BLASTN|7.711|6.458|-16.3%|42.0|39.3|-6.5%|全て短縮|
|DC-MegaBLAST|14.878|7.137|-52.0%|101.5|101.6|+0.2%|全て短縮|
|BLASTN-short|31.620|23.687|-25.1%|57.2|56.6|-1.0%|全て短縮|
|RMBlastN|37.742|20.501|-45.7%|21.9|21.0|-4.2%|全て短縮|
|BLASTP|33.943|34.491|+1.6%|38.3|39.2|+2.3%|全て延長|
|BLASTP-fast|12.020|11.971|-0.4%|74.8|74.6|-0.3%|重なりあり|
|BLASTP-short|18.173|16.845|-7.3%|47.3|48.3|+2.2%|全て短縮|
|BLASTX|25.126|25.067|-0.2%|28.8|29.1|+1.1%|重なりあり|
|BLASTX-fast|22.966|16.619|-27.6%|33.5|33.0|-1.3%|全て短縮|
|TBLASTN|11.231|11.283|+0.5%|102.5|33.8|-67.1%|全て延長|
|TBLASTN-fast|9.361|6.253|-33.2%|251.8|140.5|-44.2%|全て短縮|
|TBLASTX|28.453|24.371|-14.3%|28.8|29.9|+3.9%|全て短縮|
|PSI-BLAST|31.552|29.029|-8.0%|21.7|21.5|-0.6%|全て短縮|
|DELTA-BLAST|35.775|25.368|-29.1%|446.4|500.9|+12.2%|全て短縮|
|RPS-BLAST|47.601|45.782|-3.8%|197.2|201.5|+2.2%|全て短縮|
|RPSTBLASTN|35.653|21.603|-39.4%|189.8|194.7|+2.6%|全て短縮|

## 検索エンジンの変更

[前の試作](https://github.com/satoshikawato/LOSAT/tree/3f665b1503e6260cf5a5228b2110751d8d2dd1fd/experiments/engine_tiles_20261212)から、RPSの処理を除いた変更を引き継いだ。基点は同じ dev。NCBIの実行ファイルは照合と入力準備に使い、LOSATの検索はRustで実行する。

### DELTA-BLAST での複数クエリの共同処理

1. [反復処理](../../LOSAT/src/algorithm/blastp/blast_engine/psi_round/joined.rs)は最初のクエリを通常どおり処理する。以後、各クエリのPSSM構築・トレースバック・収束判定を独立に進める。共有のファイル出力などがない標準の表形式、単純な連番IDのDB等が対象となる。
2. [スレッド間の受け渡し](../../LOSAT/src/algorithm/blastp/blast_engine/pssm_hooks/joined.rs)で準備が整った2〜4件のPSSMをまとめる。既存のスレッドプールで待機中のワーカーもDBブロックを分担する。先に終了したクエリは次の待ち合わせから外れる。
3. [共有検索表](../../LOSAT/src/algorithm/pssm_search/joined.rs)は3残基語ごとに、クエリ番号と位置を並べて格納する。位置が収まらない場合や長い位置列は元の表から全件読み直す。DBを1回読み出し、各クエリの対角線・スコア・統計・ヒット上限を分離したままDB内の順序で集約する。
4. 出力と診断メッセージを元のクエリ順に戻す。1件当たり256 KiB、16,384回の書き込み・フラッシュ操作を上限とし、超過やエラー時には未出力のクエリから通常経路で再開する。上限はレポートの一時保存に適用され、検索表やDBの保持量は別に必要。

反復間で同一クエリのスコア表を固定したり、同じラウンド数で一律に打ち切ったりはしない。単独の検索には、1件のPSSM用の検索表を使う。

[PSI-BLAST](../../LOSAT/src/algorithm/pssm_search/prelim.rs) は通常のタンパク質検索から始まる。PSIでも複数クエリをまとめた[第一版](round1/README.md)は、DBの読み取り回数を減らせたが、スコア表や検索表を同時に複数保持するため、両規模ともピークRSSがNCBIを上回った。最終版ではPSIをクエリ単位で処理し、DBのブロックを並列に走査する。3残基語の表と、範囲を確認した上で分岐を減らす対角線の判定処理を使う。

### その他の変更

|対象|内容と適用範囲|
|---|---|
|[RPS-BLAST・RPSTBLASTN](../../LOSAT/src/algorithm/rps_search/score_rows.rs)|ボリューム内で全列が同一のスコア行を共有する。位置から16ビットの参照で行を読む。異なる行が多い場合は元の配列を使う。前回遅くなった位置列の処理をdevのバケット順に戻した。|
|[BLASTX-fast・TBLASTN-fast](../../LOSAT/src/algorithm/tblastx/lookup/x_clut_direct.rs)|圧縮表からブロック単位で候補を渡す。収まる場合は位置を16ビット化し、対象外は元の幅を使う。|
|[TBLASTN](../../LOSAT/src/algorithm/tblastn/search_seed.rs)|通常の検索は中間列にまとめてから対角判定に渡す。直接渡す処理は高速版の圧縮表に限定した。翻訳データは32件ずつページに分け、索引は最大16ページを保持する。使用中のページは参照がなくなるまで残る。|
|[TBLASTX](../../LOSAT/src/algorithm/tblastx/translation.rs)|圧縮した塩基から正逆の翻訳をまとめて計算する。走査時にグループ内の位置を16ビットに変換できる場合に用いる。既存表と同時に保持する分のメモリが必要。|
|[RMBlastN](../../LOSAT/src/algorithm/blastn/blast_engine/bounded_score.rs)|一部のスコア行列、ギャップコスト、X-dropの条件で、SSE2でアフィンギャップの得点上限を計算する。閾値に届かないと確定した場合のみ打ち切り、それ以外は通常のDPを実行する。|
|[BLASTN・DC-MegaBLAST](../../LOSAT/src/algorithm/blastn/blast_engine/pair_extend.rs)|語長と検索表の幅が一致する場合に、既知の一致範囲を使って伸長処理を短縮する。前回追加した連続シードの単一位置の格納、短い語での得点上限判定も残した。|
|[BLASTP-short](../../LOSAT/src/algorithm/blastp/x_ungapped_sent.rs)|前回の2残基語向けの伸長処理を継承した。通常のBLASTPとBLASTP-fastの検索処理全体には大幅な変更を加えていない。|

計時とメモリは実行ファイル全体の測定値。個々の変更だけによる増減は切り分けていない。

## 第一版からの変更と再測定

両版でFASTA、合成プロファイルの元データ、NCBI・devのバイナリ、NCBI 1スレッドの出力ハッシュを再照合した。各版は別の仮想マシンで計測したため、下表は同じジョブで順に測ったdevとの速度比と各版のピークRSSを比較した。1を超えるとdevより速い。

|入力|検索|第一版 対dev|最終版 対dev|第一版 MiB|最終版 MiB|最終版 NCBI MiB|
|---|---|---:|---:|---:|---:|---:|
|A|PSI-BLAST|1.050×|1.082×|33.1|21.0|31.3|
|A|DELTA-BLAST|1.593×|1.706×|501.2|501.7|506.2|
|A|TBLASTN|0.865×|0.988×|27.9|29.6|34.9|
|A|TBLASTN-fast|1.323×|1.397×|135.6|135.1|173.7|
|B|PSI-BLAST|0.977×|1.087×|33.6|21.5|33.4|
|B|DELTA-BLAST|1.428×|1.410×|501.5|500.9|512.1|
|B|TBLASTN|0.873×|0.995×|33.5|33.8|50.7|
|B|TBLASTN-fast|1.425×|1.497×|140.3|140.5|184.1|

[第一版の全結果と共有走査の実行確認](round1/README.md)も保存した。第一版はAで9件、Bで8件が3条件を満たした。最終版の表はすべて同じ1本の実行ファイルを用いている。各実装の最速値を組み合わせていない。

## DELTAの補助DBを共有する効果

初期版では複数クエリで主DBを共有走査しても、補助DBの検索中はロックを保持していた。変更版は、1ボリュームの補助DBに対して同時に検索している間だけ読み取り専用マッピングを共有し、ワーカーごとに作業領域を分離した。補助DBの全スコア行が収まる場合は、行の辞書をクエリ間で再利用する。

初期版と変更版は別のジョブで測定した。各行で同じランナー上のdevとの速度比とNCBIとの速度比を示す。異なるランナー間で秒数を直接割っていない。初期版は[未集約の測定値](domain-initial.json)、変更版は[A](measurements.json)と[B](large.json)から再検算できる。

|規模|ビルド|NCBI一致|実時間 秒 [最小–最大]|対dev|対NCBI|ピークRSS MiB|NCBI MiB|
|---|---|:---:|---:|---:|---:|---:|---:|
|A|[初期版](https://github.com/satoshikawato/LOSAT/actions/runs/48937668925/job/150514805926)|○|16.751 [16.609–17.041]|0.994×|1.300×|451.5|506.1|
|A|[変更版](https://github.com/satoshikawato/LOSAT/actions/runs/48941100571/job/150526002053)|○|8.724 [8.689–8.741]|1.706×|2.159×|501.7|506.2|
|B|[初期版](https://github.com/satoshikawato/LOSAT/actions/runs/48937668925/job/150514806259)|○|47.467 [47.282–47.471]|0.936×|1.230×|459.2|512.2|
|B|[変更版](https://github.com/satoshikawato/LOSAT/actions/runs/48941100571/job/150526001875)|○|25.368 [25.261–25.383]|1.410×|1.772×|500.9|512.1|

## RPSでスコア行の多様性を変えた対照試験

B と同じクエリと同じ12,800件の合成プロファイルの元配列を使った。スコア表を構成する列の候補を、8行の合成アラインメント1個の240列から、計32個の245,760列に増やした。各行で置換する割合も20%から45%に上げたため、得点分布やヒット件数も変化する。各条件で同じジョブのdev・NCBIと比較する。

|入力|検索|異なる行の割合|出力行数|NCBI 1t・4t一致|対NCBI|対dev|RSS NCBI→変更版 MiB|3条件|
|---|---|---:|---:|:---:|---:|---:|---:|:---:|
|B|RPS-BLAST|5.2%|768|○|1.426×|1.040×|776.3→201.5|×|
|追加|RPS-BLAST|96.2%|769|○|1.288×|1.049×|764.1→204.5|×|
|B|RPSTBLASTN|5.2%|256|○|2.403×|1.650×|775.4→194.7|○|
|追加|RPSTBLASTN|96.2%|256|○|1.228×|0.997×|760.0→197.4|×|

スコア行は28個の32ビット整数からなる。各ボリューム内で異なる行数を求め、その合計を全行数で割った。共有表は異なる行がボリューム内の25%以下かつ65,536以下などの条件で使う。追加条件の[3回の測定結果](diverse.md)と[測定データ](diverse.json)は、A・Bの17タスクの判定に含めていない。

## 測定したもの

[dev の基準版](https://github.com/satoshikawato/LOSAT/commit/b86a9f5e6cc8a45364b72d080e2947888c995a67) と [変更版](https://github.com/satoshikawato/LOSAT/commit/d887b57a85d9ea3a0a70398603c2fba583ba6121) を Rust 1.92.0、標準機能、`cargo build --release --locked --manifest-path LOSAT/Cargo.toml --bin losat` でビルドした。CPU固有のコンパイラ指定やAVX-512の追加は行っていない。測定対象の実行ファイルは両シリーズで固定している。

|対象|バイナリまたは配布物の SHA-256|
|---|---|
|[dev](https://github.com/satoshikawato/LOSAT/actions/runs/48925496875/job/150474868263)|`41ab80eb030a501c70ddafca0087c9223ae90ee93ecdaa2e1206cf5e8be33dcc`|
|[変更版](https://github.com/satoshikawato/LOSAT/actions/runs/48939539049/job/150520872001)|`4a147f99b156eee2895585d0838e8211e98bdcaea1c9702f633bb7042bfd2623`|
|NCBI BLAST+ 2.17.0+ Linux x64 tar.gz| `3888112d8207831aa47371d93583c601f058f88b5db22dc782438b039a3a411b`|

- 対象は検索9プログラムの全17タスク。従来の [標準12条件](../../benchmarks/v0.2.0/README.md) に rmblastn、blastp-short、blastx-fast、tblastn-fast、deltablast を加えた。DB作成や結果の後処理などのユーティリティは計時対象外。
- [同一ワークフロー](https://github.com/satoshikawato/LOSAT/actions/runs/48941100571) 内の別ジョブで A と B を実施。B では全17タスクでクエリと主検索DBの件数・総長をともに増やした。DELTA の補助ドメインDBのみ6,400件に固定。追加の4条件は A だけで実行した。単一PSSM・MSAには多数クエリの判定を適用していない。
- [合成入力](inputs.py) は固定乱数による等長配列。基本は完全一致・部分置換・独立配列の組み合わせで、短鎖タスクの一部とプロファイル検索は抽出方法が異なる。翻訳検索では合成タンパク質の各残基を固定のコドンで表現した。[プロファイル](profile_inputs.py) は合成MSAに由来する列を用いて作成した。入力の先頭部分を共有する。実DBの長さ分布、配列の偏り、反復、分類群、ディスク負荷は再現していない。core_nt、UniRef50、実CDDや巨大な単一配列への外挿はできない。
- NCBIの `makeblastdb` または `makeprofiledb` でバージョン5のDBを事前に構築。3者とも同じファイルの `-db`、`-outfmt 6`、`-evalue 0.001`、`-num_threads 4` を指定。PSI と DELTA の通常入力には `-num_iterations 3` を指定した。実行スレッド数は実装の判断に依存する。
- 同一条件の3者は同一の Ubuntu 24.04 ランナーで直列実行。GitHub Actions の仮想CPUは4個。各1回のウォームアップ後、NCBI → dev → 変更版、dev → 変更版 → NCBI、変更版 → NCBI → dev の順に計時。プロセス起動から終了までの経過秒数に結果のファイル出力を含む。DB構築、ハッシュ、行数集計、別に実行するNCBI 1スレッド版は含めない。ジョブ間でCPU機種やホスト負荷が異なるため、A と B の時間差には入力サイズ以外の要因も含まれる。
- 出力の検証は標準出力の全バイトの SHA-256。列、数値表記、行順、重複を正規化しない。変更版のウォームアップと全3回、NCBIの同じ4回と別の1スレッド実行が一致し、1行以上あることを求めた。標準エラーは別にハッシュを記録した。追加の引数と出力列の照合は [境界試験](edges.md) に記載した。その他の形式やオプション、スレッド数の互換性は未検証。
- ピークRSSは Linux の `wait4` が報告した `ru_maxrss`（KiB）を使用。ファイル由来のページを含む。短時間かつ小メモリのプロセスでは起動元のメモリが下限になることがあり、特に追加の単一プロファイル入力には注意が要る。`RssAnon` と `RssFile` は `/proc/<pid>/status` を約2 ms間隔で観測した参考値。短いピークを逃す可能性があり、別時刻の最大値は足さない。
- 速度比は NCBI 実時間の中央値 ÷ 変更版の中央値、対devは dev ÷ 変更版。3条件は出力一致、速度比2以上、変更版のピークRSS中央値がNCBIを下回ること。全範囲での達成には、NCBIの最小時間が変更版の最大時間の2倍以上、かつNCBIの最小RSSが変更版の最大RSSより大きいことも求めた。3回の範囲は信頼区間ではない。

DELTA 用の補助DBは単一ボリュームで構築した。複数ボリュームのドメインDBを使う DELTA は既存の制限がある。RPS と RPST は A が3ボリューム、B が6ボリューム。

## 検証の範囲

- [変更部分を中心とする37件と、全機能を有効にしたライブラリテスト](https://github.com/satoshikawato/LOSAT/actions/runs/48939539049/job/150520872578) は成功。ライブラリ全体は6,348件成功、失敗0件、無視指定28件。37件はライブラリ全体に含まれる。
- [WASIのコンパイル、全ターゲット・全機能のClippy、整形検査](https://github.com/satoshikawato/LOSAT/actions/runs/48939539049/job/150520872770) では警告および整形差分がなかった。[第一版の依存関係の修正後](https://github.com/satoshikawato/LOSAT/actions/runs/48937233961/job/150513395916) は独自の依存関係検査も通過した。全結合テストとWASIの速度は未検証。
- [長さ、曖昧文字、向き、反復回数などを変えた18条件](edges.md) は速度の集計に含めていない。
- 最終版のRust差分は57ファイル。変更部分の適用、逆適用、再適用と、計測コミットの全変更ファイルとのGitオブジェクトIDの一致を確認した。ローカルで同じ差分を得るには、リポジトリのルートで以下を実行する。

```bash
git diff --full-index b86a9f5e6cc8a45364b72d080e2947888c995a67 d887b57a85d9ea3a0a70398603c2fba583ba6121 -- LOSAT/src > LOSAT-selected-scans.patch
```

## 再現方法

[計測コード](run.py) と入力生成コード、[Aの測定値](measurements.json)、[Bの測定値](large.json) を同梱した。各ファイルの `raw` に各実行の引数、実時間、CPU時間、ピークRSS、匿名とファイル由来の常駐量、終了コード、出力バイト数、行数とSHA-256を記録。N は NCBI、D は dev、L は変更版。`warm` と `oracle` は速度集計から除外する。`env`、`machine`、`prep` にプログラム版・CPU・データ作成条件を記録した。

リポジトリの実験ブランチを履歴ごと取得し、本ディレクトリで以下を実行すると、Python 3.11以降で各回の測定値と判定を再検算できる。

```bash
python3 audit.py
python3 check_results.py measurements.json
python3 check_results.py large.json
python3 series.py
python3 impact.py
python3 compare_rounds.py
python3 export.py
```

再計測には Linux、Rust 1.92.0 をインストールした rustup、Python 3.11以降、PATH上の NCBI BLAST+ 2.17.0+ 一式を使用する。比較に使った配布物は [oracle.sh](oracle.sh) に記載。手元の4 vCPUマシンで、各ジョブに新しい作業ディレクトリを指定する。[reproduce.sh](reproduce.sh) が両コミットを別々のディレクトリに展開してビルドし、DB作成から1スレッド照合までを実行する。以下はより大きい B の BLASTN-short と A の RPS・RPST の例。

```bash
bash reproduce.sh short /tmp/losat-large-short large
bash reproduce.sh profiles /tmp/losat-main-profiles main
```

- 共通のジョブ名は `mega nucl dc short rm p pf ps x xf tn tf tx psi delta`。A は `main`、B は `large` を指定する。
- A は `profiles` で RPS と RPST を順に実行し、`extra` で追加4条件を実行する。B は `rps` と `rpst` を別々に実行する。
- 詳細なビルド・比較の設定は [ビルド時点の workflow](https://github.com/satoshikawato/LOSAT/blob/d887b57a85d9ea3a0a70398603c2fba583ba6121/.github/workflows/experimental-joined-scans.yml) と [計測時点の workflow](https://github.com/satoshikawato/LOSAT/blob/ec6147f0b853ee50e5d1969363972989fed5df43/.github/workflows/experimental-joined-scans.yml) に保存した。一時バイナリ失効後もコミットから再構築できる。
- 境界試験は上記の再計測で作った作業ディレクトリ内に移動し、両バイナリが入っている `bin` を残して `python3 /path/to/experiments/joined_scans_20261212/edges.py` を実行する。
- RPSの追加条件は `bash reproduce.sh rps /tmp/losat-diverse-rps diverse` または `bash reproduce.sh rpst /tmp/losat-diverse-rpst diverse`。計測値は `python3 check_results.py diverse.json` で検算できる。
- 同じフォルダーで `python3 diversity.py` と `python3 domain.py` を実行すると追加の対照表を再構築できる。初期版でのDELTAの再測定には、[初期版のコミット](https://github.com/satoshikawato/LOSAT/commit/c3ab8b8ad6375ebd9ab2b465d16beed9f9e5f479) を使用する。

第一版は `LOSAT_REVISION=a4cda32adac8ac1b171bb17c87ae37b92e7b9f8c bash reproduce.sh psi /tmp/losat-psi-first large` で再測定できる。初期版は `LOSAT_REVISION=c3ab8b8ad6375ebd9ab2b465d16beed9f9e5f479 bash reproduce.sh delta /tmp/losat-delta-initial large` を使う。
