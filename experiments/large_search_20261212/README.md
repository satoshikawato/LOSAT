# LOSAT 大規模クエリ・DBの実測結果

2026年12月12日、Linux x86-64、4スレッド、NCBI BLAST+ 2.17.0+。実験ブランチ上の評価。

**全モードで「出力一致・2倍以上・省メモリ」は未達。** 大きい方の B では全17タスクが行順を含めて出力一致し、3条件を中央値で満たしたのは4タスク。両方の規模で達成したのは **BLASTP、BLASTP-fast、BLASTX** だった。A、B ともに変更前の dev と達成タスクの顔ぶれは同じで、今回の実装で新たに合格したタスクはない。

|固定シードの合成データ|出力一致|2倍以上|ピークRSS低下|3条件達成|3回の全範囲でも達成|
|---|---:|---:|---:|---:|---:|
|[A の詳細](A.md)|17/17|8/17|16/17|7/17|7/17|
|[B の詳細](B.md)|17/17|5/17|15/17|4/17|3/17|

A の追加4条件（PHI、PSIのPSSMとMSA、TBLASTNのPSSM）も出力が一致した。全38条件でウォームアップと照合を含む494プロセスを記録し、各回のデータから集計を再検算した。B はタスクごとに入力の大きさが異なり、クエリ192〜48,000件、主DBは12,800〜600,000件。単位、配列長とDBの内訳は各詳細表を参照。公開巨大DBの実測とは区別が必要。

## 検索タスク別の比較

速度比は NCBI の秒数 ÷ 変更版の秒数。対devは dev の秒数 ÷ 変更版の秒数。1を上回るほど変更版が速い。メモリはピークRSS。◎ は全範囲で達成、○ は中央値のみ達成、× は未達。詳細表には全3回の範囲、devの測定値、匿名メモリ、出力行数を掲載した。

|検索|A 速度比|B 速度比|B NCBI 秒|B 変更版 秒|B NCBI MiB|B 変更版 MiB|B 速度比 対dev|B 3条件|
|---|---:|---:|---:|---:|---:|---:|---:|:---:|
|MegaBLAST|1.864×|2.092×|5.873|2.808|888.9|126.4|0.982×|○|
|BLASTN|1.622×|1.611×|12.160|7.549|115.6|41.5|1.007×|×|
|DC-MegaBLAST|2.060×|1.213×|17.971|14.811|715.7|101.2|1.026×|×|
|BLASTN-short|1.385×|1.217×|27.079|22.258|2860.9|56.0|1.111×|×|
|RMBlastN|1.077×|0.983×|32.075|32.623|56.6|21.9|0.987×|×|
|BLASTP|2.193×|2.157×|81.542|37.802|58.2|38.9|1.002×|◎|
|BLASTP-fast|3.761×|3.653×|41.868|11.462|190.9|74.8|1.002×|◎|
|BLASTP-short|2.302×|1.895×|24.922|13.154|72.9|48.2|0.996×|×|
|BLASTX|2.477×|2.280×|57.747|25.327|42.3|29.6|0.999×|◎|
|BLASTX-fast|3.909×|1.361×|24.038|17.662|178.2|32.3|0.996×|×|
|TBLASTN|2.021×|2.021×|22.655|11.211|50.4|101.4|0.997×|×|
|TBLASTN-fast|2.135×|1.765×|11.513|6.525|181.3|237.8|0.993×|×|
|TBLASTX|1.418×|1.284×|36.675|28.574|37.7|27.4|0.997×|×|
|PSI-BLAST|1.553×|1.514×|46.870|30.955|33.3|20.6|1.000×|×|
|DELTA-BLAST|1.251×|1.244×|44.368|35.674|512.1|446.1|0.997×|×|
|RPS-BLAST|1.462×|1.395×|54.375|38.991|776.8|196.7|0.996×|×|
|RPSTBLASTN|1.551×|1.482×|37.451|25.262|775.2|189.6|0.954×|×|

## devと比べた効果

- **BLASTN-short は2規模とも短縮**。A は5.480秒から4.823秒、B は24.729秒から22.258秒。いずれも3回の時間範囲が重ならない。[4〜8塩基の一致語を一括採点する処理](../../LOSAT/src/algorithm/blastn/x_ungap_count.rs) がこのタスクで使われる。B では NCBI の27.079秒に対して1.217倍にとどまり、2倍には13.540秒以下が必要。
- **RPSTBLASTN は両方で悪化**。A は6.634秒から7.042秒、B は24.110秒から25.262秒。B の3回は dev が23.567〜24.142秒、変更版が24.967〜25.727秒。B のピークRSSは両者約190 MiB。[対角表の再利用と two-hit 判定](../../LOSAT/src/algorithm/rps_search/wordfinder.rs) は別々に検証したい。
- **TBLASTN では速度と省メモリを両立できていない**。B のピークRSSは NCBI が50.4 MiB、dev が101.8 MiB、変更版が101.4 MiB。A でも NCBI より55.9%多い。調べるべき候補は [複数バッチ間の翻訳結果の保持条件](../../LOSAT/src/algorithm/tblastn/stage_d_pipeline.rs)。6フレーム分を全件保持した場合、B は残基と番兵だけで約33.1 MiBとなる。これは概算で、実際の割当量や原因は特定していない。
- **MegaBLAST の B は閾値付近**。NCBI は 5.862〜5.905 秒、変更版は 2.796〜3.161 秒で、中央値では2.092倍、NCBIの最小値 ÷ 変更版の最大値では1.855倍。B の dev は2.757秒で、今回の差分で2倍に到達したとは言えない。
- B の **RMBlastN** は NCBI が32.075秒、dev が32.190秒、変更版が32.623秒。NCBIに対して約1.7%長くなった。全体を一括で dev に採用する根拠は得られなかった。

これらは実行ファイルの比較で、単一の関数ごとの効果は未確定。まず短い一致語の採点を独立して検証し、RPS系の変更と翻訳済みDBの保持を切り分けるのがよい。

## 測定したもの

[dev の基準版](https://github.com/satoshikawato/LOSAT/commit/b86a9f5e6cc8a45364b72d080e2947888c995a67) と [変更版](https://github.com/satoshikawato/LOSAT/commit/74198cc8a5db0fcedb8593733679eef7d5cc85e7) を Rust 1.92.0、標準機能、`cargo build --release --locked --manifest-path LOSAT/Cargo.toml --bin losat` でビルドした。CPU固有のコンパイラ指定やAVX-512の追加は行っていない。変更版のビルド後、[rustfmt で3ファイルを整形](https://github.com/satoshikawato/LOSAT/commit/c3da81c8905fbbd4935372e284f1711b97cb4cce)した。測定対象の実行ファイルは両シリーズで固定している。

|対象|バイナリまたは配布物の SHA-256|
|---|---|
|[dev](https://github.com/satoshikawato/LOSAT/actions/runs/48925496875/job/150474868263)|`41ab80eb030a501c70ddafca0087c9223ae90ee93ecdaa2e1206cf5e8be33dcc`|
|[変更版](https://github.com/satoshikawato/LOSAT/actions/runs/48926113994/job/150476895003)|`3952680f1a0cac4eccf74e7dc6663eb1dda585be1aeafecc3bdf2270fb94700e`|
|NCBI BLAST+ 2.17.0+ Linux x64 tar.gz| `3888112d8207831aa47371d93583c601f058f88b5db22dc782438b039a3a411b`|

- 対象は検索9プログラムの全17タスク。従来の [標準12条件](../../benchmarks/v0.2.0/README.md) に rmblastn、blastp-short、blastx-fast、tblastn-fast、deltablast を加えた。DB作成や結果の後処理などのユーティリティは計時対象外。
- [A](https://github.com/satoshikawato/LOSAT/actions/runs/48927557556) と [B](https://github.com/satoshikawato/LOSAT/actions/runs/48927814590) を別に実施。B では全17タスクでクエリと主検索DBの件数・総長をともに増やした。DELTA の補助ドメインDBのみ6,400件に固定。追加の4条件は A だけで実行した。単一PSSM・MSAには多数クエリの判定を適用していない。
- [合成入力](inputs.py) は固定乱数による等長配列。基本は完全一致・部分置換・独立配列の組み合わせで、短鎖タスクの一部とプロファイル検索は抽出方法が異なる。翻訳検索では合成タンパク質の各残基を固定のコドンで表現した。[プロファイル](profile_inputs.py) は合成MSAに由来する列を用いて作成した。入力の先頭部分を共有する。実DBの長さ分布、配列の偏り、反復、分類群、ディスク負荷は再現していない。core_nt、UniRef50、実CDDや巨大な単一配列への外挿はできない。
- NCBIの `makeblastdb` または `makeprofiledb` でバージョン5のDBを事前に構築。3者とも同じファイルの `-db`、`-outfmt 6`、`-evalue 0.001`、`-num_threads 4` を指定。PSI と DELTA の通常入力には `-num_iterations 3` を指定した。実行スレッド数は実装の判断に依存する。
- 同一条件の3者は同一の Ubuntu 24.04 ランナーで直列実行。GitHub Actions の仮想CPUは4個。各1回のウォームアップ後、NCBI → dev → 変更版、dev → 変更版 → NCBI、変更版 → NCBI → dev の順に計時。プロセス起動から終了までの経過秒数に結果のファイル出力を含む。DB構築、ハッシュ、行数集計、別に実行するNCBI 1スレッド版は含めない。ジョブ間でCPU機種やホスト負荷が異なるため、A と B の時間差には入力サイズ以外の要因も含まれる。
- 出力の検証は標準出力の全バイトの SHA-256。列、数値表記、行順、重複を正規化しない。変更版のウォームアップと全3回、NCBIの同じ4回と別の1スレッド実行が一致し、1行以上あることを求めた。標準エラーは別にハッシュを記録した。ほかの出力形式・オプション・スレッド数の互換性は未検証。
- ピークRSSは Linux の `wait4` が報告した `ru_maxrss`（KiB）を使用。ファイル由来のページを含む。短時間かつ小メモリのプロセスでは起動元のメモリが下限になることがあり、特に追加の単一プロファイル入力には注意が要る。`RssAnon` と `RssFile` は `/proc/<pid>/status` を約2 ms間隔で観測した参考値。短いピークを逃す可能性があり、別時刻の最大値は足さない。
- 速度比は NCBI 実時間の中央値 ÷ 変更版の中央値、対devは dev ÷ 変更版。3条件は出力一致、速度比2以上、変更版のピークRSS中央値がNCBIを下回ること。全範囲での達成には、NCBIの最小時間が変更版の最大時間の2倍以上、かつNCBIの最小RSSが変更版の最大RSSより大きいことも求めた。3回の範囲は信頼区間ではない。

## 変更内容と適用範囲

|系統|入れた変更|
|---|---|
|BLASTN系|64 bit環境で走査中の位置対を24から12バイトに縮小し、作業領域を必要時に確保。連続語の追加照合を4塩基単位で処理し、確認済みの短い一致語を一括採点。|
|BLASTP・BLASTX|走査用バッファの遅延確保。BLASTX は検査済みの同一区間に重なった読み出しだけを共有し、最後の利用終了後に配列を解放。|
|TBLASTN・TBLASTX|TBLASTNではクエリとフレームを借用し、予備HSPを所有権移動で渡す。TBLASTXは検索対象フレームへ直接翻訳し、一部の不要な領域の確保を省略。|
|PSI・DELTA|短い位置列を検索表セルに直接格納。再スコアリングで同じ対数値と範囲を再利用。|
|RPS・RPST|対角表の必要長をフレーム単位で扱い、ワーカーごとに領域を再利用。two-hit の判定を整理。|

今回の実装は上記の範囲。複数PSSMの一括走査、MegaBLASTの単一出現の語を直接格納する設計、全モードを通じた先行処理のバイト上限は未実装。個別最適化を一つずつ外して計測していないため、対devは一連の変更の総効果を表す。

DELTA の [事前確認](https://github.com/satoshikawato/LOSAT/actions/runs/48926947759/job/150479643052) では3ボリュームのドメインDBを dev が拒否した。ドメインDBの複数ボリューム対応は今回の変更に含めていない。[単一ボリュームでの確認](https://github.com/satoshikawato/LOSAT/actions/runs/48927406825/job/150481145059) 後、全6,400件を単一ボリュームに収めた。RPS と RPST は複数ボリュームを使用した。

## 機能検証

- [全機能を有効にしたライブラリテスト](https://github.com/satoshikawato/LOSAT/actions/runs/48927588592/job/150481740948) は6,329件成功、失敗0件、無視指定28件。変更箇所の10件も個別実行で成功した。初回は診断用の `LOSAT_BLASTX_WORKER_LOG` を指定し忘れ、164件が失敗した。既存CIと同じログ指定で全体を再実行した。
- [WASIおよびネイティブテストのコンパイルと整形確認](https://github.com/satoshikawato/LOSAT/actions/runs/48926559598/job/150478369372) は成功。WASI上の性能測定、全結合テスト、実DBでの網羅的な出力照合は行っていない。

## 再現方法

[計測コード](run.py) と入力生成コード、[Aの測定値](measurements.json)、[Bの測定値](large.json) を同梱した。各ファイルの `raw` に各実行の引数、実時間、CPU時間、ピークRSS、匿名とファイル由来の常駐量、終了コード、出力バイト数、行数とSHA-256を記録。N は NCBI、D は dev、L は変更版。`warm` と `oracle` は速度集計から除外する。`env`、`machine`、`prep` にプログラム版・CPU・データ作成条件を記録した。

リポジトリの実験ブランチを履歴ごと取得し、本ディレクトリで以下を実行すると、Python 3.11以降で各回の測定値と判定を再検算できる。

```bash
python3 check_results.py measurements.json
python3 check_results.py large.json
python3 series.py
```

再計測には Linux、Rust 1.92.0 をインストールした rustup、Python 3.11以降、PATH上の NCBI BLAST+ 2.17.0+ 一式を使用する。比較に使った配布物は [oracle.sh](oracle.sh) に記載。手元の4 vCPUマシンで、各ジョブに新しい作業ディレクトリを指定する。[reproduce.sh](reproduce.sh) が両コミットを別々のディレクトリに展開してビルドし、DB作成から1スレッド照合までを実行する。以下はより大きい B の BLASTN-short と A の RPS・RPST の例。

```bash
bash reproduce.sh short /tmp/losat-large-short large
bash reproduce.sh profiles /tmp/losat-main-profiles main
```

- 共通のジョブ名は `mega nucl dc short rm p pf ps x xf tn tf tx psi delta`。A は `main`、B は `large` を指定する。
- A は `profiles` で RPS と RPST を順に実行し、`extra` で追加4条件を実行する。B は `rps` と `rpst` を別々に実行する。
- 詳細なビルド・比較の設定は [A の workflow](https://github.com/satoshikawato/LOSAT/blob/2a7e8efbd128e48176ad6f75b8cdca51209a0784/.github/workflows/experimental-large-search.yml) と [B の workflow](https://github.com/satoshikawato/LOSAT/blob/4aa9a691d36fb12b9b43f00de62eabe4e14ea2ce/.github/workflows/experimental-large-search.yml) に保存した。実験時の一時バイナリが失効した後もコミットからビルドできる。
