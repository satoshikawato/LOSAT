# LOSAT 検索エンジンの改修と比較

2026年12月12日、Linux x86-64、4 vCPU、NCBI BLAST+ 2.17.0+。基準は [dev b86a9f5e6](https://github.com/satoshikawato/LOSAT/tree/b86a9f5e6cc8a45364b72d080e2947888c995a67)。[ソースの差分](https://github.com/satoshikawato/LOSAT/compare/b86a9f5e6cc8a45364b72d080e2947888c995a67...dadf7df284111a4afa4d694b597d4031988f802e) と [ベンチマーク実行記録](https://github.com/satoshikawato/LOSAT/actions/runs/48932222514)。

**検索結果は2規模とも全17タスクで一致した。大きい方で「出力一致・NCBIの2倍以上・ピークRSS削減」を満たしたのは4タスク。全モード達成には至らなかった。** 両規模で達成したのは BLASTP、BLASTP-fast、BLASTP-short、BLASTX。同じランナーで基準版もこの4タスクを達成しており、今回初めて3条件を満たしたタスクはない。

|固定シードの合成入力|NCBI 1・4スレッド両方と一致|速度2倍以上|ピークRSS削減|3条件を同時に達成|基準版の3条件達成|
|---|---:|---:|---:|---:|---:|
|[A の詳細](A.md)|17/17|5/17|17/17|5/17|5/17|
|[B の詳細](B.md)|17/17|4/17|16/17|4/17|4/17|

A のみで実施した追試4件（PHI、PSIのPSSMとMSA、TBLASTNのPSSM）も一致。全38条件で計494プロセスを記録した。これに加えて [境界試験14件](edges.md) が一致した。B はクエリ192〜48,000件、主DB 12,800〜600,000件。タスクごとの長さと組み合わせは詳細表に掲載。前回との照合では入力ファイル、合成プロファイル元データ、基準バイナリ、NCBI 1スレッドの出力など計242項目に差がなかった。CPUが異なる別ジョブの時間を直接比較せず、今回の各ジョブ内で変更版と dev の差を算出した。

## 何が改善し、何が遅くなったか

- **TBLASTN のピークRSSが大幅に低下**。B では dev の102.1 MiBから34.3 MiBへ66.4%減り、NCBI の50.6 MiBを下回った。時間は dev の15.607秒から15.779秒へ1.1%増加。TBLASTN-fast も253.4 MiBから197.1 MiBに減ったが、NCBIの180.6 MiBを上回った。
- **BLASTN-short の実時間は A で29.6%、B で21.2%短縮**。B は30.444秒から23.992秒に短縮し、ピークRSSは56.6から57.6 MiBに増えた。NCBIのRSSは2,860.6 MiB。
- **B の BLASTX-fast は14.4%短縮、MegaBLAST は8.3%短縮**。それぞれ対NCBIで1.945倍、1.963倍。中央値で2倍を達成するには、あと約0.50秒と0.07秒の短縮が必要。
- **B の RPS-BLAST は13.9%、RPSTBLASTN は11.7%、DELTA-BLAST は9.5%長くなった**。A でも全て悪化。B の RPS-BLAST のRSS低下は dev 比1.3%にとどまる。これらのカーネルを一括で採用する判断は見送る。下記にRPS系を除く差分の取り出し方を示す。

## 全タスクの比較

対NCBIは NCBI の中央値 ÷ 変更版の中央値。対devは dev の中央値 ÷ 変更版の中央値。1を上回るほど変更版が速い。メモリはピークRSS。◎ は3回の範囲を通じて3条件達成、○ は中央値で達成、× は未達。中央値・最小値・最大値、匿名メモリとファイル由来の常駐量は [A](A.md) と [B](B.md) に収録した。

|検索|A 速度比|B 速度比|B NCBI 秒|B 変更版 秒|B NCBI MiB|B 変更版 MiB|B 速度比 対dev|B 3条件|
|---|---:|---:|---:|---:|---:|---:|---:|:---:|
|MegaBLAST|1.921×|1.963×|7.308|3.723|888.8|112.3|1.090×|×|
|BLASTN|1.948×|1.639×|12.313|7.512|115.3|39.3|1.008×|×|
|DC-MegaBLAST|1.486×|1.239×|18.617|15.022|715.1|101.4|1.007×|×|
|BLASTN-short|1.702×|1.480×|35.510|23.992|2860.6|57.6|1.269×|×|
|RMBlastN|1.094×|0.955×|54.729|57.300|56.5|21.7|0.992×|×|
|BLASTP|2.429×|2.207×|66.768|30.251|57.6|39.0|1.003×|◎|
|BLASTP-fast|3.064×|4.511×|48.980|10.857|190.6|75.0|0.985×|◎|
|BLASTP-short|2.317×|2.182×|31.574|14.473|72.0|47.8|1.057×|◎|
|BLASTX|2.202×|2.048×|59.107|28.857|42.2|29.1|0.986×|◎|
|BLASTX-fast|3.479×|1.945×|34.981|17.987|176.5|33.3|1.168×|×|
|TBLASTN|1.789×|1.900×|29.984|15.779|50.6|34.3|0.989×|×|
|TBLASTN-fast|1.853×|1.860×|14.411|7.748|180.6|197.1|0.972×|×|
|TBLASTX|1.417×|1.304×|36.270|27.810|37.8|27.0|1.017×|×|
|PSI-BLAST|1.624×|1.569×|63.135|40.248|33.3|21.5|1.042×|×|
|DELTA-BLAST|1.107×|1.151×|45.332|39.390|512.1|445.4|0.914×|×|
|RPS-BLAST|1.082×|1.068×|59.687|55.899|777.1|193.7|0.878×|×|
|RPSTBLASTN|1.232×|1.128×|46.228|40.968|775.3|187.7|0.895×|×|

## 同一ジョブ内の dev との差（B）

秒数とMiBは3回の中央値。時間とRSSの変化率は負の方が小さい。時間範囲は変更版と dev の3回の最小〜最大の重なりを示す。

|タスク|dev 秒|変更版 秒|時間増減|dev MiB|変更版 MiB|RSS増減|時間範囲|
|---|---:|---:|---:|---:|---:|---:|---|
|MegaBLAST|4.059|3.723|-8.3%|126.7|112.3|-11.4%|全て短縮|
|BLASTN|7.570|7.512|-0.8%|42.0|39.3|-6.5%|全て短縮|
|DC-MegaBLAST|15.134|15.022|-0.7%|101.4|101.4|-0.0%|重なりあり|
|BLASTN-short|30.444|23.992|-21.2%|56.6|57.6|+1.9%|全て短縮|
|RMBlastN|56.842|57.300|+0.8%|21.8|21.7|-0.7%|全て延長|
|BLASTP|30.344|30.251|-0.3%|38.5|39.0|+1.4%|重なりあり|
|BLASTP-fast|10.690|10.857|+1.6%|74.7|75.0|+0.5%|重なりあり|
|BLASTP-short|15.299|14.473|-5.4%|47.7|47.8|+0.2%|全て短縮|
|BLASTX|28.443|28.857|+1.5%|29.1|29.1|+0.1%|全て延長|
|BLASTX-fast|21.005|17.987|-14.4%|33.5|33.3|-0.7%|全て短縮|
|TBLASTN|15.607|15.779|+1.1%|102.1|34.3|-66.4%|全て延長|
|TBLASTN-fast|7.533|7.748|+2.9%|253.4|197.1|-22.2%|重なりあり|
|TBLASTX|28.274|27.810|-1.6%|29.8|27.0|-9.4%|全て短縮|
|PSI-BLAST|41.935|40.248|-4.0%|21.6|21.5|-0.4%|全て短縮|
|DELTA-BLAST|35.986|39.390|+9.5%|446.7|445.4|-0.3%|全て延長|
|RPS-BLAST|49.096|55.899|+13.9%|196.2|193.7|-1.3%|全て延長|
|RPSTBLASTN|36.678|40.968|+11.7%|189.6|187.7|-1.0%|全て延長|

## 検索処理の変更

基準は [dev の b86a9f5e6](https://github.com/satoshikawato/LOSAT/tree/b86a9f5e6cc8a45364b72d080e2947888c995a67)。[前回の実験](https://github.com/satoshikawato/LOSAT/tree/4c30da73d3be66e0a59b210489f80605d0047289/experiments/large_search_20261212) で効果が小さかった一連の変更は一括継承せず、同じ dev から分岐した。全タスクで候補の順序、伸長、統計、結果の順位を維持する方針で、データの渡し方と保持期間を変えた。ビルド時に AVX-512 は指定していない。

|対象|変更点|境界条件|
|---|---|---|
|[TBLASTN](../../LOSAT/src/algorithm/tblastn/search_seed.rs)|翻訳結果を全DBの配列から、同時実行中のクエリが共有する32件単位のページに移した。OIDに対応するページを取得し、長さの確認から走査まで同じ参照を保持する。別のバッチがページを置き換えても処理中の参照は失効しない。|512件超で共有する場合、索引が保持するのは16ページ、翻訳残基は各128 KiB、計2 MiBまで。外れたページを使用中の読者、フレームの管理配列、ワーカー別のバッファ等は別途必要。RSS全体の上限ではない。少数の対象には従来の保持方式を使う。|
|[BLASTN・MegaBLAST](../../LOSAT/src/algorithm/blastn/x_dc_csr.rs)|連続シードの圧縮表で出現が1か所の語は位置を表に直接格納し、複数ある語は長さと位置列を別に格納する。|必要領域が減り、位置を31ビットで表せる場合に適用。密な表や大きな位置では従来の格納方法を使う。DC-MegaBLASTの不連続シードは対象外。|
|[BLASTN-short](../../LOSAT/src/algorithm/blastn/x_ungap_count.rs)|確認済みの4〜8塩基の語を一括採点。左右8塩基の累積得点の上限から、両方向ともX-dropで停止し、最大でも採用点に達しないと証明できる場合に限り計算を終了する。|行列、端点、対角線更新の条件を満たせない場合は元の伸長を使う。|
|[BLASTP-short](../../LOSAT/src/algorithm/blastp/x_ungapped_sent.rs)・[BLASTX-fast](../../LOSAT/src/algorithm/blastx/x_seed_scan.rs)|BLASTPの2残基語に番兵付きの伸長を適用。BLASTXでは圧縮表のセルをブロック単位で対角判定に直接渡す。|通常のBLASTP・BLASTP-fastや通常のBLASTXの全処理を置き換えていない。|
|[TBLASTX](../../LOSAT/src/algorithm/tblastx/x_tbx_hitbf.rs)|語の位置列を直接たどり、二つ目のヒットの判定に必要な状態を16ビットに圧縮する。|3残基語と対応する短い走査単位に限定。マスク条件や長さが範囲外なら元の走査に戻す。|
|[RPS-BLAST・RPSTBLASTN](../../LOSAT/src/algorithm/rps_search/wordfinder.rs)|グループごとの位置列を対角判定に直接流し、残ったHSPを元のバケット順に戻す。|対角線が衝突する場合、長いフレーム等は元のバケット処理を残す。|
|[PSI・DELTA](../../LOSAT/src/algorithm/pssm_search/prelim.rs)|各PSSMの3残基語を専用の表に格納し、同一プロファイルの走査で共有する。短い列は直接読み、長い列は元の表の全位置を順番に処理する。|非ゼロのウィンドウ、1,025残基以下の対応PSSMなどに限定。表はプロファイル当たり256 KiB。反復中の異なるクエリを1回のDB走査にまとめる構造は未実装。|

上記はソースコードの変更範囲。各処理が走った回数や個別の寄与は測定していない。速度とメモリは実行ファイル全体の比較で、今回の変更が適用されない入力も含む。

## 変更を系統別に取り出す

RPS系に速度低下があったため、全29ファイルをそのまま取り込むことは勧めない。[export.sh](export.sh) は基準の dev から整形済みスナップショットまでのソースとテストだけを出力する。リポジトリのチェックアウトやブランチは変更しない。

|指定|範囲|
|---|---|
|`na`|連続シードの索引と短い語の伸長|
|`bp`|BLASTP-short と BLASTX-fast および圧縮検索表の共通部分|
|`tn`|TBLASTN の翻訳結果の共有|
|`tx`|TBLASTX の二ヒット判定|
|`psi`|PSI・DELTAのPSSM走査|
|`rps`|RPS・RPSTとDELTAのドメイン検索段階|

実験ブランチの履歴があるクローンで、以下のコマンドをリポジトリ直下から実行すると、RPS系を除く25ファイルを取り出せる。

```bash
bash experiments/engine_tiles_20261212/export.sh na bp tn tx psi > LOSAT-engine-selected.patch
```

この選択について [元の dev への適用検査](https://github.com/satoshikawato/LOSAT/actions/runs/48933362799/job/150500746686) で `git apply --check` と適用後の `git diff --check`、`cargo fmt --check`、`cargo check --locked --tests --all-features` が成功した。CIで確認したパッチのSHA-256は `2e9440f7897c614c0291094d5d538adf64561e727296f44817825c855b8ab5fe`。**25ファイルだけを適用した実行ファイルの速度・出力は未測定**。本報告の時間・メモリ・出力照合・全機能テストは29ファイル版に対する結果である。

## 測定したもの

[dev の基準版](https://github.com/satoshikawato/LOSAT/commit/b86a9f5e6cc8a45364b72d080e2947888c995a67) と [変更版](https://github.com/satoshikawato/LOSAT/commit/de7308aa5524fb4644f13566fb9564a707e8359b) を Rust 1.92.0、標準機能、`cargo build --release --locked --manifest-path LOSAT/Cargo.toml --bin losat` でビルドした。CPU固有のコンパイラ指定やAVX-512の追加は行っていない。計測対象ソースを固定した後、[rustfmt で14ファイルを整形](https://github.com/satoshikawato/LOSAT/commit/dadf7df284111a4afa4d694b597d4031988f802e)した。測定対象の実行ファイルは両シリーズで固定している。

|対象|バイナリまたは配布物の SHA-256|
|---|---|
|[dev](https://github.com/satoshikawato/LOSAT/actions/runs/48925496875/job/150474868263)|`41ab80eb030a501c70ddafca0087c9223ae90ee93ecdaa2e1206cf5e8be33dcc`|
|[変更版](https://github.com/satoshikawato/LOSAT/actions/runs/48930798290/job/150492311297)|`49f130b57946f77401a4850d154a7e856e615390ab210b80cb2f0ef902647390`|
|NCBI BLAST+ 2.17.0+ Linux x64 tar.gz| `3888112d8207831aa47371d93583c601f058f88b5db22dc782438b039a3a411b`|

- 対象は検索9プログラムの全17タスク。従来の [標準12条件](../../benchmarks/v0.2.0/README.md) に rmblastn、blastp-short、blastx-fast、tblastn-fast、deltablast を加えた。DB作成や結果の後処理などのユーティリティは計時対象外。
- [同一ワークフロー](https://github.com/satoshikawato/LOSAT/actions/runs/48932222514) 内の別ジョブで A と B を実施。B では全17タスクでクエリと主検索DBの件数・総長をともに増やした。DELTA の補助ドメインDBのみ6,400件に固定。追加の4条件は A だけで実行した。単一PSSM・MSAには多数クエリの判定を適用していない。
- [合成入力](inputs.py) は固定乱数による等長配列。基本は完全一致・部分置換・独立配列の組み合わせで、短鎖タスクの一部とプロファイル検索は抽出方法が異なる。翻訳検索では合成タンパク質の各残基を固定のコドンで表現した。[プロファイル](profile_inputs.py) は合成MSAに由来する列を用いて作成した。入力の先頭部分を共有する。実DBの長さ分布、配列の偏り、反復、分類群、ディスク負荷は再現していない。core_nt、UniRef50、実CDDや巨大な単一配列への外挿はできない。
- NCBIの `makeblastdb` または `makeprofiledb` でバージョン5のDBを事前に構築。3者とも同じファイルの `-db`、`-outfmt 6`、`-evalue 0.001`、`-num_threads 4` を指定。PSI と DELTA の通常入力には `-num_iterations 3` を指定した。実行スレッド数は実装の判断に依存する。
- 同一条件の3者は同一の Ubuntu 24.04 ランナーで直列実行。GitHub Actions の仮想CPUは4個。各1回のウォームアップ後、NCBI → dev → 変更版、dev → 変更版 → NCBI、変更版 → NCBI → dev の順に計時。プロセス起動から終了までの経過秒数に結果のファイル出力を含む。DB構築、ハッシュ、行数集計、別に実行するNCBI 1スレッド版は含めない。ジョブ間でCPU機種やホスト負荷が異なるため、A と B の時間差には入力サイズ以外の要因も含まれる。
- 出力の検証は標準出力の全バイトの SHA-256。列、数値表記、行順、重複を正規化しない。変更版のウォームアップと全3回、NCBIの同じ4回と別の1スレッド実行が一致し、1行以上あることを求めた。標準エラーは別にハッシュを記録した。追加の引数と出力列の照合は [境界試験](edges.md) に記載した。その他の形式やオプション、スレッド数の互換性は未検証。
- ピークRSSは Linux の `wait4` が報告した `ru_maxrss`（KiB）を使用。ファイル由来のページを含む。短時間かつ小メモリのプロセスでは起動元のメモリが下限になることがあり、特に追加の単一プロファイル入力には注意が要る。`RssAnon` と `RssFile` は `/proc/<pid>/status` を約2 ms間隔で観測した参考値。短いピークを逃す可能性があり、別時刻の最大値は足さない。
- 速度比は NCBI 実時間の中央値 ÷ 変更版の中央値、対devは dev ÷ 変更版。3条件は出力一致、速度比2以上、変更版のピークRSS中央値がNCBIを下回ること。全範囲での達成には、NCBIの最小時間が変更版の最大時間の2倍以上、かつNCBIの最小RSSが変更版の最大RSSより大きいことも求めた。3回の範囲は信頼区間ではない。

DELTA 用の補助DBは単一ボリュームで構築した。複数ボリュームのドメインDBを使う DELTA は既存の制限がある。RPS と RPST は A が3ボリューム、B が6ボリューム。

## 検証

- [変更に関係する19件、全機能でのライブラリテスト](https://github.com/satoshikawato/LOSAT/actions/runs/48930798290/job/150492311671) は成功。ライブラリ全体は6,334件成功、失敗0件、無視指定28件。19件はライブラリ全体に含まれる。
- [ネイティブ全テスト対象・WASIのコンパイルチェック](https://github.com/satoshikawato/LOSAT/actions/runs/48930798290/job/150492311544) と [整形後の rustfmt と Clippy](https://github.com/satoshikawato/LOSAT/actions/runs/48931168753/job/150493519071) は成功。WASIでの実行性能と全結合テストは未検証。
- [長さ、曖昧文字、向きが異なる追加の14条件](edges.md) で全3,510行が一致した。これらの照合は性能集計から除外した。

## 再現方法

[計測コード](run.py) と入力生成コード、[Aの測定値](measurements.json)、[Bの測定値](large.json) を同梱した。各ファイルの `raw` に各実行の引数、実時間、CPU時間、ピークRSS、匿名とファイル由来の常駐量、終了コード、出力バイト数、行数とSHA-256を記録。N は NCBI、D は dev、L は変更版。`warm` と `oracle` は速度集計から除外する。`env`、`machine`、`prep` にプログラム版・CPU・データ作成条件を記録した。

リポジトリの実験ブランチを履歴ごと取得し、本ディレクトリで以下を実行すると、Python 3.11以降で各回の測定値と判定を再検算できる。

```bash
python3 check_results.py measurements.json
python3 check_results.py large.json
python3 series.py
python3 impact.py
```

再計測には Linux、Rust 1.92.0 をインストールした rustup、Python 3.11以降、PATH上の NCBI BLAST+ 2.17.0+ 一式を使用する。比較に使った配布物は [oracle.sh](oracle.sh) に記載。手元の4 vCPUマシンで、各ジョブに新しい作業ディレクトリを指定する。[reproduce.sh](reproduce.sh) が両コミットを別々のディレクトリに展開してビルドし、DB作成から1スレッド照合までを実行する。以下はより大きい B の BLASTN-short と A の RPS・RPST の例。

```bash
bash reproduce.sh short /tmp/losat-large-short large
bash reproduce.sh profiles /tmp/losat-main-profiles main
```

- 共通のジョブ名は `mega nucl dc short rm p pf ps x xf tn tf tx psi delta`。A は `main`、B は `large` を指定する。
- A は `profiles` で RPS と RPST を順に実行し、`extra` で追加4条件を実行する。B は `rps` と `rpst` を別々に実行する。
- 詳細なビルド・比較の設定は [ビルド時点の workflow](https://github.com/satoshikawato/LOSAT/blob/de7308aa5524fb4644f13566fb9564a707e8359b/.github/workflows/experimental-engine-tiles.yml) と [計測時点の workflow](https://github.com/satoshikawato/LOSAT/blob/7eb3cbaa8cf8234b599c886b955fe861e91229ee/.github/workflows/experimental-engine-tiles.yml) に保存した。一時バイナリ失効後もコミットから再構築できる。
- 境界試験は上記の再計測で作った作業ディレクトリ内に移動し、両バイナリが入っている `bin` を残して `python3 /path/to/experiments/engine_tiles_20261212/edges.py` を実行する。
