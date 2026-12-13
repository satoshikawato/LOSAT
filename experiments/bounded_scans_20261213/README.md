# LOSAT 大規模検索の追試　2026年12月13日

合成入力の両規模で、NCBI BLAST+ 2.17.0+ との出力一致、2倍以上の速度、ピークRSS削減の3条件を同時に満たしたのは **8/17タスク**。同じマシンで再計測した前回版は6/17、devは3/17。ゼブラフィッシュの実配列では6/8条件で3条件を満たした。

[実装](https://github.com/satoshikawato/LOSAT/tree/f93ab2318ac9d138a25101823ac0dfe571c36914/LOSAT/src/algorithm) ・ [測定ジョブ](https://github.com/satoshikawato/LOSAT/actions/runs/49075289756) ・ [全件の集計表](tasks.tsv) ・ [検算コード](audit.py)

|入力|出力一致|ピークRSS低下|匿名メモリ低下|3条件達成|範囲全体で達成|前回版の3条件達成|devの3条件達成|
|---|---:|---:|---:|---:|---:|---:|---:|
|[合成 A](main.md)|17/17|17/17|12/17|11/17|11/17|10/17|6/17|
|[合成 B](large.md)|17/17|17/17|13/17|8/17|7/17|6/17|3/17|
|[実配列](fish.md)|8/8|8/8|8/8|6/8|6/8|5/8|5/8|
|[多様なスコア行](diverse.md)|2/2|2/2|2/2|0/2|0/2|0/2|0/2|

両規模で達成したタスクはDC-MegaBLAST、BLASTN-short、RMBlastN、BLASTP、BLASTP-fast、BLASTP-short、BLASTX、TBLASTN-fast。測定範囲全体でも両規模で達成したのはDC-MegaBLAST、BLASTN-short、BLASTP、BLASTP-fast、BLASTP-short、BLASTX、TBLASTN-fast。

同じジョブの前回版と比べると、BLASTN-shortとRMBlastNが新たに両規模で3条件を満たした。前回版を前日に別のマシンで計測した際は7件だった。今回は同じバイナリを再計測して6件になったため、改善幅の比較には今回のジョブ内の数値を使った。

## 全17タスク

速度比は大きいほど速い。対前回は同一ジョブの前回版の所要時間を今回版で割った値。◎は3回の範囲全体で達成、○は中央値で達成、×は未達。A・Bの各表には全実行時間・メモリの中央値と最小値・最大値がある。

|タスク|A 対NCBI|B 対NCBI|B 対前回|B 対dev|B 時間 NCBI→今回（秒）|B RSS NCBI→今回（MiB）|
|---|---:|---:|---:|---:|---:|---:|
|MegaBLAST|◎ 2.079×|× 1.767×|1.033×|1.110×|8.20 → 4.64|888.73 → 112.41|
|BLASTN|× 1.809×|× 1.883×|1.021×|1.241×|16.33 → 8.67|115.50 → 38.97|
|DC-MegaBLAST|◎ 2.367×|◎ 2.595×|0.997×|2.090×|27.09 → 10.44|714.91 → 100.76|
|BLASTN-short|◎ 3.062×|◎ 2.790×|1.958×|2.565×|27.06 → 9.70|2860.84 → 57.01|
|RMBlastN|◎ 2.143×|○ 2.011×|1.010×|1.836×|49.13 → 24.43|56.66 → 21.04|
|BLASTP|◎ 2.218×|◎ 2.172×|1.014×|0.997×|64.94 → 29.89|57.92 → 38.90|
|BLASTP-fast|◎ 3.735×|◎ 4.724×|0.978×|0.950×|50.38 → 10.67|190.96 → 74.99|
|BLASTP-short|◎ 2.393×|◎ 2.151×|1.046×|1.134×|24.94 → 11.59|71.31 → 48.93|
|BLASTX|◎ 2.212×|◎ 2.306×|0.998×|1.002×|57.85 → 25.08|42.20 → 28.55|
|BLASTX-fast|◎ 3.432×|× 1.863×|1.001×|1.406×|23.43 → 12.58|177.92 → 32.67|
|TBLASTN|× 1.830×|× 1.973×|1.038×|1.030×|30.03 → 15.22|50.59 → 33.76|
|TBLASTN-fast|◎ 2.784×|◎ 2.387×|1.011×|1.284×|12.00 → 5.03|180.52 → 140.32|
|TBLASTX|× 1.418×|× 1.311×|1.005×|1.100×|37.01 → 28.24|37.64 → 30.45|
|PSI-BLAST|× 1.662×|× 1.657×|0.984×|1.096×|42.86 → 25.87|33.29 → 21.31|
|DELTA-BLAST|◎ 2.126×|× 1.883×|1.099×|1.526×|48.56 → 25.78|512.18 → 500.51|
|RPS-BLAST|× 1.636×|× 1.814×|1.058×|1.323×|53.92 → 29.72|776.14 → 201.49|
|RPSTBLASTN|× 1.716×|× 1.613×|1.057×|1.304×|45.02 → 27.92|775.41 → 194.83|

## 実配列と追加対照

|タスク|出力行|対NCBI|対前回|時間 NCBI→今回（秒）|RSS NCBI→今回（MiB）|
|---|---:|---:|---:|---:|---:|
|MegaBLAST|417,858|◎ 2.984×|1.029×|15.98 → 5.36|2918.75 → 244.25|
|BLASTN|267,720|◎ 4.027×|1.012×|21.61 → 5.37|490.53 → 92.40|
|BLASTN-short|68,593|◎ 2.932×|1.701×|18.15 → 6.19|307.87 → 52.95|
|BLASTP|50,373|◎ 2.919×|1.010×|29.99 → 10.27|118.38 → 43.46|
|BLASTP-short|139,274|◎ 2.588×|1.032×|31.84 → 12.30|183.14 → 74.04|
|TBLASTN|19,087|◎ 2.629×|1.019×|22.51 → 8.56|194.84 → 40.83|
|TBLASTX|70,886|× 1.663×|1.016×|23.83 → 14.33|166.29 → 50.09|
|PSI-BLAST|76,473|× 1.187×|1.010×|47.03 → 39.61|88.98 → 26.10|
|RPS-BLAST|769|× 1.223×|1.073×|74.77 → 61.15|763.88 → 204.27|
|RPSTBLASTN|256|× 1.605×|1.088×|35.52 → 22.13|760.17 → 197.86|

末尾のRPS・RPSTは、合成Bのスコア行の種類を増やした追加対照である。実配列の8条件には含めていない。

## 前回版と比較した変化

- 合成Aで3回とも前回版の最短時間を下回ったのはBLASTN-short、RMBlastN、BLASTP-short、TBLASTX、RPS-BLAST、RPSTBLASTN。逆に3回とも前回版の最長時間を上回ったのはBLASTX、BLASTX-fast、PSI-BLAST。
- 合成Bで3回とも前回版の最短時間を下回ったのはMegaBLAST、BLASTN、BLASTN-short、BLASTP-short、TBLASTN、DELTA-BLAST、RPS-BLAST、RPSTBLASTN。逆に3回とも前回版の最長時間を上回ったのはDC-MegaBLAST。
- 実配列で3回とも前回版の最短時間を下回ったのはMegaBLAST、BLASTN-short、BLASTP、BLASTP-short、TBLASTX、PSI-BLAST。逆に3回とも前回版の最長時間を上回ったのは該当なし。
- 追加対照で3回とも前回版の最短時間を下回ったのはRPS-BLAST、RPSTBLASTN。逆に3回とも前回版の最長時間を上回ったのは該当なし。

## 改善幅と残る課題

**優先して単独で検証する候補はBLASTN-shortの改修。** 24塩基のクエリで、合成Aは前回の5.81秒から3.12秒、Bは18.99秒から9.70秒、実配列は10.53秒から6.19秒に短縮した。3条件とも、今回の最長時間が前回の最短時間を下回った。BでのピークRSSはNCBIが2,860.8 MiB、前回版が56.5 MiB、今回版が57.0 MiB。NCBIとの差の大部分は以前からの省メモリ化による。短鎖検索の追加変更は速度に効いた。

**2倍の境界に近い結果には余裕が少ない。** 合成BのRMBlastNは中央値では2.011倍で、NCBI最短49.061秒を今回最長24.580秒で割ると1.996倍。TBLASTNは前回の15.79秒から15.22秒に短縮したが、目標の15.01秒まで約0.20秒残った。前回の公開値を別のマシンでそのまま再現できるとは限らない。追加の対照試験でもRPS-BLASTは前回比1.07倍、RPSTBLASTNは1.09倍だった。NCBI比ではそれぞれ1.22倍、1.60倍にとどまった。

**一律の高速化は確認できなかった。** 合成AのPSI-BLASTは前回の14.53秒から14.78秒に延び、3回の範囲も重ならなかった。合成BのBLASTP-fastでは前回比2.3%延長し、3回の範囲は重なった。BのDELTAは今回25.78秒で前回から9.0%短縮したが、RSSはdevの445.8 MiBから500.5 MiBに増えている。NCBIの512.2 MiBとの差も小さい。

**実配列で未達の2タスクは、時間の使い方が異なる。** TBLASTXは経過14.33秒に対してCPU時間の中央値が約3.95コア分。NCBI比2倍には11.91秒まで約17%の短縮が必要で、4 vCPUの空き時間だけでは補えない。PSI-BLASTは経過39.61秒に対して約2.58コア分で、目標の23.52秒まで約41%の短縮が必要になる。どちらもスレッド数の指定は4。CPU時間と経過時間の中央値の比は処理の並列度の目安であり、各段階の時間を直接測ったものではない。

**省メモリの判定は指標に依存する。** 合成Bの全17件でピークRSSがNCBIを下回った一方、サンプリングした匿名メモリも小さかったのは13件だった。BLASTP-short、BLASTX、TBLASTX、PSI-BLASTの4件では匿名メモリが増えた。実配列では全8件で両指標が下がった。合成Bで出力一致、速度2倍、RSS低下、匿名メモリ低下の4条件を満たしたのは6件だった。


## 実装

[前回の実行版](https://github.com/satoshikawato/LOSAT/tree/d887b57a85d9ea3a0a70398603c2fba583ba6121)とRustコードが同じ[前回の報告コミット](https://github.com/satoshikawato/LOSAT/tree/d7c84b70efd066d2abbddc064dd0a9d3dbbcd1b3)から分岐した。[今回の追加差分](https://github.com/satoshikawato/LOSAT/compare/d7c84b70efd066d2abbddc064dd0a9d3dbbcd1b3...f93ab2318ac9d138a25101823ac0dfe571c36914)はRustの25ファイル。[dev からの累積差分](https://github.com/satoshikawato/LOSAT/compare/b86a9f5e6cc8a45364b72d080e2947888c995a67...f93ab2318ac9d138a25101823ac0dfe571c36914)はRustの63ファイル。検索はすべてRustで実行し、AVX-512専用コードは加えていない。NCBIプログラムは入力準備と比較用に使った。

|対象|減らした処理|元の処理を保つ条件と追加コスト|
|---|---|---|
|[BLASTN・短鎖](../../LOSAT/src/algorithm/blastn/blast_engine/na_scan.rs)|同じ語の左右8塩基を展開する処理を複数の位置で共有した。全コンテキストで閾値が等しい場合、ヒットの保存時まで所属の検索を遅らせる。|両側で得点低下による停止が確実で、得点の上限が閾値に届かない場合だけ棄却する。計算できない端や対象外の行列では通常の伸長に戻る。棄却時にも対角表を更新する。|
|[BLASTP-short](../../LOSAT/src/algorithm/blastp/x_ungapped_sent.rs)|2残基語の先頭が正の得点なら、逆向きに調べ直す区間を確定し、同じ得点表の再読を省いた。|先頭の得点が0以下のときは元の処理を使い、同点の位置選択を保つ。通常のタンパク質検索系が使うAVX2の対角判定でも、フラグの符号ビットを直接使った。|
|[TBLASTN](../../LOSAT/src/algorithm/tblastn/search_init.rs)|64位置ごとに所属クエリと境界を16ビットで記録し、検索中の二分探索を減らした。|複数の境界がある領域などは二分探索を残す。追加メモリの上限はバッチあたり32 KiB。|
|[TBLASTX](../../LOSAT/src/algorithm/tblastx/x_tbx_hitbf.rs)|3残基語のヒット2件の対角判定をまとめた。|16ビットの相対位置表を使う経路に限定した。伸長が必要な場合は元の順序で処理し、重複する位置も保持する。|
|[PSI・DELTA](../../LOSAT/src/algorithm/pssm_search/lookup.rs)|最初の3件を検索表に直接書き、4件目で可変長の配列を確保する。不要だった2ヒット検索用のバッファを削減し、対角判定を1回にまとめた。|長い位置列は全件を元の順序で保持する。DELTAは並列処理の分割を調整し、統合順は維持する。PSIは前回のメモリ増を避けるため、独立クエリの同時処理を増やしていない。|
|[RPS・RPST](../../LOSAT/src/algorithm/rps_search/bucket_pair.rs)|最初の3残基を採点した値を逆向きの伸長でも使う。|行数が異なるエイリアス用の経路には既存の伸長を残した。得点の更新順、同点の扱い、停止判定は1残基ずつ維持する。|

実験ブランチ上で複数の変更を合わせた測定であり、個々の変更による寄与は分離していない。製品版への採用、切替機構の登録、全プラットフォームでの検証は別途必要になる。

## 測定条件と解釈

- Linux x86-64 の4 vCPUで、NCBI BLAST+ 2.17.0+、dev、前回版、今回版を同一ジョブ内で直列実行した。タスク間ではCPUが異なる場合があり、各表の末尾に記録した。Rust 1.92.0、通常のreleaseプロファイルを使用。NCBIの配布物の検証方法は[前回と同じ](../joined_scans_20261212/oracle.sh)。
- 同一の事前構築済みDBを使う。DB作成時間は検索時間から除外した。各版で1回のウォームアップと3回の本計測を行った。測定記録のN、D、P、LはそれぞれNCBI、dev、前回、今回を示す。計時順はNDPL、LPND、PLDN。起動からファイル出力を含むプロセス終了までを測った。
- 4スレッドを指定し、標準の表形式（outfmt 6）、E-value 0.001で比較した。通常入力のPSIとDELTAは3反復を指定。別にNCBI 1スレッドを1回実行した。出力の行数、バイト数、SHA-256で全行の順序を含めて照合し、並べ替えや数値丸めを行っていない。標準エラーは別に記録した。その他の出力形式の互換性は判定していない。
- 速度比は比較元の経過時間の中央値を今回版の中央値で割った値。ピークRSSは Linux の wait4 で取得した。3条件はNCBI 1・4スレッドとの出力一致、2倍以上の速度、ピークRSS中央値がNCBI未満。厳しい判定ではNCBIの最小時間と今回版の最大時間、NCBIの最小RSSと今回版の最大RSSで比較した。範囲は信頼区間ではない。
- RSSにはファイル由来のページも含む。匿名メモリとファイル由来の常駐量は約2 msごとのサンプリング値で、同時刻の最大値とは限らない。短いピークを見逃す可能性がある。小規模な測定では呼び出し元のメモリがRSSの下限になることもある。
- [合成入力](../joined_scans_20261212/inputs.py)は前回と同じ固定シード。Bは全17タスクでAよりクエリと主DBの件数・総長が大きい。DELTAの補助DBは6,400件に固定した。RPS用の[合成プロファイル](../joined_scans_20261212/profile_inputs.py)は実際のCDDとは異なる。
- [実配列の抽出](reference.py)には Ensembl release 113 のゼブラフィッシュ GRCz11 の[タンパク質](https://ftp.ensembl.org/pub/release-113/fasta/danio_rerio/pep/)と[cDNA](https://ftp.ensembl.org/pub/release-113/fasta/danio_rerio/cdna/)を使った。DBには全レコードを収録し、識別子を連番に置き換えた。クエリは必要長を満たすレコードから固定シードで抽出した一定長の連続区間。TBLASTNはタンパク質断片とcDNA、他は同じ集合からの検索。異種間の検索、巨大な単一配列、core_ntやUniRef50のI/Oは再現していない。


## 検証記録

- [ネイティブのビルドとテスト](https://github.com/satoshikawato/LOSAT/actions/runs/49073855700)で全機能を有効にしたライブラリテスト6,356件が成功。失敗0件、無視指定28件。WASIコンパイル、全ターゲット・全機能のClippyと整形検査も通過した。
- [リポジトリ全体の検査とWASI試験](https://github.com/satoshikawato/LOSAT/actions/runs/49074379025)で、プログラム間の依存、ソースの引用、浮動小数点の扱いなどを確認。引用の指摘は0件。変更されたソースのみで検査した際の9件は、リポジトリ全体でRust識別子を解決すると消えた。NCBIの参照用ミラーの指定コミットを直接取得できなかったため、実装の照合には[NCBI公開ソース](https://github.com/ncbi/ncbi-cxx-toolkit-public/tree/af393bc9ff24bdd0ac77a8d88a8adf66c887cacb/src/algo/blast/core)とリポジトリの行番号表を使った。ソースツリー全体の同一性は未確認。
- [ネイティブ境界試験](edge.json)は18条件、4,132行。NCBI 1スレッド、dev 4スレッド、今回版1・4スレッドでの照合。[シリアルWASI](wasi.json)は7条件、1,263行すべてでNCBI 1スレッドに一致。WASIには開発用プロファイルで最適化レベル1を指定し、性能値には含めていない。WASIの全タスクとマルチスレッド版、他OS、全結合テストは対象外。
- 今回版のLinux実行ファイルのSHA-256は `40ae61882123d52ebeea3dddbd2dc6b8b5b78560cd2fdbbdb8fbcdd1d0fe5fd3`。[比較バイナリと実配列の検証](https://github.com/satoshikawato/LOSAT/actions/runs/49073503841)でdevと前回版のビルドを照合した。
- 同じ条件の4実装の実行記録を[合成A・追加形式](main.json)、[合成B](large.json)、[実配列](fish.json)、[多様なスコア行](diverse.json)に収めた。各ジョブの `raw` はウォームアップ4回、本計測12回、NCBIだけの1スレッド照合1回。計48条件で816プロセス。条件ごとに1回分ずつ数えると出力は合計1,297,353行。48条件すべてで4実装とNCBI 1スレッドの標準出力および標準エラーがそれぞれ一致し、ピークRSS中央値も今回版がNCBIを下回った。診断メッセージはSHA-256を別に記録した。

## 再現方法

この実験ブランチを履歴ごと取得し、本ディレクトリから `python3 audit.py` を実行すると記録を検算し、MarkdownとTSVを再生成できる。TSVの所要時間とCPU時間は秒、メモリはKiB。前日の測定値の読み込みは配列と実行ファイルのハッシュ、NCBI 1スレッド出力の一致を調べるために限る。

再計測はLinux、Python 3.11以上、Rust 1.92.0をインストールしたrustup、PATH上のNCBI BLAST+ 2.17.0+を使う。各コマンドに新規の作業ディレクトリを指定する。[reproduce.sh](reproduce.sh)は3つのコミットを個別に展開してビルドする。実配列を選択したときはEnsemblから取得し、SHA-256を確認する。

```bash
bash reproduce.sh short /tmp/losat-short-b large
bash reproduce.sh psi /tmp/losat-psi-a main
bash reproduce.sh ps /tmp/losat-ps-fish fish
bash reproduce.sh rps /tmp/losat-rps-wide diverse
```

- 合成Aでは `mega nucl dc short rm p pf ps x xf tn tf tx psi delta profiles extra`、合成Bでは `extra` を外し `profiles` を `rps` と `rpst` に分ける。実配列では `mega nucl short p ps tn tx psi` を使う。各コマンドの引数は[run.py](run.py)に記載した。
- [ビルド時](https://github.com/satoshikawato/LOSAT/blob/f93ab2318ac9d138a25101823ac0dfe571c36914/.github/workflows/experimental-bounded-scans.yml)と[比較時](https://github.com/satoshikawato/LOSAT/blob/ebbbd45d3ba6652075b23a922124c3790798b3e7/.github/workflows/experimental-bounded-scans.yml)の実行設定をコミットで固定した。実験専用の自動実行設定は計測後に除去した。
- 変更を確認するには次のコマンドでRustソースだけを抽出できる。devからの差分を逆適用・再適用し、全変更ファイルのGitオブジェクトIDを照合した。

```bash
git diff --full-index b86a9f5e6cc8a45364b72d080e2947888c995a67 f93ab2318ac9d138a25101823ac0dfe571c36914 -- LOSAT/src > bounded-scans.patch
git diff --full-index d887b57a85d9ea3a0a70398603c2fba583ba6121 f93ab2318ac9d138a25101823ac0dfe571c36914 -- LOSAT/src > bounded-scans-increment.patch
```
