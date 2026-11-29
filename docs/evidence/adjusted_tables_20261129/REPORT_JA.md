# LOSAT 実検索統合実験 — adjusted-matrix table cache

実施日：2026年11月29日（日本時間）。

## 結果

**実際のRust検索本体へ試作を組み込み、通常リリース版で測定したが、検索全体の高速化は得られなかった。DIAMOND並みの速度という目標は未達である。**

E. coli K-12 MG1655の4,321タンパク質、計1,350,042残基の自己検索では、変更版OFFの中央値27.297476秒に対し、ONは27.548381秒だった。ONは0.919%長く、固定した元実装の27.339707秒に対しても改善していない。最大RSSの中央値はOFF 90.887 MiB、ON 90.645 MiBで、この小差をメモリ削減の成果とはしない。

同じrunnerで測ったDIAMOND 2.2.9はdefaultが2.130494秒、sensitiveが9.308199秒。ただし出力の内容・行数はLOSAT/NCBIと異なるため、同一出力・同等感度の比較とはしない。今回の結果を「DIAMOND級」「大幅高速化」と呼ぶ根拠はない。

本試作は既定OFFの実験として保存する。共通seed search engineを完成させたものではなく、組成補正後のDPで使うスコア表の再構築を減らす試作である。

根拠：[正式計測の成功job](https://github.com/satoshikawato/LOSAT/actions/runs/46232574194/job/141251439169)。以下の数表は元の全測定レコードから再計算し、独立監査でも確認した。試験結果、集計方法、検証範囲を分けて記載する。

## 実装したもの

従来の組成補正後の行列は、DPの呼び出しごとに既存のSIMD用表へ変換される。今回、各`GapAlignScratch`へ最大1件のキャッシュを設け、同一行列が続くときにその表を再利用するようにした。

- キーは28×28個の`i32`、計784要素すべて。ポインタやハッシュだけでは一致と判断しない。
- 保存する値は元の行列、既存のSIMD表、最大スコア、有効性フラグ。DPの結果、候補、HSP、traceback状態は保存しない。
- 保持量は使用した作業領域ごとに約6.1 KiBと管理用ポインタ。入力全体や全HSPに比例する無制限のキャッシュは作らない。これは追加キャッシュの上限であり、検索全体のメモリ上限ではない。
- 既存の表現範囲に入らない行列は元の行単位処理に戻す。`-32768`の曖昧値に対する既存のwide-lane判定とscalar fallbackも残す。
- gap penalty、X-drop、配列、走査方向、DP行・tracebackのリセットは従来どおり毎回渡す。候補削減やスコアの近似は行わない。
- `LOSAT_X_DPADJTABLE=1`で有効化し、それ以外では従来の経路を使う。値はプロセスごとに一度読む。

BLASTP・BLASTX・TBLASTNの組成補正後の処理は、共有されているprotein DP wrapperを通る。TBLASTXには今回のキャッシュによる直接の高速化は期待しないが、共通コード変更に対する回帰比較へ含めた。

変更ファイルは`LOSAT/src/utils/xdrop_simd.rs`、`LOSAT/src/utils/xstats.rs`、`LOSAT/src/algorithm/blastp/gapalign.rs`、新規単体テスト、および診断の説明。さらに`blastp/blast_engine.rs`へ既存の子query blockタイマーを表示する診断を加えた。これは`LOSAT_TIMING`が有効な場合だけ動き、新しいhot-loop計時や検索状態の変更は加えていない。

## 比較したソースと条件

| 項目 | 固定値 |
|---|---|
| 元実装 | `f58753e096b9f7e2d7021c7cec650f79d821eca6` |
| 正式計測・診断の候補 | `909486b78e1ea5f731072f63cac073dfdbece43c` |
| 補助再検証の実行commit | `e7ea5973f9e1fa4a57c816e6430e6d88ff96f7bd` |
| 正式候補と補助再検証のLOSAT tree | `6d2e914ee3f06173350feab36a4b790b77606d88`、fmt実行前は完全一致 |
| CPU | Intel Xeon 6975P-C、CPU 0へ固定、検索1 thread |
| Rust | 1.92.0 |
| 正式ビルド | `cargo build --release --locked --bin losat`、diagnostics/xstats featureなし |
| 速度比較 | 各条件でwarmup 1回、保持する計測3回、実行順を回転 |
| DB | 事前作成、DB作成時間は検索時間と分離 |
| NCBI | BLAST+ 2.17.0、各ケース1回のlive出力oracle。今回の正式速度集計には含めない |
| DIAMOND | 2.2.9、E. coli BLASTPのdefaultとsensitiveを別々に測定 |
| 検索設定 | outfmt 6、BLOSUM62、word size 3、E-value 10、max_target_seqs 500、翻訳genetic code 1 |

OFFとONは同じ候補バイナリを使い、実験変数だけを変えた。通常計測ではほかの`LOSAT_*`環境変数を消している。元実装のバイナリSHA256は`f729b631e83ad7aa65d98c1050b204123c0b60cede43531e56c1212c652e5e4a`、候補は`de504bb80d47ff0970c468cffb76b84ebe65ec4e3459522ecd138ee4fde08f0f`。baselineのbuild cacheはヒットしたが実行ファイルがなかったため、同じ条件で再ビルドし、この固定hashとの一致を確認した。

ウイルス4モードの入力はrepositoryの`MjeNMV`をquery、`MeenMJNV`をsubjectとするprotein/nucleotide FASTA。E. coliは`cdanielmachado/carveme@5b25ce504de41060fb5dbaf4c87e13627c650632`の`carveme/data/benchmark/fasta/Ecoli_K12_MG1655.faa`を固定し、SHA256 `295d1df9c925468db10e67919b20e36ac6217b539785b0284544bb83c6c8978f`で照合した。


## 正式計測：全 CLI の wall time

同じ Intel Xeon 6975P-C runner、CPU 0、1 thread、事前作成 DB。各 case・engine は warmup 1回＋測定3回。各値は **中央値 [最小, 最大]、秒**。固定 baseline は `f58753e096b9f7e2d7021c7cec650f79d821eca6`。候補 OFF/ON は同じ通常 release バイナリで switch だけを変更しています。正式計測に `LOSAT_TIMING`・xstats は含みません。

| ケース | 固定 baseline | 候補 OFF | 候補 ON | ON の時間変化（対 OFF） |
|---|---:|---:|---:|---:|
| ウイルス BLASTP | 1.6809 [1.6747, 1.6882] | 1.6862 [1.6842, 1.6900] | 1.6777 [1.6755, 1.6799] | -0.50% |
| ウイルス BLASTX | 0.6120 [0.6120, 0.6147] | 0.6156 [0.6136, 0.6157] | 0.6194 [0.6177, 0.6200] | +0.61% |
| ウイルス TBLASTN | 0.6653 [0.6649, 0.6668] | 0.6712 [0.6692, 0.6718] | 0.6781 [0.6772, 0.6920] | +1.03% |
| ウイルス TBLASTX | 1.5338 [1.5322, 1.6056] | 1.5373 [1.5371, 1.6038] | 1.5384 [1.5365, 1.5395] | +0.07% |
| Ecoli 自己検索 BLASTP | 27.3397 [27.2532, 27.3787] | 27.2975 [27.2742, 27.3614] | 27.5484 [27.5204, 27.5541] | +0.92% |

時間変化の正値は遅くなったことを表します。Ecoli は OFF 27.297476 秒から ON 27.548381 秒へ約0.251秒、0.919%増えました。固定 baseline に対しても ON は0.763%増です。ウイルス BLASTP の中央値は0.50%短くなりましたが、全体を通した採用根拠となる高速化は得られていません。3測定の範囲は観測範囲であり、信頼区間ではありません。

## 正式計測：最大 RSS

**中央値 [最小, 最大]、MiB**。元の GNU time 値は KiB で保存し、ここでは1024で除算しています。各検索プロセスの最大 RSS であり、job 全体や OS page cache の使用量ではありません。

| ケース | 固定 baseline | 候補 OFF | 候補 ON |
|---|---:|---:|---:|
| ウイルス BLASTP | 27.043 [26.957, 27.051] | 27.152 [27.102, 27.156] | 27.184 [27.027, 27.195] |
| ウイルス BLASTX | 21.676 [21.277, 21.730] | 21.680 [21.555, 21.727] | 22.207 [19.449, 22.258] |
| ウイルス TBLASTN | 19.000 [18.738, 19.094] | 18.887 [18.773, 18.988] | 18.586 [17.391, 18.871] |
| ウイルス TBLASTX | 47.816 [46.555, 48.219] | 48.195 [48.172, 48.250] | 48.105 [48.102, 48.410] |
| Ecoli 自己検索 BLASTP | 90.723 [90.668, 90.832] | 90.887 [90.859, 90.949] | 90.645 [90.512, 90.953] |

Ecoli の ON−OFF の中央値差は −248 KiB（約−0.24 MiB）です。この小さな process RSS 差を、低メモリ化の成果とは扱いません。

## Ecoli：DIAMOND との同一 runner 比較

| engine | wall 秒：中央値 [最小, 最大] | RSS MiB：中央値 [最小, 最大] | 出力行数 |
|---|---:|---:|---:|
| 固定 baseline | 27.3397 [27.2532, 27.3787] | 90.723 [90.668, 90.832] | 65,690 |
| 候補 OFF | 27.2975 [27.2742, 27.3614] | 90.887 [90.859, 90.949] | 65,690 |
| 候補 ON | 27.5484 [27.5204, 27.5541] | 90.645 [90.512, 90.953] | 65,690 |
| DIAMOND default | 2.1305 [2.1300, 2.1328] | 20.605 [20.551, 20.656] | 9,005 |
| DIAMOND sensitive | 9.3082 [9.2816, 9.3190] | 23.988 [23.980, 24.047] | 18,779 |

候補 ON の時間は DIAMOND default の12.93倍、sensitive の2.96倍でした。固定 baseline はそれぞれ12.83倍、2.94倍です。DIAMOND の出力 hash は LOSAT/NCBI と異なります。この表はアルゴリズムの比較であり、同一出力・同等感度の比較ではありません。行数だけから生物学的な感度や正解率を判断しません。NCBI は各 case の live oracle として1回だけ実行し、その時間は正式速度表に含めていません。

## 追加 profile：排他的な段階別時間

candidate OFF に `LOSAT_TIMING=1` を加えた、正式計測とは別の1回です。分母はこの run の `common.since_start = 27.197秒`。外部 wall は27.203849秒です。query block は27個で、4321 queryを順番どおり一度ずつ覆い、scan と preliminary gapped の call は各116,667回でした。

| 排他的な区間 | 秒 | この run 全体の割合 |
|---|---:|---:|
| lookup/context setup | 0.583 | 2.14% |
| DB preliminary 全体＋親の最終 preliminary sort | 14.645 | 53.85% |
| kappa/redo | 11.672 | 42.92% |
| finalization | 0.054 | 0.20% |
| output | 0.150 | 0.55% |
| その他 | 0.093 | 0.34% |

DB preliminary の14.645秒は、子 block の `prelim_merge_sort` 合計14.639秒と、親の最終 sort 0.006秒です。次の3行は **この14.645秒の内訳** であり、上表へ再加算しません。

| DB preliminary 内の区間 | 秒 | 全検索27.197秒に対する割合 |
|---|---:|---:|
| scan・two-hit・ungapped extension | 11.368 | 41.80% |
| preliminary gapped DP | 2.756 | 10.13% |
| その他の preliminary 処理・親の sort | 0.521 | 1.92% |

`scan_ungapped` の11.368秒は pure seed の時間ではありません。`kappa_redo` の11.672秒も CBS だけ、あるいは今回の adjusted-table 準備だけの時間ではありません。`common.search` は26.769秒の区間 union、`search_sum` は41.423秒の nested sum です。差14.654秒を別段階として足しません。global lookup 0.583秒は親0.243秒＋子0.340秒で、親の値をさらに加算しません。タイマーは0.001秒丸めなので、27 blockの合計には丸め誤差があります。

## 同一 profile run に基づく条件付き Amdahl 計算

他区間の時間を固定し、対象区間を何倍にするかだけを変える計算です。実際に達成した倍率や、将来の全アルゴリズムに対する下限の証明ではありません。分母に正式計測の中央値を混ぜていません。

| 仮定 | 全検索の倍率 |
|---|---:|
| scan・two-hit・ungapped extension をすべて0にする | 1.718× |
| 上記と lookup/context setup をすべて0にする | 1.784× |
| DB preliminary 全体と lookup をすべて0にする | 2.272× |
| kappa/redo 全体を2倍にする | 1.273× |
| kappa/redo 全体を0にする | 1.752× |
| kappa/redo をそのまま残し、それ以外をすべて0にする | 2.330× |

seed だけの改善に有利な仮定でも、ungapped extension まで含む11.368秒を全消去した上限は1.718倍です。今回の cache が短縮し得るのは kappa/redo 内の一部なので、42.92%という段階全体の比率を cache の改善可能率へ置き換えません。

## 検証範囲と補助検証の扱い

正式比較では、指定した outfmt 6・BLOSUM62・word size 3・E-value 10・max_target_seqs 500・1 thread（翻訳は genetic code 1）の **5ケース** が、live NCBI BLAST+ 2.17.0 と既存 wording mapping 後の exit code、出力ファイル、stdout、stderr に一致しました。これはこの設定の5ケースへの確認であり、全オプション・全データへの一般的な互換性認証ではありません。測定反復や unit 内の小入力を生物学的ケース数へ追加しません。

元の native/WASI 補助 job は2件とも、同じ短い test filter が BLASTN と BLASTP の既存 wrapper test に一致したため、2 passed を expected 1 とした helper の判定で停止しました。実 command は両方とも exit 0・2 passed/0 failed、先行の adjusted-table 3 tests も OFF で成功しています。しかし ON と本番経路での cache-use 確認はそこで未実行だったため、元 job 全体を PASS とは扱いません。失敗 artifact は保存しています。

補助再検証は実行 commit `e7ea5973f9e1fa4a57c816e6430e6d88ff96f7bd` で成功しました。正式計測 `909486b…` と比較した full LOSAT tree OID は双方 `6d2e914ee3f06173350feab36a4b790b77606d88`、git diff の終了コードは0です。選択15ファイルの fmt 前 hash、および正式計測と共通する10ファイルの hash も一致しました。native は `LOSAT/src/utils/xdrop_adjtable_tests.rs` 1個だけを cargo fmt した後に検査し、production source は変更していません。WASI は snapshot 間の source bytes 変更なしです。

native と WASI の両方で、OFF/ON それぞれについて追加3 unit と完全修飾名で指定した既存 protein wrapper 1 test が PASS しました。実 stdout の passed 数と test 名も照合しています。これは小入力による実装検証であり、上記の生物学的5ケースに加算しません。WASI では同じウイルス BLASTP ケースを live NCBI に照合し、OFF/ON それぞれの出力と stderr、および OFF/ON 間の一致を確認しました。これも新しい独立した生物学的ケースではありません。

### 本番経路での cache 再利用

別の診断ビルドによる Ecoli 自己検索です。下表は JSON だけでなく、生 stderr を再解析して照合しています。診断 run の時間は正式速度表へ含めません。

| switch | DP_ADJTABLE_BUILDS | DP_ADJTABLE_HITS | DP_ADJTABLE_DECLINED |
|---|---:|---:|---:|
| OFF | 0 | 0 | 0 |
| ON | 191,287 | 214,905 | 0 |

ON では実際に214,905回の再利用が発生しています。build＋hit に対する hit の割合は52.91%です。それでも通常 release の全 CLI 計測は改善せず、Ecoli の ON は OFF より0.919%遅い中央値でした。cache 対象処理だけの時間は計測していないため、段階全体の kappa/redo 時間から cache の節約量や追加コストを断定しません。native の診断出力は両 switch とも正式比較と同じ canonical hash で、OFF/ON の出力 byte 比較も一致しています。


## この結果が設計判断へ与える意味

今回のキャッシュは、既存の候補列挙、組成補正、DP本体を残して表の準備だけを減らす。実検索で改善が出なかった以上、この変更を大幅高速化の解として採用しない。キャッシュへ到達したかどうかと、検索全体が速くなったかどうかは別々の証拠で判定する。

追加診断では、全27.197秒のうち、scan・two-hit・ungapped extensionに11.368秒、kappa/redoに11.672秒がかかっていた。lookupとDB preliminary全体を消すという非常に有利な仮定でも、同じrunで11.969秒が残る。したがって、この入力について前段だけの高速化で大きな総合倍率を達成する設計には限界がある。

大きな改善を目指す次の実装では、前段の大量hitを1件ずつ扱う量と、後段の組成補正・再アラインメントをそれぞれ減らす必要がある。今回の`x_bpdiag`は3,574,249,526 batched hitsと156,438,401 candidatesを記録した。ただしこれはこの実装の診断カウンタであり、すべてが独立した生物学的hitを意味するものではない。kappa/redoの11.672秒をすべてCBSの時間と解釈することもできない。次の構造変更の対象を決めるには、この後段の内訳がなお必要である。

NCBI互換を維持するには、候補・diagonal state・extensionを呼ぶ順序に依存する判断、HSPの保持・整列、統計値と出力を保存する必要がある。単にDIAMONDのseedや候補削減条件へ置き換えた速さを、本要件の達成とはしない。一方、この試験は「NCBI互換のままDIAMOND級にすることが理論上不可能」と証明したものでもない。**検証した今回の構造変更が、その目標に寄与しなかった**という結論である。

## 検証の限界

- 4モードを含む指定5検索ケースで確認した。大規模な複数ゲノム・メタゲノムDBや、数百万queryに対するスケーリングは今回測っていない。
- 正式速度比較はLinux x86-64の同一runner、1 threadで行った。多thread、NUMA、別CPUへの速度保証はしない。
- NativeとWASIの共通DP単体検証と、選択した全検索の検証を区別する。WASIで全4モード・全optionを一般認証したという意味ではない。
- 3回の計測はすべて保持している。min-maxは観測範囲であり信頼区間ではない。都合のよい試行の選択や追加測定による結果の入れ替えはしていない。
- 原出力全体をartifactへ複製せず、runner上で完全なbyte比較を行った結果、hash、件数、command、環境、終了状態、stderrを保存した。回収後の独立監査はこれらの証拠とraw計測を再照合しており、保存されていない全出力を再比較したとは主張しない。

## 参照元と再現

実装と計測スクリプトは[実験ブランチ](https://github.com/satoshikawato/LOSAT/tree/experiment/ncbi-compatible-integrated-20261129)にある。正式測定の対象は上記の`909486b…`に固定され、後続の単体テスト整形・報告書・証拠保存の変更と区別する。検索の実装にNCBIバイナリ、NCBIライブラリ、FFI、外部BLAST subprocessを追加していない。NCBIは比較用oracleとしてのみ実行した。

今回確認したNCBIの参照は、公式`ncbi/ncbi-cxx-toolkit-public@af393bc9ff24bdd0ac77a8d88a8adf66c887cacb`の`src/algo/blast/core/blast_gapalign.c`。repositoryが指定する`598d8ae6…`の参照は取得できなかったため、公式側の同じ行列アクセスと既存LOSAT変換を検査した。元のpinとのファイル全体・tree全体の同一性を確認したという主張はしない。詳細は`ADJUSTED_TABLES_NOTES.md`と`adjusted_tables_provenance.json`に記録している。

手元で通常ビルドを作り、同じ引数でOFFとONを切り替える最小形は次のとおり。

```sh
cd LOSAT
cargo build --release --locked --bin losat
LOSAT_X_DPADJTABLE=0 target/release/losat blastp -query query.faa -db subject_db -outfmt 6 -num_threads 1 -evalue 10 -max_target_seqs 500 -matrix BLOSUM62 -word_size 3 -out off.tsv
LOSAT_X_DPADJTABLE=1 target/release/losat blastp -query query.faa -db subject_db -outfmt 6 -num_threads 1 -evalue 10 -max_target_seqs 500 -matrix BLOSUM62 -word_size 3 -out on.tsv
cmp off.tsv on.tsv
```

正式比較の全引数・準備手順は`experiments/integrated_20261129/ci_candidate.py`と、履歴上の`.github/workflows/experimental-integrated-candidate.yml`にある。補助再検証は`docs/evidence/adjusted_tables_20261129/ci_auxiliary_recheck.py`と`e7ea5973…`の専用workflowに固定されている。完了した単発の実験workflowは証拠の`workflows/`へ保全し、以後の報告書編集で重い計測が自動再実行されないようにする。

生の証拠ZIP、ファイルごとのhash、実行IDとcommitの対応は、同じ証拠ディレクトリの`README.md`、`MANIFEST.tsv`、archive manifestを参照する。失敗した最初の補助jobの証拠も、修正版による再検証と区別して残す。

主要な実行記録：

- [Native／WASI補助再検証の成功run](https://github.com/satoshikawato/LOSAT/actions/runs/46234403264)
- [全証拠の一覧とmanifest](https://github.com/satoshikawato/LOSAT/blob/experiment/ncbi-compatible-integrated-20261129/docs/evidence/adjusted_tables_20261129/README.md)
