# LOSAT Web GUI 総合実装計画

状態：**S01（W0）から S07++（E2f）までは完了条件を満たした（[W0](evidence/losat_web_w0/README.md)、[E1a](evidence/losat_web_e1a/README.md)、[E1b](evidence/losat_web_e1b/README.md)、[E1c](evidence/losat_web_e1c/README.md)、[E1d](evidence/losat_web_e1d/README.md)、[E2a-1・E2a-2](evidence/losat_web_e2a/README.md)、[E2c](evidence/losat_web_e2c/README.md)、[E2f](evidence/losat_web_e2f/README.md) のゲート記録。アプリ側の S10（W2）も完了した（[W2](evidence/losat_web_w2/README.md)）。E1a〜E1c の V-PERF の判断と、E1c の CLI の 2 つの振る舞いの差は、2026-10-02 に保守者が記録どおり承認した（DW-13））。`PD-LOSAT-WEB-APP-BOUNDARY` は 2026-09-29 に承認された。S07+++ と S07+++b（E2g）も完了条件を満たした（[E2g](evidence/losat_web_e2g/README.md)。棚卸し `INVENTORY.tsv` 1015 行の一括の transpile、NCBI の不具合の扱いの保守者の判断 DW-15、独立監査は第 4 回で supported。`INVENTORY.tsv` は 2026-10-23 にリリース資産へ移動：[ARCHIVED.md](evidence/losat_web_e2g/ARCHIVED.md)）。S08・S08b（E2b：TBLASTX outfmt 0/7）も完了条件を満たした（[E2b](evidence/losat_web_e2b/README.md)。独立監査は第 3 回で supported、保守者の判断 DW-17。V-PERF の 1 case は保守者の確認待ち）。SD（E2i：BLASTN の dc-megablast と blastn-short、DW-18）も完了条件を満たした（[E2i](evidence/losat_web_e2i/README.md)。棚卸し `INVENTORY.tsv` 285 行の一括の移植、独立監査は第 1 回で 4 観点とも supported。`INVENTORY.tsv` は 2026-10-23 にリリース資産へ移動：[ARCHIVED.md](evidence/losat_web_e2i/ARCHIVED.md)）。S08+・S08+a・S08+b（E2e：BLASTP・TBLASTN・TBLASTX の既定以外の option、TD-13）も完了条件を満たした（[E2e](evidence/losat_web_e2e/README.md)。棚卸し `INVENTORY.tsv` 1063 行、sweep 3264 組で差 0、独立監査は第 2 回で 4 観点とも supported、保守者の判断 DW-19。`INVENTORY.tsv` は 2026-10-23 にリリース資産へ移動：[ARCHIVED.md](evidence/losat_web_e2e/ARCHIVED.md)）。S11（E2d：`-query_loc` / `-subject_loc`、DW-9〜DW-11）も完了条件を満たした（[E2d](evidence/losat_web_e2d/README.md)。棚卸し `INVENTORY.tsv` 248 行、範囲の fixture 53 と回帰 fixture 35 で NCBI とバイト一致、範囲の sweep 1860 件で差 0、独立監査は 4 観点と再監査 2 回、保守者の判断 DW-20。`INVENTORY.tsv` は 2026-10-23 にリリース資産へ移動：[ARCHIVED.md](evidence/losat_web_e2d/ARCHIVED.md)）。エンジン側の残りは SF（E2h、FASTA の読み方。次に行う。アプリ側の S13 と並行できる）、S09+（R2、SF の後）、SX（条件待ち）。アプリ側の S09（W1：ブラウザでの実行基盤、V-BR）と S12（W3：検索画面、研究作業と境界条件の E2E）も完了条件を満たした（[W1](evidence/losat_web_w1/README.md)、[W3](evidence/losat_web_w3/README.md)。program の表示名は保守者の判断 DW-21）。W1 が諮った 2 件（TBLASTN の R2 の進め方、協調取消の閾値）は推奨の案で決まった（DW-22）。次はアプリ側の S13（W4）。** 作成 2026-09-28、改訂 2026-10-06。

| 項目 | 内容 |
|---|---|
| 作業ブランチ | **`feature/losat-web-gui`**。エンジン側のセッションはこのブランチを使い、アプリ側のセッションは `feature/losat-web-gui-app` で行ってセッションの終わりにこのブランチへ merge する（DW-7、2026-09-30 の改訂）。基点は `origin/main` の `0627c88f5`（2026-09-28 時点の最新）。リポジトリに `dev` ブランチは無いため、`main` を基点にした |
| 作業ディレクトリ | git worktree **`/mnt/c/Users/genom/GitHub/LOSAT-web-gui`**（アプリ側は `/mnt/c/Users/genom/GitHub/LOSAT-web-gui-app`）。ブランチと作業場所の規則（新しい clone や worktree を作らない、など）は、[セッション README](losat_web_gui_sessions/README.md) の規則 1〜2 にある |
| 要求の原典 | [`docs/web/losat_web_design_v0.1.md`](web/losat_web_design_v0.1.md)（以下「設計書」）と、それを要求 ID に整理した [`docs/web/requirements_trace.tsv`](web/requirements_trace.tsv) |
| 境界の規則 | [`PD-LOSAT-WEB-APP-BOUNDARY`](product_decisions/PD-LOSAT-WEB-APP-BOUNDARY.md)、[`web/AGENTS.md`](../web/AGENTS.md) |
| セッション指示書 | [`docs/losat_web_gui_sessions/README.md`](losat_web_gui_sessions/README.md) |

---

## 0. この計画の読み方

### 0.1 背景

LOSAT は、NCBI BLAST+ を純 Rust で再実装したものである。宣言した fixture では、NCBI と出力バイトが一致することを目標にしている。Rust crate は `LOSAT/` にあり、作業規約はルートの `AGENTS.md` が定める。要点は次の 3 つ。

- 動作の権威は NCBI の C/C++ ソースだけである。
- エンジンのコードを変更するときは、該当する NCBI ソースの位置と断片をコメントに書く。
- NCBI に無い機能はエンジンに入れない。

この計画は、LOSAT をブラウザの中で動かす、インストール不要の Web アプリ（以下「LOSAT Web」）を作るためのものである。何を作るかは設計書が定める。設計書に出てくる Q001–Q060・R01–R30 は、設計書を作るときに使った質問票の回答番号で、回答そのものはリポジトリに無い。この計画ではそれらを使わず、設計書の節番号（「設計書 §2.1」）と、要求トレース表の ID（`REQ-01` など）で参照する。設計書の中で定義されている T01（設計書 §0）と D01〜D10（設計書 §17）は、そのまま使う。

### 0.2 用語

| 用語 | 意味 |
|---|---|
| outfmt 0 / 6 / 7 | BLAST+ の出力形式。0 はペアワイズのアラインメント表示、6 は表形式、7 は注釈行付きの表形式 |
| LOSATN / LOSATP / LOSATX / TLOSAN / TLOSATX | LOSAT の中の各 program の実装名。順に BLASTN、BLASTP、BLASTX、TBLASTN、TBLASTX。CLI はどれも `losat <program>` |
| LOSATX 計画・TLOSAN 計画 | BLASTX と TBLASTN の v0.2.0 の実装と認証の計画（`docs/losatx_blastx_v0.2.0_plan.md`、`docs/tlosan_tblastn_v0.2.0_plan.md`） |
| 認証済みプロファイル | NCBI との一致を記録と独立監査で確かめた、program・task・オプション・実行経路の組。記録は `docs/release/`、`docs/evidence/`、`LOSAT/tests/*manifest*.tsv` にある |
| 凍結バイト | 認証済みプロファイルで NCBI と一致すると確かめ、SHA-256 で固定した LOSAT の出力。例：`LOSAT/tests/platform_native_v010_canonical.tsv`（`PD-NCBI-PLATFORM-VARIANCE` の Gate A）、`docs/evidence/tlosan_stage_g/` |
| command / reactor | WASI の Wasm モジュールの種類。command は `_start` で一度だけ実行する。reactor は `_initialize` の後、export された関数を何度でも呼べる |
| COOP / COEP / CORP | 共有メモリ（`SharedArrayBuffer`）を使うのに必要な HTTP ヘッダー。揃うと `crossOriginIsolated` が真になる |
| OPFS | ブラウザが origin ごとに持つ、非公開のファイル領域 |
| PD | 製品決定の文書（`docs/product_decisions/`） |
| gbdraw | 同じ保守者のゲノム描画 Web アプリ（<https://github.com/satoshikawato/gbdraw>、この計画の作成時に参照したのは commit `538e9ec5`）。LOSAT の Web ABI v1 を使っている。ブラウザでの LOSAT の実行は `gbdraw/web/js/services/losat.js` と `gbdraw/web/js/workers/` にあり、threaded を使う入力の大きさの既定値は `losat.js` の `DEFAULT_THREADED_MIN_FASTA_CHARS = 500000` |
| Web ABI v1 / v2 | v1 は `LOSAT/src/web_api.rs` の `losat_web_*` で、gbdraw が使う。v2 はこの計画で新設する `losat_web2_*`（[`docs/web/abi_v2.md`](web/abi_v2.md)） |
| 計画レビュー・独立監査・画面レビュー | それぞれ `plan_critic`、`ncbi_parity_auditor`、`visual_regression_reviewer` という名前のレビュー役。定義は保守者の Codex 設定（`~/.codex/agents/`）にあり、その要点はセッション README の「レビュー」の節に書き写してある |

### 0.3 解釈の規則

1. 設計書で「確定している要求」とされたものは、§0.4 の決定で変更したものを除いて削らない。
2. 設計書で「提案」とされたもの（内部API、Worker分割、保存形式など）は、KISS と YAGNI に従って最小構成で始める。後回しにしたものには、導入する条件（トリガー）を付ける（§2.3）。
3. 検索の意味と出力バイトの権威は、NCBI BLAST だけである。Web アプリはこれを変えない。
4. 各段階の完了条件は §7 の表が正本である。セッションの指示書は、それに細部を足すことはできるが、条件を緩めることはできない。

### 0.4 保守者の決定

2026-11-05：番号を 2 つ付け替えた。2 つあった DW-12 のうち `PD-LOSAT-WEB-APP-BOUNDARY` の承認（2026-09-29）を DW-49 にし、NCBI の経路の棚卸しと一括の transpile（2026-09-30。リポジトリと PR の引用はこちら）は DW-12 のままにした。DW-45 を重ねて使っていた web app manifest（2026-11-03）は DW-50 にし、DW-45 は Web の圧縮入力のままにした。同じ日に、引用されていたのに行の無かった DW-26・DW-27・DW-41・DW-43・DW-44・DW-45・DW-46 の行を足した。DW-27 が承認した「（確認待ち）」の行（S13 の判断 1〜3）を消し、DW-25 の行に S13b の完了と承認を足した（`feature/losat-web-gui` の 141615eca と同じ形）。DW-26・DW-27 の行は、その branch にだけあった行を写したもので、DW-27 の (1)〜(3) が引く記録は dev に無い。古い PR の本文とコミットの DW-45（manifest）と DW-12（承認）は、付け替える前の番号である。

| ID | 日付 | 決定 | この計画への影響 |
|---|---|---|---|
| DW-1 | 2026-09-28 | 同一リポジトリで、規約の適用範囲を分ける | `LOSAT/` は現行の `AGENTS.md` のまま。`web/` には `web/AGENTS.md` を置き、`PD-LOSAT-WEB-APP-BOUNDARY` で、検索の意味と出力バイトを変えないアプリ機能を認める |
| DW-2 | 2026-09-28 | Vue 3 + Vite + TypeScript | gbdraw（Vue 3）と知識を共有する。アプリの状態は Vue に依存しない TS で書き、Vue は表示だけを担う |
| DW-3 | 2026-09-28 | Cloudflare で配信する | `_headers` で COOP / COEP / CORP を設定する（gbdraw と同じ）。GA4 は 5.10 |
| DW-4 | 2026-09-28 | パラメーターの初期値は BLAST+ CLI の既定値 | 画面の項目名と並びは NCBI Web BLAST に寄せ、値は CLI の既定値にする |
| DW-5 | 2026-09-28 | query ごとの途中経過は作らない | 設計書 §2.1「途中結果」行の「完了queryの結果は仮表示」、§3.1 の「完了query数」、§9.3 の仮表示を取り下げる（`REQ-09`）。結果は実行が正常に完了した後にまとめて表示する。取消・失敗した実行の結果を破棄する規則は維持する（`REQ-10`） |
| DW-6 | 2026-09-28 | outfmt 0 の不足分はこのブランチで整備する | BLASTN の outfmt 0、TBLASTX の outfmt 0 と 7 を NCBI から移植する（§7 の S06〜S08） |
| DW-7 | 2026-09-28、改訂 2026-09-30 | エンジン側とアプリ側の 2 本まで | セッションは、エンジン側（`LOSAT/`・`web/adapter/` を変えるもの）とアプリ側（`web/app/` だけを変えるもの）の 2 本までを並行して、それぞれの中では表の順に 1 つずつ実行する。アプリ側は別の worktree とブランチで行い、セッションの終わりにエンジン側のブランチへ merge する。V-PERF を測る間はアプリ側の試験を止める（2026-09-30、保守者の承認。当初は単一ブランチ・単一 worktree で 1 つずつ） |
| DW-8 | 2026-09-29 | 前処理の再利用は、実測で必要な program だけ | 設計書 §2.1「反復検索」の再利用のうち、初期に入れるのは入力の参照・解析・warm なエンジンまで（`REQ-07`）。エンコードや翻訳などの前処理のキャッシュは、ブラウザでの実測で前処理が warm 実行時間の 20% 以上を占めた program にだけ入れる（§4.6 の R2） |
| DW-9 | 2026-09-29 | 領域の指定は、その役割のレコードが 1 つのときだけ | NCBI の `-query_loc` / `-subject_loc` は読み込むすべてのレコードに同じ範囲を適用する（§4.9）。レコードごとに別の範囲を指定するには検索を分ける必要があり、統計が変わるので行わない（`REQ-06`） |
| DW-10 | 2026-09-29 | TBLASTN は今、BLASTX は認証の後 | 核の入口へのまとめ直し（§4.2）は、BLASTP・TBLASTN・BLASTN・TBLASTX を先に行う。TBLASTN は TLOSAN 計画の認証のゲートをこのブランチで再実行する。BLASTX は、LOSATX 計画の v0.2.0 の認証が `main` に入った後に、`main` を取り込んでから扱う（§7 の SX）。進行中の LOSATX の作業とぶつからないようにするためである |
| DW-11 | 2026-09-29 | BLASTX も領域の指定の対象にする | LOSATX 計画は v0.2.0 の範囲外として `-query_loc` / `-subject_loc` を拒否している（`LOSAT/src/cli.rs:238-246`）。v0.2.0 の認証の後に、このブランチで BLASTX に移植する（SX）。v0.2.0 の後の範囲の拡大として扱う |
| DW-12 | 2026-09-30 | NCBI の経路の棚卸しと一括の transpile | エンジンの NCBI との一致は、独立監査の指摘を 1 つずつ直すのでなく、アプリが出すオプションの範囲で NCBI の実行経路に現れる関数を program ごとに棚卸しし（忠実な移植・差のある移植・未移植・明示的な拒否）、未移植と差のある移植を NCBI の関数ごとに簡略化せずに transpile してから、棚卸しの表を基準に監査する。NCBI の C++ の層（object manager、ASN.1、`CFastaReader` など）は経路にある関数だけを移植する。LOSAT が速度のために NCBI と違う実装にしている箇所（詰めた配列の走査、並列化など）は、出力が同じなら、新しく移植する部分にも同じ方式を使ってよい（S07+ の 16 回の監査の後の、保守者の指示） |
| DW-13 | 2026-10-02 | CLI の検索以外の差の扱いと FASTA の読み方の移植の時期 | S07+++ の棚卸しが保守者の判断に残した項目を決めた（`PD-LOSAT-CLI-NONSEARCH-DIFFERENCES`、版 1.0、AGENTS.md）。承認済みの例外：引数の構文の誤りと `-help`（LOSAT の文言と終了コード 2）、`-subject` での `-num_threads`（LOSAT は並列のまま、NCBI の 2 つのスレッドの警告を出さない）、outfmt 6/7 の書き込みの失敗（NCBI は abort、LOSAT は誤りを報告）、メモリ不足（LOSAT は abort）。移植：outfmt 0 の書き込みの失敗（`BLAST failed to write output`、終了コード 6）。明示的な拒否：UTF-8 でないファイル名、出力を変える `.ncbirc` の設定。FASTA の読み方（TD-12）は S17 の前の専用のセッション（SF）で移植する。E1a〜E1c の V-PERF と E1c の CLI の 2 つの差は記録どおり承認 |
| DW-14 | 2026-10-02 | outfmt 0 で閉じたパイプへの書き込み | NCBI は SIGPIPE の既定の動作で終わる（終了コード 141、文言なし）。SIGPIPE を既定に戻すには native の `signal` が要り、pure-Rust の境界の検査が拒否するので、LOSAT は outfmt 0 のほかの書き込みの失敗と同じく「BLAST failed to write output」、終了コード 6 を出す。`PD-LOSAT-CLI-NONSEARCH-DIFFERENCES` 版 1.1 の例外 5、AGENTS.md（S07+++b、E2g T14） |
| DW-15 | 2026-10-02 | NCBI の不具合に当たる挙動の扱い | NCBI BLAST+ が落ちる・debug でだけ防ぐ前提が崩れる・buffer の外を読む入力は、近い入力の NCBI の出力と一致を確かめられる妥当な結果を LOSAT が出せるとき承認済みの例外にする（`PD-LOSAT-NCBI-DEFECTS` 版 1.0、AGENTS.md）。BLASTN：query の塊を NCBI がもう一度分ける CHUNK_SIZE / OVERLAP_CHUNK_SIZE（NCBI は CCoreException、LOSAT は塊を 1 回ずつ検索）、句読点だけの定義行の outfmt 0 の題（NCBI は文字列の外を読み落ちる、LOSAT は文字列の終わりで止める）。NCBI が決まった結果を出すもの（CHUNK_SIZE=1000 の空の batch、-max_target_seqs 2^30〜2^31−51 の 10 への回り込み）は再現する。妥当な結果を確かめられない NCBI の失敗（K-A の表に無い得点系と先頭の無効な query、-max_target_seqs が 2^31−51 より大きい、reward 32767 / penalty −32768、subject の合計 2^31 文字以上、megablast の gap cost 32767 超、batch を分ける負の CHUNK_SIZE の組）は明示的な拒否のまま。NCBI が受け付ける -evalue の +inf / -nan / +nan(1) / 1e999 は移植する（S07+++b、E2g） |
| DW-16 | 2026-10-02 | DW-15 の後に分かった 3 つの細部 | 監査で分かった細部を、保守者が推奨の案で決めた：負の CHUNK_SIZE の組で batch を分けるがもう一度は分けない場合（NCBI は隙間のある塊で検索して hit を落とす、決まった結果）と、16 bit で 0 以下に回る reward 32768 以上（NCBI は全 query を無効にする）は、実用の無い設定なので明示的な拒否のまま（`PD-LOSAT-NCBI-DEFECTS` 版 1.1）。outfmt 6/7 で LOSAT の書き込みが読み手が閉じる前に済んだときの終了コード 0（NCBI は後の flush で SIGPIPE）は、承認済みの例外 3・5 の時間に依る部分（`PD-LOSAT-CLI-NONSEARCH-DIFFERENCES` 版 1.2、AGENTS.md）（S07+++b） |
| DW-17 | 2026-10-03 | S08 が諮った 2 つの NCBI との差 | 保守者が推奨の案で決めた。(1) outfmt 0 の句読点だけの subject の題（NCBI の `x_CleanAndCompress` が文字列の外を読み、tblastx・tblastn も SIGSEGV で落ちる）：BLASTN の承認済みの例外 2 を TBLASTX と TBLASTN に広げる（`PD-LOSAT-NCBI-DEFECTS` 版 1.2、AGENTS.md）。代わりの題の移植と、BLASTN と同じ `title_sweep.py` の方式での確かめは S08+ の最初の作業で、それまでは明示的な拒否のまま。(2) 起動の時に閉じた標準出力（`>&-`、全 program）：NCBI は最初の書き込みで失敗する（outfmt 0 は終了コード 6、6/7 は abort）が、Rust の runtime が main の前に開く `/dev/null` を LOSAT は呼び出し側の `/dev/null` と区別できないので、報告を捨てて検索の終わりの終了コードで終わる。承認済みの例外 6（`PD-LOSAT-CLI-NONSEARCH-DIFFERENCES` 版 1.3、AGENTS.md、証拠 `docs/evidence/losat_web_e2b/closed_stdout/`）（S08b） |
| DW-18 | 2026-10-03 | BLASTN の dc-megablast | 保守者の依頼で、BLASTN の `-task dc-megablast` を NCBI と同じにする。v0.1.0 の CLI の前の LOSAT は `dc-megablast` を受け付けたが、blastn の既定値で megablast の lookup を使うだけで、discontiguous の template（`-template_type`・`-template_length`、`blast_nalookup.c` の表、`blast_nascan.c` の走査）は無かった。v0.1.0 の CLI が task を 2 つに絞り、S07+ が明示的に拒否した。エンジン側のセッション SD（段階 E2i）として、S08b の後、S08+ の前に、DW-12 の棚卸しと一括の移植で行う。続けて保守者の依頼で `blastn-short`（NCBI では blastn に reward 1・penalty −3・e-value 1000・word size 7・filter なしを重ねた task、`blast_options_handle.cpp:343-360`）も SD に入れた。`rmblastn` は明示的な拒否のまま（S08b）。SD で完了した（2026-10-04、[E2i のゲート記録](evidence/losat_web_e2i/README.md)。`-template_type`・`-template_length` はどの task にも NCBI と同じに効く。task が内部で決める `-window_size` などは E2c からの明示的な拒否のままで、S08+ の指示書に引き継いだ） |
| DW-19 | 2026-10-05 | S08+・S08+a・S08+b（E2e）が諮った NCBI との差 | 保守者が全て推奨の案で決めた（S08+b）。(1) D11（query の長さ＋window が 2^31 − 1 を超えると NCBI の `Int4` が回り込みヒット無し、決まった結果）は、D8（NCBI が終わらない (2^30, 2^31 − 1]）と合わせて和が 2^30 を超える値の明示的な拒否のまま（BLASTP・TBLASTX）。(2) D12：無限大と DBL_MAX 以上の `-evalue`（NCBI の blastp・tblastn は入力によって SIGSEGV）は明示的な拒否のまま。(3) D13：NCBI が落ちる query の分割の設定は BLASTP・TBLASTN で明示的な拒否のまま（BLASTN の承認済みの例外 1 を広げない）。(4) D14：option の値の位置の NCBI C++ Toolkit の語も明示的な拒否（`PD-LOSAT-CLI-NONSEARCH-DIFFERENCES` 版 1.4）。(5) D15：BLASTP の one-hit の gapped の始点の窓が配列の外を読む検索（NCBI は配列の外を読み、落ちることがある）は、LOSAT が配列の外を番兵として読む結果（NCBI の valgrind の下の出力とバイト一致）を承認済みの例外 3 にする（`PD-LOSAT-NCBI-DEFECTS` 版 1.3、AGENTS.md）。(6) web ABI v1 の BLASTP の 4 つの要求の誤りの文言がエンジンの今の文言に変わったこと（状態・出力の無さ・検査の順は E1d と同じ）は、TD-1 の S07+ のスレッドの上限の文言と同じ扱いで受け入れる（[E2e のゲート記録](evidence/losat_web_e2e/README.md)） |
| DW-20 | 2026-10-06 | S11（E2d）が諮ったこと | 保守者が全て推奨の案で決めた。(1) R1：`NStr::StringToInt` が読めない範囲の部分（NCBI は build のパスを含む文言で終了コード 255）は明示的な拒否（TD-15 と同じ扱い）。(2) R2：文字の無い区間（範囲の始まりがレコードの長さ + 1）は明示的な拒否（BLASTP の subject は NCBI と同じ）。(3) A-1：BLASTN・BLASTP・TBLASTN・TBLASTX の option の値の UTF-8 でないバイトは、引数の解析の後の明示的な拒否（`-help` と parser の誤りが先）。(4) O-1：ABI v2 の `validate` はレコードを持たないので、引数とレコードの両方に誤りがあると、CLI と違い引数の誤りを先に返す（`docs/web/abi_v2.md`）。(5) 最後のゲートで省いた工程（TBLASTX の option の sweep、capture、Gate A の後半 10 組、V-ABI full の TBLASTX の残り）を受け入れる。(6) V-PERF は非退行として受け入れる（`tblastx` threaded-WASI の 2 つの時間は有意でない）。`main` への PR は今は作らない（[E2d のゲート記録](evidence/losat_web_e2d/README.md)） |
| DW-21 | 2026-10-06 | program の表示名 | BLASTN 系（BLASTN・BLASTP・BLASTX・TBLASTN・TBLASTX）。NCBI BLAST+ と LOSAT の CLI の program 名に合わせる。§10 の項目を閉じる（S12 の最初に保守者が決めた。[W3 のゲート記録](evidence/losat_web_w3/README.md)） |
| DW-22 | 2026-10-06 | W1 が諮った 2 つ（S12 の後に保守者が推奨の案で決めた） | (1) TBLASTN の R2（S09+）：最初に翻訳を表引きにし（`GeneticCode::get`、出力は変えない）、測り直して subject だけの前処理が 20% 未満ならキャッシュは入れない（DW-8 の条件どおり）。20% 以上のままならキャッシュを移植する（[S09+ の指示書](losat_web_gui_sessions/session_s09p_r2_tblastn_subject_cache.md)の作業の順）。2026-12-22 に測り直した（dev d7e38b38e8 の engine、LOSAT Web の reactor、warm）：10 月の組（Stage G の 1 本の protein / AvCLPV）の subject だけの前処理は、8 スレッドで 1.4%、4 スレッドで 1.6%、1 スレッドで 2.2%。20% 未満なので、DW-8 の条件どおりキャッシュは入れず、S09+（R2）は閉じる。ほかの 3 program の 10 月の fixture も 0.5% 以下。大きな subject では、1 本の record の前処理を 1 つのスレッドがする間ほかのスレッドが待つので、20% を超える入力がある（8 スレッドで、TBLASTN の 32 Mb の record に 100 aa で 25%、BLASTN megablast の 144 Mb で 27〜30%、TBLASTX の 4.6 Mb で 29〜36%）。TBLASTN のキャッシュはメモリが約 2 倍になるので入れない。前処理をスレッドで分けることと、subject を登録のときに ncbi2na に変換しておくこと（CLI が読むときと同じ形）を、速さの作業で扱う。(2) 協調取消（§2.3）を入れる閾値は 1 秒：公開する対応規模の最大の入力で、取消の後の再準備（instance の作り直しと Subject の登録し直し）が 1 秒を超えたとき。S09 の実測は最大 0.61 s。S17 で対応規模を公開するときに、その最大の入力で測り直す（[W1 のゲート記録](evidence/losat_web_w1/README.md)の「保守者の判断待ち」） |
| DW-23 | 2026-10-06 | SF（E2h、FASTA の読み方）の範囲と細部 | 保守者が全て推奨の案で決めた（[SF の指示書](losat_web_gui_sessions/session_sf_e2h_blastn_fasta_reader.md)の「保守者の判断」）。(1) 範囲：BLASTN・TBLASTX・TBLASTN・BLASTP の全入力を一度に NCBI の読み込みの経路で読む（DW-13 の BLASTN の TD-12 に、E2b・E2e の同じ種類の拒否を加える。BLASTX は SX）。(2) NCBI が Seq-id として data loader で取り寄せる最初の行は明示的な拒否（LOSAT はネットワークも BLAST DB も使わない）。配列だけの行は NCBI と同じく配列として読む。(3) `>?` の gap の行は、CLI と `run_local` は移植し、ABI v2 の `register` と `scan` だけが明示的に拒否する（gap の残基に元の byte が無く、索引から切り出せない）。(4) ABI v1 の入力の扱いは変えない（TD-1 の凍結。DW-48 で改めた）。(5) UTF-8 でない定義行は移植する（題を byte のまま持ち、報告も byte のまま。ABI の JSON だけ置き換え文字）。(6) 順番：エンジン側は SF を S09+（R2）より先に行う（アプリの抽出 S14 が SF の読み方に乗るので、手戻りを減らす） |
| DW-24 | 2026-10-09 | `main` への PR | 保守者の指示（「とりあえず main に適宜マージして」）：`feature/losat-web-gui` は検証の済んだ区切りごとに `main` へ PR を出し、CI が通れば merge する。DW-20 の「`main` への PR は今は作らない」を置き換える。SFc で #116〜#118 を出して merge した |
| DW-25 | 2026-10-09 | S14 の前の S13b（W4b）：画面を NCBI BLAST Web に寄せる | 保守者の指示：S14 の前にアプリ側の S13b（W4b）で画面を NCBI BLAST Web の配置・節の順・言葉に寄せる。ブランドは写さない。値はエンジンが書いたまま示す。Dotplot は `blast2dotplot.py` を参考に、より軽快でクリックでポップアップするものでもよい。指示書は [S13b](losat_web_gui_sessions/session_s13b_w4b_ncbi_style_ui.md)。S13b は 2026-10-10 に完了（[ゲート記録](evidence/losat_web_w4b/README.md)）。その判断 1〜88 は、W4 の判断と同じく推奨の案で進め（Owner-delegated、2026-09-29 の常設の指示、2026-10-07 に再掲）、保守者が 2026-10-10 に承認した（DW-27） |
| DW-26 | 2026-10-10 | 検索のボタンの名前 | 保守者の指示：NCBI の配置に従いつつ、検索のボタンは「Run LOSAT」とし、「BLAST」とは書かない（S13b で反映） |
| DW-27 | 2026-10-10 | SFd の一括の問い | 保守者が全て推奨の案で決めた（「あなたの推奨案でいきましょう」）。決定の全文は `feature/losat-web-gui` の 141615eca にあり、dev には入っていない。その (1)〜(3)（`docs/evidence/losat_web_e2h/AUTHORITY.md` §K の当時の 14 件の規則、BLASTP の outfmt 0 の句読点だけの題を例外 2 に含めること、ABI v1 の出力の変化と新しい拒否を TD-1 の範囲とすること）が引く記録（§K の 14 行、その branch の `PD-LOSAT-NCBI-DEFECTS` 1.4、SFe の指示）も、その branch にだけある。dev の記録に関わるのは、(4) S13 の判断 1〜3（集約列の採用とエンジンへの移植、BLASTN の HSP の鎖を ABI に足す、検証バッジの規則。[W4 のゲート記録](evidence/losat_web_w4/README.md)）の承認（S13+ は SF の後に進める）と、(5) S13b の判断 1〜88（[W4b のゲート記録](evidence/losat_web_w4b/README.md)）の承認 |
| DW-28 | 2026-10-12 | スレッド版の共有メモリの 1 GiB の上限を外す | 保守者の決定（「これは意味わかんないね。取っ払おうぜそんな制限」）：スレッド版の共有メモリの最大値を 1 GiB（16384 ページ）に据え置く判断（改訂前の TD-7）と、「実測で 1 GiB が足りないときだけ拡大する」という §2.3 のトリガーをやめ、最大値を wasm32 の上限まで上げる（TD-7、G12、§2.3、§5.5、§8 を改訂した）。4 GiB を超える 64 ビットの Wasm（Memory64）は保守者の依頼で調査だけを行い、当面は見送る（条件は §2.3。記録：`docs/evidence/wasm_memory_max_20261012/README.md`） |
| DW-29 | 2026-11-02 | 結果のページを NCBI の以前の方式にし、キューの画面を無くす | 保守者の指示（chat）：(1) 「Run LOSAT」で始めた Run の結果のページへ直接移り、終わるまで状態（段階・経過時間・Cancel）を示す（NCBI の BLAST ボタンと同じ）。(2) キューの画面（右の領域のカード、「add to queue」、「Open results」）は要らない。Run の一覧は結果のページの「Run」の select に状態つきで残り、検索は今までどおり 1 つずつ順に走る（`Coordinator` の FIFO は内部のまま。Owner-delegated 2026-11-02）。(3) Graphic Summary・Descriptions・Alignments はタブに分けず 1 ページに上下に並べる（2026-10-10 の指示の実装）。Dot Plot・Run details・Outputs はタブのまま。`docs/web/ncbi_ui_mapping.md` §2・§3 を改めた。BLASTX を含む Web と CLI の仕様差の棚卸しは `web-refresh-20261102/SURVEY.md`（losat-baselines） |
| DW-30 | 2026-11-02 | 文言は stop-describing-ui に従う。NCBI 由来の説明文は残す | 保守者の指示（chat、モック https://claude.ai/artifact/UY9vHyuueCQG2vhHbpP9rz を見て「基本これでいこう。NCBI 由来の説明文は残す」）。LOSAT が足した説明の文を 9 の規則で外し、NCBI の画面にある文は残す。詳細は `docs/web/ncbi_ui_mapping.md` §4。モックの「選んだ task の既定値を placeholder に」は `describe` が clap の既定値しか持たないので、既定値のある option だけ placeholder に出し、task で変わる既定値は「?」の help に残る（Owner-delegated 2026-11-02） |
| DW-31 | 2026-11-02 | Algorithm parameters を NCBI と同じくらい読みやすくする | 保守者の指示（chat、1920 px の画面 2 枚）「NCBI と比べるとやっぱ見づらい。なんで？次のセッションで対応したい」。(1) 各欄に検索が使う既定値を値として示す（NCBI の形）。既定は `describe` の clap の既定と、`domain/programs.ts` の program ごとの `defaults`（task と matrix などで決まる値、CLI の help から。unit test が help と照らす。本来は `describe` が返す、Owner-delegated 2026-11-02）。既定と同じ値は今までどおり argv に書かない。hit list の 3 つは BLAST+ が「与えたか」を区別するので打てば書く。(2) NCBI の欄の横の一文（Max target sequences）。(3) 太い名前、節の名前のつまみ、白い節と見える線、塗った「?」。(4) 14 px、40 px 以下の行、全節で 1 つの名前の列。(5) Max target sequences・Word size・Matrix は NCBI の select と「Other」、true / false の option は checkbox（NCBI の Mask の行）。(6) Run LOSAT の横の一文の対象と program・task を色付きの太字に。詳細は `docs/web/ncbi_ui_mapping.md` §1（既定値、select の選択肢、横の一文）・§5（Algorithm parameters の形）。同日の追加指示（「配列を入れる画面もデザインを更新して。てか WebUI 全体」「box、背景白いとちょっと明るすぎる」「背景とかも含めてデザインしなおそう」）で、画面全体を NCBI の 3 層（青みの地、灰色の組とアクセントのつまみ、白い入力と表）にした（§5「画面全体の層」） |
| DW-32 | 2026-11-02 | BLASTN などを mode と呼ぶ | 保守者の指示（chat）「Modeにしてください」「Program Selection … これはTask selectionにすべき」。画面の「program」を「mode」に：タブの下の一文は「BLASTN mode searches …」、結果の見出しの行と Run details の「Program」は「Mode」、task を選ぶ枠「Program Selection」は「Task Selection」。表示名（DW-21 の BLASTN 系）は変えない。保守者の理由：LOSAT は NCBI ではないので NCBI の見出しと違ってよい、利用者は program か mode かを意識しない。出力のファイルの「program」（XML の `BlastOutput_program` など）は NCBI とのバイト一致のためそのまま。コードの名前（`program`、`ProgramId`、test id）も変えない |
| DW-33 | 2026-11-02 | 見た目は案 B（紺の見出しの帯、灰青のつまみのタブ、白い組） | 保守者の指示（chat、mode のタブの画面「灰色で見ずらい。ていうか全体的に見ずらいからネットでカラーパターンとかデザインとか調べていい感じのデザインのモック作って提案して」「あと4つ案を出して」「Bにします」）。7 案（A 線のタブ・白、B 連結タブ・紺の見出し、C 塗りのセグメント、D 大きめ、E モノクロ、F 暖かい紙、G ダーク）を実画面に CSS を重ねて比べた（https://claude.ai/artifact/3mMN84B4YYgL1NG66Pmr4t）。原因は選ばれていないタブの字 `#64748b` が地 `#eaf2f5` の上で約 4.3:1、使えない BLASTX が約 2.3:1、灰色の地・組・字が重なること。使える文字は 4.5:1 以上、選んだ状態は色と塗りで示す（Primer・GOV.UK・Radix の指針）。値は `docs/web/ncbi_ui_mapping.md` §5「案 B」。Okabe–Ito のアクセントと状態の色（2026-11-02 の案 4、#719）は変えない |
| DW-34 | 2026-11-02 | 読み込んだファイルのレコード一覧は閉じて出す | 保守者の指示（chat、5 レコードの FASTA を開いた画面）「このファイル読み込むとレコードがずらっと出てくるのいらない。NCBIは出ないじゃん」。カードはファイル名・大きさ・レコード数と長さ・検査の印だけを見せ、「Records」（除外と Find by ID）と「First lines」は閉じた見出しにする（以前は 2〜20 レコードで「Records」が開いた）。レコードの除外の機能は残す（Owner-delegated 2026-11-02：見出しを開けば使える。機能ごと外すかは保守者に諮る） |
| DW-35 | 2026-11-02 | Dot Plot で描く subject をその場で選ぶ | 保守者の指示（chat、Dot Plot と Hits の画面）「Dotplotの対象配列選択の挙動が謎なんだけどこれわかりづらくない？」。Dot Plot の道具の帯に「Subject」の select を置き、Descriptions の行と同じ選択にする（Owner-delegated 2026-11-02：query の選択は「Results for」に残し、帯に重ねない。query が多い Run では select が長くなりすぎるため）。`docs/web/ncbi_ui_mapping.md` §「Dot Plot」 |
| DW-36 | 2026-11-02 | BLASTX を LOSAT Web で使う（線 SX の SXc。(3) と (7) のバッジは DW-59 で外した） | 保守者の決定（2026-11-02、DW-10 の認証を待たずに始める）の後の形は Owner-delegated 2026-11-02（線 SX の判断 2・6）。(1) 形式は他の mode と同じ 0 / 6 / 7。(2) エンジンは SXd まで BLASTX の `-query_loc` / `-subject_loc` を拒むので、BLASTX では範囲の欄を出さず argv にも書かない（`ProgramDescriptor.subrange`。他の mode で選んだ範囲は残る、DW-11。SXd3 の DW-39 で範囲の欄を出す）。(3) 検証のバッジは他の mode と同じ option の組ごとの表から出す（BLASTX の照合は `LOSAT/tests/outfmt0_manifest.tsv` の NCBI 凍結行、`-subject` の検索）。(4) 欄は NCBI の節の形（Genetic code は Enter Query Sequence の中、General Parameters に Max matches in a query range）で、select の一覧は LOSAT の BLASTX が読む値だけ（Word size 3・5、Matrix BLOSUM62、Compositional adjustments 0・2。Gap Costs は 11 / 1 だけを読む。Other で他の値を打つとエンジンの誤りの文が出る）。Word size は BLAST+ と同じく与えたかを区別する（与えた word size は自分の threshold を決める：5 なら 19.3。blastx-fast の既定の 5 でも打てば書く）。Dot Plot の軸の題は、短い軸で「drawn at 3 nt per aa」が入らないときは注記を落として単位を残す（BLASTX の蛋白の subject の縦軸）。(5) 既定値の表（DW-31）のため、BLASTX の CLI の 9 つの option（`-word_size`・`-gapopen`・`-gapextend`・`-matrix`・`-threshold`・`-window_size`・`-culling_limit`・`-max_target_seqs`・`-sum_stats`）に、他の program と同じ形の help の文と既定値を足した。(6) 全 mode が FASTA の読み方の種類 0 で索引を作る（BLASTX の 1 は古かった）。使えない mode の仕組み（`unavailable`、注記と押せないボタン）は使う mode が無くなったので外した。(7) 保守者の指示（chat、2026-11-02）「Certified profile っていう表現やめた方がいいと思う。Certify って別に公式じゃないじゃん。使えます、だけでいいじゃん」: バッジの語を全 mode で「Certified profile」→「Supported」、「Outside certified profile」→「Not supported」にし（保守者「使えれば Support、使えなければ Not supported でいいと思う」）、説明の文から certification の語を外す（「on LOSAT's test fixtures」）。level の名前（`certified` / `outside`）などコードの名前は変えない（DW-32 と同じ）。`docs/web/ncbi_ui_mapping.md` §1 |
| DW-37 | 2026-11-02 | 欄の既定値は `describe` がエンジンの解決した値で返す | 線 WR の SURVEY #12（DW-31 の仮の出どころ「`domain/programs.ts` の `defaults` の表」を外す）。アダプタの `describe` が `defaults`（task ごとの値、`-matrix` と `-word_size` の値ごとに変わる option の値、`unless`、与えたかを区別する option の `given`）を、エンジン自身の解決（`resolve()` など）を呼んで作る（`web/adapter/src/defaults.rs`、`docs/web/abi_v2.md` §9）。アプリは program ごとの値も規則も持たず表を引く。これで `-matrix` を変えた時の Gap Costs・threshold・window（以前は空）と、与えた `-word_size` の threshold（5 で 19.3）を示し、BLASTP・TBLASTN の `-word_size` を与えたかの区別（blastp-fast で 5 を与えると threshold 19.3）も入った。Owner-delegated 2026-11-02：表の形（task × 1 つの option、2 つ以上を書けば不明）、探る値（行列は `ScoringMatrix::ALL` の 9 つ、word size は 1〜32）、hit list の 3 つの `unless`・`given` はアダプタに書く（BLAST+ の「与えたか」の決まりで、format 0 の解決には現れないため）。詳細は `docs/web/ncbi_ui_mapping.md` §1「既定値」 |
| DW-38 | 2026-11-03 | 索引の走査は program と役割の reader の kind で読む | 線 WR の SURVEY #3（線 SX が見つけた失敗：BLASTN の query のタンパク質らしいレコード `MKLVVLAAGGHHKLMKLVVLAAGG` を、kind 0 の索引は 24 文字、エンジンの NCBI の reader は 19 文字と読み、Run が「The query records that the engine read differ from the record table」で止まった）。アプリは各入力を `fastaParser(program, role)`（核酸の入力は kind 1、タンパク質は kind 2。`docs/web/abi_v2.md` §9）で走査する。これで索引は `register` と同じ reader の結果になる。reader に従う帰結（CLI と同じ。TS の規則は足さない）：defline の無い配列は題の無い 1 レコード、空白だけの query はレコード無しで走り NCBI の「Query is Empty!」、gap 行（`>?`）は索引で拒む（前のレコードのデータとして読まれるので、以前の「3 番目を除く」は reader と合っていなかった）。Owner-delegated 2026-11-03：program を替えて役割の kind が変われば読み直す（失敗した入力も）。FakeScanner は kind 1・2 の規則のうち契約の範囲（Seq-id の 1 行目、行読みの癖、2^31 の上限は除く）。複数のソースを 1 つの入力にする時、2 つ目以降が defline の無い配列で始まれば前のレコードにつながるので、Run の前に止める。続く PR でアダプタの kind 0（`BioScanner`、`tests/scan_properties.rs`、`bio` への直接の依存）を消した |
| DW-39 | 2026-11-03 | BLASTX も範囲の欄を出す（線 SX の SXd3） | DW-11 の実施。エンジンの CLI は線 SX の SXd1（#745）から BLASTX の `-query_loc` / `-subject_loc` を読む（NCBI 2.17.0 で凍結した `sxd.blastx.*` 行）。LOSAT Web の BLASTX も CLI と同じ読み方をする（`blastx::run_local`）：subject は読みながら区間に切り、区間の始まりがレコードの終わりより 2 文字以上先のレコードで NCBI の `Invalid from coordinate (greater than sequence length)` で止まる（後のレコードの警告は出ない）。query は batch を読みながら切り、batch はレコード全体の長さで数え、飛ばしたレコードは数えない（batch の全レコードを飛ばすと NCBI の `Empty CBlastQueryVector`）。区間に文字の無いレコードは NCBI どおり配列なしとして検索する（他の 4 mode は LOSAT の拒否）。形は Owner-delegated 2026-11-03（線 SX の判断 11）。(1) BLASTX の範囲の欄は他の mode と同じ（query は nt、subject は aa）。`ProgramDescriptor.subrange` は使う mode が無くなったので外した（DW-36 (6) と同じ判断）。(2) `validate` は範囲の構文を run と同じ位置で読む：LOSAT の BLASTX の option の制限の後に subject の範囲、query の範囲、NCBI の option の誤りの順（他の 4 mode は subject の範囲が option の検査の前）。(3) HSP の記録（stream 1）の座標と `query_frame` はレコード全体のもの（outfmt 6 と同じ）、範囲が飛ばした query は登録した番号のまま（`q_idx`）。(4) 検証のバッジは他の mode と同じく outfmt0_manifest の行（BLASTX は `sxd.blastx.*` の `-query_loc` / `-subject_loc` の組）から出る。`docs/web/abi_v2.md` §5・§8、`docs/web/ncbi_ui_mapping.md` §1 |
| DW-40 | 2026-11-03 | Match/Mismatch Scores・Gap Costs は NCBI の組の select、Low complexity regions は checkbox | 線 WR の SURVEY #13。組の select は NCBI の画面の一覧（BLASTN の組、組ごとの Gap Costs と megablast の Linear、matrix ごとの Gap Costs、BLASTX は 11 1 だけ）に「Other」（2 つの欄）を添え、値は今までどおり 2 つの option の欄に入る。task・組・matrix を選んで Gap Costs の一覧が変わると、その一覧の既定（NCBI の「Deflt」、megablast は Linear）にする（一覧が同じでも使う組が外れるときも）：NCBI の画面と同じで、BLAST+ が止める組（task blastn の 4,-5 と既定の 5 2、megablast の 1,-1 と 0 0）を作らない。選んだ組は 2 つの値を書き、task を替えても選んだ組のまま。タンパク質の既定はエンジンが matrix ごとに解決する値と同じ（unit test で照らす）。Low complexity regions は NCBI の行「Filter」の checkbox（印 = 値が `no` でない）で、印がある間は横に `-dust` / `-seg` の値の欄（CLI の引数を書ける）。Owner-delegated 2026-11-03：「Other」で 2 つの欄を出す形、一覧が変わった時だけ既定に戻す（task を変えても一覧が同じなら書いた値を残す）、checkbox の横の引数の欄。`docs/web/ncbi_ui_mapping.md` §1「組の select」 |
| DW-41 | 2026-11-03 | 見出しは「LOSAT」と一文、「?」の help は hover で出す、wake lock の選択は既定 ON で手持ちの端末だけ | 線 WR の保守者の指示（chat、2026-11-03 13:5x〜14:1x。PR #757、`web-refresh-20261102/DECISIONS.md` 51〜53、`docs/web/ncbi_ui_mapping.md` §1・§3・§4）。(1) 見出しは「LOSAT」（「LOSAT Web」から。ページの title も）にし、鍵と「Nothing leaves this browser」に替えてリポジトリの一文「A miniaturized reimplementation of NCBI BLAST algorithm」を置く（accession や例データの取得の線が入れば無条件には言えないため）。(2) 「?」の help は NCBI の helpbox と同じく、マウス・ペンで乗せる、キーボードで focus すると出て、クリックで留まる（保守者「NCBI はマウスオーバーするだけで何かしら出てくる」。それまではクリックだけだった）。(3) wake lock の選択は「Keep searching while you're away」にして既定 ON（保守者「規定ONにしとこうぜ」）、手持ちの端末（`(pointer: coarse)`）だけに出す。help の箱は欄の下に浮かべてページを動かさず、机上の PC でも lock は持つ（Owner-delegated 2026-11-03、2026-09-29 の常設の指示、2026-10-07 に再掲） |
| DW-42 | 2026-11-03 | フォームに無い CLI の option は「Additional options」の 1 行、Max matches in a query range は全 mode | 線 WR の SURVEY #4。Other Parameters の最後の行「Additional options」に CLI の option を CLI のとおりに書く。語は POSIX shell の規則（`'…'`・`"…"`・`\`）で分け（`toShellCommand` の語がそのまま読み戻せる、閉じていない引用符は拒む）、フォームの option と範囲の後に argv へそのまま足す。規則は TS で作らない（W3 の判断 3・9）：読むのはエンジンの `validate` と `run`（CLI と同じ解析と文）。アプリが拒むのは LOSAT が持つ option（`RESERVED_FLAGS`、`-flag=value` の形も）、フォームにある option と範囲（フォームは既定と同じ値を書かず、その既定をフォーム自身の task や matrix から決めるので、ここに書いた `-task` は省いた値を黙って変える。欄の名前で「-evalue is set in the form: Expect threshold」）、検証と実行で読み方の違う語（`''`、`--`、NUL）だけ。mode ごとに持ち、語があれば変更として印を付けて数え、「Restore default search parameters」で空にする。Run の option の行と Run details の argv は語を CLI のとおりに引用する。NCBI の「Max matches in a query range」（`-culling_limit`）は BLASTN・BLASTP・TBLASTN の General Parameters にも置く（BLASTX・TBLASTX には既にあった）。SURVEY #4 の表の他の option（`-qcov_hsp_perc`・`-strand`・`-ungapped` など）は欄を作らず、この 1 行で書く（Owner-delegated 2026-11-03） |
| DW-43 | 2026-11-03 | ロゴを見出しに置き、進行中の状態に A を一筆書きするローダーを付ける | 保守者の依頼（chat、2026-11-03）：`2026-11-03_losat_logo.svg` のロゴを左上に使い、ロード中・Run 中に gbdraw のように A の三角形を左から一筆書きするアニメーションを付ける。PR #769、記録は `web-logo-20261103/DECISIONS.md` 1〜10 と `docs/web/ncbi_ui_mapping.md` §5「ロゴとローダー」。形は保守者が選んだ（最初の描き方、のち 2026-11-03 20:12 の版「こっち使おう」。ローダーは「最後は左右に分岐するかたちで」）。見出しのロゴは高さ 24 px で動かさず、ローダーは進行中の状態の言葉の前だけに出す。Owner-delegated 2026-11-03：ローダーを出す場所の一覧と「Loading the engine…」の行（0.4 s 以上のときだけ）、起動の画面は付けない（JS 106 kB gzip、白紙は 0.2 s 未満）、タブの icon の紺の角丸の色、ペンの作りと色、「動きを減らす」の設定では描き終えた形で止める。のちに DW-46 が絵を替えた |
| DW-44 | 2026-11-03 | README のロゴ、PNG の icon、engine e2e のローダーの検査 | DW-43 の 3 つの続き。保守者の指示（chat、2026-11-03「１，２，３全部やって」）。PR #774、記録は `web-logo-20261103/DECISIONS.md` 11〜16 と `docs/web/ncbi_ui_mapping.md` §5。README の先頭にロゴ（高さ 64 px、`<picture>` で GitHub の暗いテーマでは白）、iOS のホーム画面と SVG の icon を使わないブラウザのための PNG（`apple-touch-icon.png` 180 px、`favicon-32.png`）、engine e2e が検索中の Status のローダーと取消の後に消えることを検査する。Owner-delegated 2026-11-03：1 つの draft PR（2 つの commit）、紺を正方形いっぱいに塗って A の高さを辺の 62 % にする、PNG を描く `web/app/scripts/icons.mjs` をリポジトリに置く、`logo.test.ts` がロゴの SVG と PNG の大きさを `logo.ts` に照らす |
| DW-45 | 2026-11-03 | Web でも圧縮した入力（`.gz`・`.bz2`・`.zst`）を開く（線 GZ） | 保守者の依頼（chat、2026-11-03「WebUI含め、入力ファイル.gzもOKできませんか」）。「Or, upload file」で `.gz` の名前（大文字小文字は問わない。makeblastdb と同じ規則）のファイルを開くと、Data worker の `addSource` が展開し、`.gz` を除いた名前と展開後の大きさで持つ（エンジンは `.gz` の名前を自分で展開するので、平文を渡さない）。連結した gzip（bgzip）も全部読む。ブラウザの `DecompressionStream` が連結を拒むので fflate の streaming `Gunzip` を使う。PR #780（Web）、エンジン側は #782。画面に文は足さない。以上は Owner-delegated 2026-11-03（`gzinput-20261103/DECISIONS.md` 1〜7）。2026-11-04：保守者「.bz2 / .zstも対応しましょう」で `.zst`（fzstd）と `.bz2` を足した（PR #788、エンジン側は #791、決定 8〜10）。同日、保守者「bz2ウェブはやめよう」で Web は `.bz2` を読まず入力エラーで断る（PR #795、決定 11。理由は 75 MB で 68 秒・heap が展開後の約 3 倍）。コマンドラインは `.bz2` も読む。規則は `docs/web/ncbi_ui_mapping.md` §5。2026-11-05 に、web app manifest の同じ DW-45 を DW-50 に付け替えた。2026-11-11：Web の `.gz`・`.zst` はエンジンの decoder（コマンドラインと同じ `blastinput::compressed`、ABI v2 の `inflate_begin`・`inflate_chunk`・`inflate_end`）で展開し、名前の規則もエンジンが持つ。壊れた・切れた・名前と違うデータはコマンドラインと同じ文で断る。fflate と fzstd は依存から外した（swebok-improve SW8 DECISIONS 44、Owner-delegated）。2026-11-11：Owner「Q11=a」で Web も `.bz2` を同じエンジンの decoder で読む（SW8 DECISIONS 51、決定 11 は終わり） |
| DW-46 | 2026-11-04 | ロゴを保守者の新しい絵（v3）に替える | 保守者の依頼（chat、2026-11-04「ロゴ、…2026-11-03_losat_logo_mod.svg に替えてほしい」）。PR #815、記録は `web-logo-20261103/DECISIONS.md` 24〜27 と `docs/web/ncbi_ui_mapping.md` §5。新しい A は右脚が細く、底辺は A の内側から右脚の外まで伸びる細い線で、T は 0.24 左に寄る。ロゴを使う所すべて（Web の見出し、ローダー、タブと PNG の icon、manifest の icon、README の SVG）を替える。Owner-delegated 2026-11-04：絵の path は描かれたままの id で持つ、ローダーのペンは v2 と同じ規則で新しい線に合わせて計算し幅は 2.6 のまま、icon の紺の角丸・色・大きさの割合は変えず A を中央に直す、README の `<img width="420">` は変えない |
| DW-47 | 2026-11-05 | Web でも outfmt 6 / 7 の列指定（`-outfmt "6 <fields>"`、`"7 <fields>"`）を作る | 線 WA の WA2-OP-03（W5 の 2 回目の監査）への Owner の答え（chat「WA2-OP-03: 列指定を Web で扱う」）。入れる所は Additional options（DW-42、CLI のとおり）。run は今までどおり outfmt 0・6・7 を書き、6 / 7 で番号の後に語がある `-outfmt` は、その出力を 1 本足す（ABI v2 の stream 4、`docs/web/abi_v2.md` §5・§7。CLI の同じ argv と同じバイト、表の形式の検索が書くので検索は増えない）。結果の画面（Graphic Summary、Descriptions、Alignments、Dot Plot、filter）は std の outfmt 6 と HSP record を読むまま。足した出力は Outputs、Export（`…outfmt6-custom.txt`）、Download All、Run details のコマンドに出る。outfmt 5・10 などの形式は範囲の外：「-outfmt 5: the browser writes outfmt 0, 6 and 7 (6 and 7 with any fields); other formats need the CLI」（Owner-delegated 2026-11-05、記録は `web-audit-20261104/w10/DECISIONS.md`） |
| DW-48 | 2026-11-05 | ABI v1 の入力も NCBI の読み取りで読み、`bio` を依存から外す | Owner の答え（chat、2026-11-05）。ABI v1 の BLASTN・BLASTP・TBLASTX は `bio` で FASTA を読み、NCBI の読み取りと違う入力を拒否していた（TD-1 の凍結、DW-23 の (4)）。v1 を呼ぶのは gbdraw の serial モードだけで（threaded は CLI で、すでに NCBI の読み取り）、変わるのは今エラーになる入力だけである。gbdraw は `losat.wasm` をコミットと sha256 で固定しているので、変更が届くのは再ビルドのときである。この 3 program も `web_api/v1_input.rs` で NCBI の読み取りを使い、`v1_bio.rs`、エンジンの `V1Checks` と v1 だけの題の拒否、`bio` クレートを削除する。引数・形式・要求の誤りの凍結は TD-1 のまま。除かれる残基の検査（座標がずれるので）は gbdraw 側の作業とする |
| DW-49 | 2026-09-29 | `PD-LOSAT-WEB-APP-BOUNDARY` を承認する | 2026-11-05 まで DW-12（DW-12 が 2 つあった）。状態を Accepted（版 1.0）にした。S02 の入口の条件を満たす |
| DW-50 | 2026-11-03 | web app manifest（Android のホーム画面とブラウザのインストール） | 保守者の指示（chat、2026-11-03「web-logo-20261103/NEXT_SESSION_PROMPT.md に従い作業して下さい」）で、前のセッションの挙げた任意の候補に着手した。PR #778、記録は `web-logo-20261103/DECISIONS.md` 17〜23 と `docs/web/ncbi_ui_mapping.md` §5。`public/manifest.webmanifest`：名前は LOSAT、`display` は `standalone`、`theme_color` は帯の紺 #0b3a5e、`background_color` はページの地 #e9eef3、icon は 192 px・512 px と maskable の 512 px。Service Worker はまだ無く（S16）、アプリの中にインストールの案内は出さない（設計 v0.1 §14）。Owner-delegated 2026-11-03：以上の選択、ブラウザ自身のインストールの案内は止めない、iOS 16.4〜18 でホーム画面の LOSAT が自分の窓で開き Safari とデータが別になることと、iOS 18.4 より前では画面の Wake Lock が効かないことを受け入れて記録する。この行は 2026-11-05 まで DW-45 だった（Web の `.gz` の入力と同じ番号を重ねて使っていた） |
| DW-51 | 2026-11-05 | Web は CLI が書く output format を全部作る（DW-47 の「outfmt 5・10 などは範囲の外」を置き換える。Run details の印は DW-59 で外した） | Owner の答え（W10 の最後の報告の質問「outfmt 5 と 10 も Web で作るか」に、chat「outfmt 5（XML）や 10（CSV）なども Web で作ります」「すべてのoutput formatに対応すべき」）。Additional options の `-outfmt` が 0・6・7 以外の、その program の CLI が書く形式（5、8〜12、15、16、20、BLASTN の 17。語があっても無くても）なら、run はその出力を DW-47 と同じ stream 4 に足す（`docs/web/abi_v2.md` §5・§7。CLI の同じ argv と同じバイト。SAM の `@PG` の CL は run の command、archive の Bioseq は全長と読んだままの defline。検索は増えない）。Outputs のタブは `outfmt <値>`、Export の名前は形式の拡張子（`.xml`、`.asn`、`.asnb`、`.csv`、`.json`、`.sam`。語があれば `outfmt10-custom.csv`）と media type、Download All の名前は BLAST+ の `-outfmt` help の名前（`BLAST XML (outfmt 5)` など）。binary の outfmt 9 は Outputs に本文を出さず Export で保存する。Run details の印は記録が 0・6・7 だけなので「Not yet supported」（DW-47 と同じ）。13・14（`-out` の横の side file）と BLASTX の 11 は engine の変更が要るので次の段（線 WA の W11b）で、それまで「-outfmt N is not supported in the browser yet」（Owner-delegated 2026-11-05、記録は `web-audit-20261104/w11/DECISIONS.md`） |
| DW-52 | 2026-11-06 | outfmt 13・14 と BLASTX の 11 も Web で作る（DW-51 の残り） | DW-51 の「すべて」の残り（線 WA の段 W11b）。engine の `run_local` は side file を caller の受け手に渡せる（`OutputSink::Files`：master は writer、各 side file は `SideFileSink` の受け手に、`-out` を受け手の名前として NCBI の規則で名づける。CLI の `-out` の道は変えない）。adapter は 13・14 の stream 4 を ZIP にする（store、CRC-32、日時 1980-01-01 固定、side file を書けた順に足し、最後に master。名前は CLI の `-out results` の file：`results_1.json`…と master `results.json`／`results.xml`。拡張子の無い base なので 13 でも master が並べる名前と side file の名前が同じ）。Outputs は本文を出さず Export（`…outfmt13.zip`、`application/zip`）、Download All は BLAST+ の名前（「Multiple-file BLAST JSON (outfmt 13)」）、Run details と Outputs のコマンドは `-out results` を足す（CLI が file に書く形式なので、その command で ZIP の中と同じ file ができる）。BLASTX の 11 は engine がもう書く（library API の線）ので、adapter の拒否を外す。比べた案：ABI に file 名つきの chunk を足す（ABI の版が変わり、host と worker も変わる）、master を `results`（拡張子なし、CLI の `-out results` と同じ名前）にする（開く program が決まらない）。Owner-delegated（常設指示 2026-09-29、2026-10-07 再確認）、記録は `web-audit-20261104/w11/DECISIONS.md` |
| DW-53 | 2026-11-12 | Web の `-window_masker_db`（線 NP WW1） | 線 NP の DECISIONS 20・23（Owner 2026-10-24「Web で WindowMasker を出す」）。ABI v2 に名前付きの入力ファイルの export を 4 つ足す（`file_begin` / `file_chunk` / `file_end` / `file_release`、版は 2 のまま、`docs/web/abi_v2.md` §4）。counts は argv の値の名前で登録し、adapter が SHA-256 を数え、1 回だけ読む。run は CLI と同じ所・同じ文で counts の誤りを返す。app は instance ごとに counts を多くて 1 つ持つ（§4.6 R1）。画面は BLASTN の「Filters and Masking」の行「Filter」に印とファイルの欄（`docs/web/ncbi_ui_mapping.md`）。判断は線 NP の `WW/DESIGN_ww1.md` §9（Owner-delegated） |
| DW-54 | 2026-11-12 | Web の `-window_masker_taxid`（線 NP WW2） | 線 NP の `WW/DESIGN_ww2.md`（Owner-delegated、常設指示 2026-09-29 / 2026-10-07）。「Species-specific repeats filter for:」の横に select「Taxonomy ID」/「Counts file」。Taxonomy ID の counts は利用者が「Download」を押したときだけ ftp.ncbi.nlm.nih.gov から取り（Range で再開）、このブラウザ（OPFS `windowmasker/<taxid>/`）に残し、検索は ABI v2 の名前 `windowmasker/<taxid>/wmasker.obinary` で WW1 の道に渡す。`docs/web/fetch_design.md` §12、`docs/web/ncbi_ui_mapping.md` §4 |
| DW-55 | 2026-11-24 | Web の WindowMasker タブ（counts 作成・マスク・形式変換） | Owner-delegated（常設指示 2026-09-29 / 2026-10-07）。Results の後ろに主タブ「WindowMasker」を置き、`ToolEngine.describeTool`（`windowmasker -xmlhelp` の解析、DOMParser 不使用）から 3 段階（Make counts `-mk_counts`、Mask `-ustat`、Convert counts `-convert`）の全 option・既定値・選択肢・範囲・排他を読む。実行は `ToolEngine.runTool` を検索と同じ 1 つの `Coordinator` キューに流し、出力と圧縮入力の展開はセッション OPFS（`tmp/`、REQ-20）へ直接ストリームしてページ JS ヒープに溜めない（64 MiB 入力でも増加 32 MiB 未満、オフセット・truncate を維持して `-out X -logfile X` を再現）。複数 FASTA は 1 本の `combined_input.fa`（または Separate）とし、アプリ生成の `-fa_list` は書かない。作成した counts ファイルは Results から「Use in BLASTN」（`-window_masker_db`）と「Mask with these counts」でそのまま使え、BLASTN の「Counts file」行から「Make counts…」でタブを開ける。taxonomy ID 向けの永続保存と差し替えダイアログは次段。`docs/web/ncbi_ui_mapping.md` §3・§4 |
| DW-56 | 2026-11-24 | WindowMasker で作った counts の taxonomy ID 保存と対応状況の印（印は DW-59 で外した） | Owner-delegated（常設指示 2026-09-29 / 2026-10-07）。Make counts・Convert counts が `-out` ファイルへ書いた counts を、利用者が押したときだけ OPFS `windowmasker/<taxid>/` に保存する（`meta.json` は従来のフィールドに `url: ''`・`lastModified: ''` を保ち `made: {run, argv, inputs, engineBuild, madeAt}` を追加、8 MiB ずつ Web Lock の下で書き込み、途中失敗は次回読み取り時に削除。保存済みがあるときは `ReplaceCountsDialog` で確認、別タブが取得中なら拒否）。BroadcastChannel `losat-web:windowmasker` で他タブへ変更を伝え、BLASTN の Taxonomy ID 行に「Made in this browser」を出し、WindowMasker の `-ustat` / `-in` 選択に保存済み一覧（`listCounts`）を並べる。また、ビルド時に `LOSAT/tests/windowmasker/cases.tsv` の NCBI 凍結 exit-0 行から option の組の表を生成し、道具の run の見出しと Run details に「Supported」／「Not yet supported」の印を出す。併せて BLASTN「Counts file」行の補助文レイアウトと、道具の run の保存ボタン表記（「Download output」「Download warnings」）を整え、展開済み `.gz` セッションファイルの参照数管理・preparing / finalizing 取消時の Data 側片付け・`ToolDraft.submit()` の検証後 state 再読込を修正した。`docs/web/fetch_design.md` §12、`docs/web/ncbi_ui_mapping.md` §3・§4 |
| DW-57 | 2026-11-27 | Web の Format Archive タブ（`blast_formatter`） | Owner-delegated（常設指示 2026-09-29 / 2026-10-07）。WindowMasker の後ろに主タブ「Format Archive」を置き、`ToolEngine.describeTool`（`blast_formatter -xmlhelp`）から formatting option の全行を読む。archive（`-archive`）は 3 通り：ファイル、ASN.1 の貼り付け、このセッションの検索の `-outfmt 11` の出力（検索の Outputs の「Format archive…」からも開く）。`-outfmt` の選択肢は LOSAT の `blast_formatter` が今書く 8・9・12 と自由入力だけで、別の形式を書けるようにする PR がその形式を `BLAST_FORMATTER_OUTFMT_CHOICES` に足す（e2e が選択肢ごとに native の CLI と bytes を比べる）。`-rid` は LOSAT の拒否（NCBI はそのサーバに検索を問い合わせる）。下書きは WindowMasker と 1 つの `ToolDraftCore`（`-xmlhelp`、run の files、エンジンが動いている間も含む検証、submit）を共有し、「Run directory」の行は `ToolRunFiles.vue` 1 つ。実行は検索と同じ 1 つの `Coordinator` キューで `ToolEngine.runTool` に流し、エンジンは CLI と同じ `run_body` を通る（線 RG-F3 の PR 7、#1681）。`docs/web/ncbi_ui_mapping.md` §4 |
| DW-58 | 2026-12-20 | engine の Wasm module を gzip のファイル（`engine/losat-web-<serial か threads>-<module の SHA-256 の先頭 16 桁>.wasm.gzip`）にして静的な asset で配信し、ブラウザで展開する（線 WPUB） | Owner の答え（chat、2026-12-20 23:5x JST「gzip 方式に切り替える」。線 WPUB の `DECISIONS.md` 14。R2 と Worker で配信する案（同 1）を置き換える）。理由：Cloudflare Workers Static Assets はどのプランでも 1 ファイル 26,214,400 B（25 MiB）までで、今の module（dev の web.yml run 50467087656 の artifact）は threads 32,856,169 B（build が shared-memory guard を入れた後。artifact は 32,768,526 B）・serial 28,283,973 B と超える。custom section を除き wasm-opt -Oz をかけても threads は 27,307,022 B で超える。build が書く gzip（level 9）のファイルは threads 9,660,237 B・serial 8,828,443 B（2026-12-21）で、上限まで 2.7 倍・3.0 倍の余地がある。R2 と Worker の案は engine の要求がどれも Worker の要求になり、1 アカウントで 1 日 100,000 件（gbdraw と共有）を超えると 429 を返す。静的な asset にはこの上限がない（Cloudflare の文書）。ブラウザでの測定（Playwright 1.65.1 の Chromium・Firefox・WebKit、各 5 回、edge の brotli q5 で送る今の `.wasm` との比較）：展開にかかるのは 0〜20 ms。初回の転送は threads で 9.63 MB（brotli は 7.99 MB）で、50 Mbit/s で 0.25〜0.28 s 遅い。2 回目からは HTTP cache から読む。検索の速さは同じ（module のバイトが同じ）。読み込みのメモリは同じか少ない（Firefox で 75〜107 MB 少なく、多いのは WebKit の 2 回目の 21〜25 MB だけ）。`loadReactor`（`web/packages/losat/src/infra/reactor/instance.ts`）は応答を `DecompressionStream('gzip')` に通し、一方を `WebAssembly.compileStreaming` に、他方を SHA-256 の照合に渡す。asset の表の大きさと SHA-256 は展開した module のもの。`DecompressionStream` の無いブラウザ（SIMD のある Firefox では 89〜112）には、そう書いた UnavailableError を出す。サーバは engine に `Content-Encoding: gzip` を付けてはならない（`web/tools/check_deploy_headers.mjs` が配信先で確かめる）。名前の末尾は `.gz` でなく `.gzip`（Owner-delegated、線 WPUB の `DECISIONS.md` 15、2026-12-21）：Vite の dev と preview のファイルサーバ（sirv）と Apache でよく使う `AddEncoding x-gzip .gz` は `.gz` のファイルに `Content-Encoding: gzip` を付けるが、`.gzip` には付けない。Cloudflare は `.gzip` に型を付けないので、`_headers` の `/engine/*` が `Content-Type: application/gzip` を付ける（`_headers` だけが応答ヘッダを決める）。1 ファイルの上限は、PR の CI（web.yml の `browser-engine`）と配信の前（`web/deploy/build.mjs`）に `web/tools/check_web_dist.mjs` が確かめる。V8 は compile したコードの cache を応答の URL で引くので、展開した stream から compile した module は cache されない（今の `.wasm` でも hit は見られなかった。線 NP WW4k、2026-11-29）。オフラインの段（S16）で要れば、そこで測る。npm package `losat` も同じ `engineFile`（`web/packages/losat/build/reactors.ts`）で書いた `reactors/losat-web-<serial か threads>.wasm.gzip` を持ち、`ENGINE_ASSETS` の URL はそれを指す（plain の `.wasm` は持たない。Node では `node:zlib` の `gunzipSync` で展開する）。`Content-Encoding` を付けて届いた engine が展開できないとき、`loadReactor` はそのヘッダが原因だと書いた UnavailableError を出す |
| DW-59 | 2026-12-21 | 対応状況の印（「Not yet supported」）と「Support status」の節を全画面から外す（線 WPUB の WPUB-MARK） | 保守者に尋ねた（質問 Q-WPUB-MARK）。案 A の内容の draft #2129 が、保守者のアカウントで 2026-12-21 15:21 JST に Ready にされた。言葉での答えは無く、線 WPUB はこれを案 A（すべて外す）と読んだ。保守者の後の言葉があれば、それが優先する。きっかけは保守者の言葉（chat、2026-12-21 12:54 JST、dev の preview で、ブラウザで作った database を検索した BLASTP の結果に）「このNot yet supportedみたいな表示って前消したよね？なんでまた出てるの？」。理由を尋ねる言葉で、外すという決定ではない。外すと、保守者の前の言葉が 2 つ置き換わる：(1) 2026-11-04 の「Supported かNot yet supportedだけでしょ。」の印の 2 語（「verification」などの語を使わない決まりは残る）。(2) 2026-12-01 の「推奨通り」（「"Not yet supported" のときだけ出す」という案への答え。このとき消えたのは、対応済みの run の印と節だけ）。DW-36 の (3) と (7)、DW-51 と DW-56 の印も置き換わり、`PD-LOSAT-WEB-APP-BOUNDARY` の印の文は `PD-LOSAT-WEB-APP-BOUNDARY.d/` の文に替わる（invariant は変わらない）。理由：印は run の option の組を、試験の記録の一部から作った表と照らしていた。表には `-db` の検索が 1 件も無く、PSI-BLAST の欄も無いので、どちらの検索にも、結果が正しくても必ず印が付いた。印は結果の正しさについて何も言わず、誤りのように読めた。質問の推奨は案 A（すべて外す）。案 B（印は残し、`-db` だけを理由には付けない）は推さない：記録に無い組はいつも残り、同じ誤解が続く。残すもの：(1) Run details の先頭の 1 文。手元の subject を 1 以外の `-db_gencode` で検索した TBLASTN・TBLASTX に、以前と同じ条件・同じ文で出す（`web/app/src/domain/ncbi-difference.ts`）。言うのはこの遺伝暗号のことだけで、結果に影響し得る承認済みの差はほかにもある（`docs/manual/src/differences.md`）。(2) engine の無い build の「Development build」。(3) 試験の記録 `docs/web/verification_cells.tsv` と、NCBI・native との照合の試験。外したもの：判定（`domain/verification.ts`）、build 時の表（`build/verification.ts`）、`VerificationBadge.vue`、その試験。`docs/web/ncbi_ui_mapping.md` §3・§4 |
| DW-60 | 2026-12-21 | オフラインでの利用と明示更新の形（線 WPUB の WPUB-OFF。5.9 の `/r/<release-id>/` と `localStorage` を置き換える） | Owner-delegated（常設指示 2026-09-29 / 2026-10-07。線 WPUB の `DECISIONS.md` 19・23・31・36）。release は build 1 回分のサイトで、build が全ファイルの path・SHA-256・大きさと、応答ヘッダーの規則（`_headers`）を `/release.json` に書き、この 2 つの digest の先頭 16 桁を ID にする（ヘッダーだけを変えた build も別の release になる。そうしないと、直した CSP が、release を保存したブラウザに届かない）。内容の digest を名前に持つファイルを使うので、アプリだけが変わった release は engine（18.5 MB）を取り直さない（`/r/<id>/` では release のたびに全部を取り直す）。取得・SHA-256 の確認・固定・古い release の削除はページがし、Service Worker（`/sw.js`）は Cache Storage から答えるだけ（ブラウザは動いていない worker を長い取得の途中でも止める。取得を worker に任せると、release の違うページと worker の間の取り決めも要る）。固定した release の ID も Cache Storage に置く（Service Worker は `localStorage` を読めない）。engine は gzip のファイルのまま持つ（展開した 61.1 MB を持っても、Chromium 159 では compile 済みの code が再利用されず、合計の時間は変わらなかった）。置き換えた release は、使っているタブが無くなり、固定が外れてから 10 分たつまで消さない（次の更新で保存する場所が足りないときだけは、10 分を待たない）。release を保存したブラウザは、engine を待たずに新しい release を尋ねる（保存した engine が動かないときにも修正が届く）。更新が利用者に尋ねずに読み込み直すのは、入力・設定・結果・検索のどれも無いタブだけ。保存した release のページから更新できないときのために、Service Worker と保存したものを消す `web/deploy/remove-service-worker.js` を置く。WebKit の private window では、LOSAT のタブを全部閉じて数秒たつとブラウザがサイトの cache を空にするので、オフラインで使えるのはタブが開いている間だけになる（対策は入れない） |
| DW-61 | 2026-12-21 | 道具の run の状態の行に、入力を読んだ割合を出す（線 WPUB の WPUB-BIGFA、branch wpub-mkprog） | Owner-delegated（常設指示 2026-09-29 / 2026-10-07）。きっかけは保守者の言葉（chat、2026-12-21、dev の preview で 9.4 GB の `.fna.gz` を makeblastdb に渡すと経過時間「Running 1:54」だけが出た）「Reading the records…から進まなかったり、なにこれ、遅くね？」。これまでの「進捗は段階と経過時間だけ。エンジンが測定できる進捗を持ったときに見直す」の条件が、道具の入力については満たされた：道具は Engine worker の中で run のディレクトリ（`RunDirectory`）を通して入力を読むので、読んだバイト数がそこで分かる。経過時間の後に「40% of the input read」、全部読んで run がまだ続く間は「all of the input read」を出す（npm package の `ToolRunOptions.input`。整数の % が変わるたびに 1 通、タイマーは無い）。圧縮したファイルはそのファイルのバイト数で数え、`-in` の複数のファイルは合わせて 1 つの割合にする。出すのは makeblastdb（FASTA・ASN.1）、dustmasker、segmasker、convert2blastmask、windowmasker の `-ustat` と `-convert`。出さないのは、入力を何度も読む `windowmasker -mk_counts`、一部ずつ読む BLAST database の入力、同じファイルを 2 度書いた `-in`（戻る割合や早く終わる割合を出さないため）。makeblastdb は始めに全ファイルの先頭（`.gz` は 64 KiB）を見るので、それより小さいファイルばかりを多く渡すと割合は早く上がる。screen reader には割合を読み上げない。残り時間と、検索の割合は出さないまま（DW-5 は変わらない） |
| DW-62 | 2026-12-21 | 圧縮した入力を 1 回の読みで展開しながら走査し、1 つの入力を 2,145,000,000 バイトまでにして、超えたら理由と次の操作を示す（線 WPUB の WPUB-BIGFA、branch wpub-bigfa） | Owner-delegated（常設指示 2026-09-29 / 2026-10-07）。きっかけは保守者の言葉（chat、2026-12-21、dev の preview で 9.4 GB の `.fna.gz` を TBLASTN の Subject にした）「Reading the records…から進まなかったり、なにこれ、遅くね？」。(1) それまで圧縮した入力は、全体を展開してから走査していたので、展開の間は割合が出なかった。今は展開した分をすぐ走査に渡し、card は最初の範囲から「Reading the records… N%」を出す（N はそのファイル自身のバイト数に対する割合）。読む間に外した入力は、読むのもすぐ止める。(2) エンジンは 1 つの入力を 1 回の確保で受け取り（`losat_web2_alloc`）、32 ビットの Wasm では 1 回の確保は 2^31 バイトに届かない（instance の状態によらず入るのは、実測で 2^31 − 65,604 バイトまで）。Chromium はそれより少なく、file や Blob を 1 回に読めるのは 2^31 − 2 MiB（2,145,386,496 バイト）まで、SHA-256（`crypto.subtle.digest`）に渡せるのは 2,145,386,492 バイトまでで、これを 1 バイトでも超えるとタブごと落ちる。そこで、どれよりも小さい切りのよい数 2,145,000,000 を全ブラウザの上限にした（ちょうどこの大きさの、35,635 レコードのファイルを Subject にした BLASTN が、3 つのブラウザで最後まで終わることを確かめた。2026-12-21、Linux）。ただし、短いレコードがとても多いファイルは、この上限より小さくてもメモリに入らないことがある（150 文字のレコード 1,330 万件、2.1 GB で確かめた）。この時の扱いは (5)。大きすぎる入力はこれまで最後まで読んでから、別の理由（ファイルが読めない）で失敗していた。今は 1 つの定数（`MAX_FASTA_BYTES`）で、圧縮していないファイルは読む前に、圧縮したファイルは展開したバイト数が超えた時に、1 つの run に合わせる入力は合計で断る。数えるのは展開した文字そのもので、圧縮した大きさからは推測しない。(3) 断るだけで終わらせない（退けた案：エラーの文だけ）。Subject が 1 入力なら card に「Make database」を出し、makeblastdb に利用者のファイルをそのまま渡して、できた database を Database の欄に入れる（makeblastdb はファイルをその場で読むので、この上限がない）。複数の入力の時は Tools > makeblastdb を案内し、Query では分割を勧める。FASTQ・GenBank・EMBL や byte order mark で始まるファイルには、どちらも勧めず、上限の下の時と同じ文で FASTA への変換を勧める（makeblastdb もそのファイルを読めないため）。合計だけが超える時は各 card には出さず、Run LOSAT か Make database を押した時に言う（どの入力も単独では正しいため）。(4) Run LOSAT を押した時、ページは入力を Engine worker へ 16 MiB ずつの断片に写して移す。それまでは全体を 1 つのまま複写して渡していて、WebKit では約 1.5 GB から上でタブが落ちた（1.2 GB は通り、1.6 GB で落ちる）。入力の点検は 1 回ごとに自分の instance を使い、終わったらそのメモリ（入力の約 2 倍）を返す。(5) 上限より小さくても、レコードが多すぎてメモリに入らない入力は、大きすぎる入力と同じ扱いにする（branch wpub-bigfa-records）。走査の答えは 1 つの JSON の文字列だったので、Chromium では文字列の長さの上限（536,870,888 文字）を超えると「Unexpected end of JSON input」という別の理由で失敗していた（150 文字の read なら約 300 万本、タンパク質なら約 180 万本から）。今は、レコードをエンジンからページまで列（stream 16、ABI 23）で渡し、どの層も 1 レコードごとのオブジェクトや文字列を持たない（線 WPUB-DB-READ の項目 WPUB-DBREAD-COLS と -TABLE、2026-12-27）。走査の終わりにエンジンが持つのは 1 レコードあたり約 166 バイト（前は 556 バイト）で、先に足りなくなるのは走査ではなく点検のエンジンのメモリ（4 GiB）である。3 つのブラウザ（Linux、2026-12-27）で、150 文字の read は 600 万本（0.96 GB）が点検まで通り、900 万本と 1,200 万本は走査が通って点検で足りない。350 文字のタンパク質は 180 万本が通り、360 万本は点検で足りない（Chromium）。足りない時は「This input needs more memory than the browser can give.」と言い、Subject には「Make database」を出す（makeblastdb は 150 文字の read 1,330 万本、2.1 GB を 1.2 GB のメモリで 26 秒で読んだ）。走査は通っても点検でメモリが足りない入力（4,000 文字のレコード 53 万件、2.1 GB）は、card にレコードの表を残して同じことを言い、レコードを外せばもう一度点検する。その入力の Run LOSAT は、点検より多くのメモリが要るので、押した時に断る。メモリは別の時には足りることもあるので、この判定は覚えておかず、program を変えた時などに読み直す・点検し直す（退けた案：上限を超えた入力と同じく、二度と読まない）。走査は、展開と点検と同じく、1 回ごとに別の engine のインスタンスで行い、終われば捨てる。1 つを共有していた間は、一緒に読んだ別の入力まで、同じ 4 GiB の中で止まっていた（退けた案：止まった方だけを読み直す。2 つ合わせて入らない時に、どちらも入るのに断る）。同時に走るのは 8 つまで（`MAX_SCANS`）。その理由はメモリではなく、展開の `MAX_INFLATIONS` と同じく、1 つの走査が engine のインスタンスを 1 つ持ち、タブのアドレス空間に入るインスタンスは Chromium で約 124 だからである。読みが 8 つより少なければ、どの入力も待たない。メモリは、ふつうの入力ならインスタンス 1 つが数 MiB（最初の 3.9 MiB に、1 レコードあたり約 166 バイト）である。レコードが多い入力では、そのほかに答えの列の写し（1 レコードあたり約 84 バイト）を持つ。read 600 万本（0.96 GB）の走査と点検を通した最大は、Chromium で約 5.0 GiB、Firefox で約 4.4 GiB、WebKit で約 6.8 GiB だった（列にする前は、Firefox で 8.7 GiB、WebKit で 10.6 GiB を使って点検で足りなくなり、Chromium は走査で断った）。そのような入力を 8 つ同時に読めば、その 8 倍になりうる。決めたこと：メモリのために待たせない（Owner-delegated、規則は保守者の 2026-11-05 の言葉「速さは代償があってほしくない」と P4：メモリを減らす仕事は時間を代償にしない。メモリのための待ち・同時数の上限・絞りは使わない）。退けた案：同時に 2 つまで。最悪の場合は 2 × 約 5 GB（Chromium）になり、250 個のファイルを一度に開いた時に読み終わるまでの時間も 8 つの時とほぼ同じだった（Chromium、2026-12-22。200 バイトのファイルは各 12 回の中央値で 6.49 秒と 6.00 秒、`.gz` は各 6 回で 5.80 秒と 6.46 秒）が、長い読み（圧縮したゲノムなら数十秒）が 2 つ走っている間に貼り付けた入力は、どちらかが終わるまで「Reading the records…」のまま待つ。待たせずに最悪の場合を下げる道が、上の列で渡すことである。64 ビットの Wasm は §2.3 のまま |
| DW-63 | 2026-12-21 | makeblastdb が書くファイルを、run の途中からブラウザの保存領域へ移す（線 WPUB の WPUB-TOOLSTREAM、branch wpub-tool-stream） | Owner-delegated（常設指示 2026-09-29 / 2026-10-07）。それまで makeblastdb の書いたファイルは、run が終わるまで全部 Engine worker のメモリにあり、100 億塩基の FASTA（`.gz` で 2.8 GB）から作る 2.5 GB の database では、ページのメモリの最大が約 2.7 GiB になった（Chromium、headless、1 回の測定）。今は、run が作って書き込み専用で開いているファイルが 1 MiB を超えたら、そこからは 1 MiB ずつ worker を出て保存領域に入る（同じ入力で最大 約 0.5 GiB）。(1) 途中で出すかどうかは、拡張子の一覧ではなく、ファイルの開き方と大きさで決める。書きながら読むファイル（`.ndb`・`.pdb` などの LMDB）、1 MiB 以下のファイル、利用者のファイル、run のディレクトリの外（`/outside`）のファイルは、これまでどおり run の終わりまで worker が持つ。出したファイルも、先頭の 1 MiB は worker に残す。makeblastdb は `.njs`・`.pjs` を書くために、できた database をもう一度開いて index ファイル（`.nin`・`.pin`）の先頭（72 バイトと title）を読むからである（28 通りの option で、run が作ったファイルへの読み出しを全部記録して確かめた。ほかに読むのは LMDB のファイルと alias ファイルだけ）。それより先を読む run があれば、その run は失敗として終える（ファイルが欠けたまま成功に見えることはない）。採らなかった案：拡張子の一覧（道具とエンジンの変更に付いていけない）、worker の中で Blob にする（保存領域と 2 重に持つ）。(2) ファイルの名前は run の終わりに決まる（volume が 1 つなら `db.00.nsq` は `db.nsq` になる）ので、名前は最後に渡す。npm package `losat` には `ToolSinks.onDirectoryFile` を足し、`onFile`（名前が先に来る）の動きは変えない。採らなかった案：`onFile` の意味を変える（今の利用者のコードが壊れる）。database の中身は変わらない |
| DW-64 | 2026-12-22 | losat.app を、main への push から Cloudflare Workers Builds が組み立てて公開する（線 WPUB-CFBUILD） | 保守者の答え（質問 Q-WEB-CFBUILD、2026-12-22「すべて A」。同日 12:29 JST ごろ「Cloudflare 経由への切り替えも今始めて」）。engine の置き場と Cloudflare の設定の仕方も保守者の答え（質問 Q-CFB-REL と Q-CFB-LOGIN、同日 12:50 JST「すべて推奨通り」）。細部は Owner-delegated（常設指示 2026-09-29 / 2026-10-07）。(1) engine は GitHub が前もって作る：dev と main への push の後に、web.yml の job `engine-archive` が 2 つの module を 1 つの archive にして、固定の tag `web-engine` の pre-release に置く（LOSAT のリリースではない）。archive の名前は、engine のビルドが読むソースの git の object ID の SHA-256 から作る。ビルドの後の commit が要らず、ソースが同じなら dev で作った archive を main が使う。Auto-merge によるマージは push の実行を起こさないので、dev の最新の commit の archive が無いときは、`dev-head.yml` の job `engine` が、定期の確認（多くて 4 時間に 1 回。GitHub が起動を間引くことがある）で web.yml を dev で始める。(2) Cloudflare は main への push ごとに、`web/deploy/build.mjs`（archive を取得し、サイトをビルドして `check_web_dist.mjs` で確かめる）と `web/deploy/deploy.mjs`（Worker Preview に置いて `check_deploy_headers.mjs` で確かめ、通ったら losat.app に公開して、もう一度確かめる）を実行する。公開するのは main の最新の commit だけで、それより古い commit のビルドは何も公開せずに終わる。archive がまだ無いときは何も公開せずに終わる（続け方は `web/deploy/README.md`）。(3) Worker の名前、ドメイン、測定 ID は `web/deploy/site.ts` だけにある。(4) web-deploy.yml とその手動の配備（`dry-run`・`preview`・`production`）は無くし、道具の試験は web.yml の job `deploy-tools` に移した（`web result` が待つので、設定を読めない cf の更新は dev に入らない）。GitHub に Cloudflare の secret は要らない。採らなかった案：Cloudflare で engine もビルドする（約 12 分かかり、1 回のビルドの上限は 20 分）、archive の名前を repository のファイルに書く（engine が変わるたびに 2 つ目の commit が要る）、Wasm を git に入れる（engine が変わるたびに clone が約 18 MB 増える）、dev の preview を Cloudflare に作らせる（main 以外の branch は全部か無しかしか選べず、1 日に数十回の push に対して、ビルドは同時に 1 つ、1 か月に 3,000 分まで） |

### 0.5 この計画で下した技術判断

保守者の決定ではなく、この計画の判断である。根拠が変われば、この表を改訂して変更できる。

| ID | 判断 | 理由 |
|---|---|---|
| TD-1 | Web ABI v2 は `losat_web2_*` という別の名前にし、v1 と同じ Wasm モジュールに共存させる。v1 は、fail-fast の欠陥の修正を除いて凍結する（凍結するのは v1 の引数・形式・誤りの扱いで、v1 は `run_local` で CLI と同じエンジンを使うので、エンジンを NCBI に合わせる修正は v1 の検索結果にも及ぶ。S07+ の第 9 回の監査で確認。全 program が共有するスレッドの上限の誤りの文言は、S07+ で末尾に LOSAT が対応しないことを示す句を足したので、v1 でも同じ句が付く。誤りの扱い（検索の前に失敗し、スレッドを起動しない）は変わらない。FASTA の入力の読み方は 2026-11-05 に凍結の対象から外した（DW-48）：BLASTN・BLASTP・TBLASTX の v1 も NCBI の読み取りで読み、`bio` と v1 だけの入力の検査をやめた）。v1 の廃止は、gbdraw が v2 へ移る時点で別に決める | v1 を feature で外すと、既存の serial ビルド（`--no-default-features`）から v1 の export が消え、gbdraw が壊れる（`LOSAT/tests/build_wasi_artifacts.py` の serial-reactor） |
| TD-2 | 各 program の検索と出力は、1 本の核の入口 `run_local` だけを通す。CLI の `run`、v1 の `run_web_pair*`、v2 は、それぞれの入力の形を変換して `run_local` を呼ぶ薄い層にする | 入口が 3 本に分かれると、互いにずれていく（`CONTRIBUTING.md` は並行した実装経路を拒否の理由に挙げている） |
| TD-3 | HSP と outfmt 6 の行・outfmt 0 の節との対応は、formatter が「どの HSP を書き始め、書き終えたか」を観測者に知らせることで取る。出力の順番や、テキストの行頭で推測しない | formatter ごとに並べ方と表示する範囲が違う。例：BLASTX の outfmt 0 は、既定では先頭 250 subject のアラインメントだけを示す（`LOSAT/src/algorithm/blastx/args.rs:918-922`） |
| TD-4 | 1 回の検索から複数の形式を出す。形式ごとの hit list の大きさが違うとき（`-num_descriptions` / `-num_alignments` を与えたときだけ起きる）は、大きさごとに `run_local` を 1 回呼ぶ（tabular が先。大きさが同じなら今までどおり 1 回）。それ以外で、形式ごとに解決した検索オプションが食い違う場合は、`run_local` が明示的なエラーで止める | NCBI では hit list の大きさが出力形式によって決まる（`blast_args.cpp:2894-2973`）。LOSAT は O1b（ncbi-parity DECISIONS 7・10）で全 program が `-num_descriptions` / `-num_alignments` を受け付けるようになり、ネイティブで使える option は Web でも使えるという Owner の決定（DECISIONS 19）により、Web が拒否する理由が無くなった。小さい hit list は大きい hit list の先頭ではない（前段の list が alignment を延ばす前に subject を追い出す）ので、大きさごとに検索しないと、各 stream は CLI がその形式だけで出す出力にならない。記録と結果画面は tabular の list に従い、outfmt 0 の節は、outfmt 0 がその subject について tabular の list と全く同じ HSP を示すときだけ結ぶ。**2026-10-25（DECISIONS 22）：** この方針で Web が `-num_descriptions` / `-num_alignments` を受ける。`docs/web/abi_v2.md` §7 |
| TD-5 | 検証の期待値は、表の升目（program × 形式 × プロファイル × 実行経路）ごとに出どころを決める。認証済みの凍結バイトがあればそれを使い、無ければ同じ commit のネイティブ CLI を単一形式で実行した出力を使う。後者は「native-equivalent, not NCBI-certified」と表示する | 既存の manifest は 1 件につき 1 形式しか固定していない（例：`blastp_v010_parity_manifest.tsv` と `tblastx_v010_parity_manifest.tsv` はすべて outfmt 6） |
| TD-6 | アダプタは別の crate（`web/adapter/`）にし、reactor の起動（toolchain の `crt1-reactor.o` と `--entry=_initialize`）は `web/adapter/tools/build_reactors.py` が link 引数として渡す。アダプタは build script を持たない（2026-12-29 まで：`LOSAT/build.rs` の `rustc-cdylib-link-arg` が依存先の cdylib にも渡ることを使った。Cargo が「意図しない許容で、将来 error にし得る」とする渡し方で、LOSAT の library から cdylib を外すと警告になる）。`[profile.release]` と Wasm の rustflags は写しを持ち、ビルドの同一性の検査（`web/adapter/tools/check_build_identity.py`：依存の版、profile、rustflags、アダプタに build script が無いこと）で、ずれを機械的に検出する | 規約の範囲を分けたまま（DW-1）、認証済みの command-WASI と同じ条件でビルドする。別の Cargo root は、LOSAT の profile、`LOSAT/.cargo/config.toml` の `+simd128`、`Cargo.lock` を引き継がない |
| TD-7 | スレッド版の共有メモリの最大値は 65,535 ページ（4 GiB − 64 KiB）と宣言する（DW-28。2026-10-12 に改訂。それまでは 16384 ページ、1 GiB）。link の引数 `--max-memory=4294901760` を、`LOSAT/.cargo/config.toml` とその写し `web/adapter/.cargo/config.toml` の `wasm32-wasip1-threads` の rustflags に置く（TD-6 の同一性の検査が 2 つを比べ、成果物の JSON の `target_rustflags` と `memory.maximum` に記録される）。host は宣言された最大値で共有メモリを作り、確保できないときは 49,152・32,768・24,576・16,384 ページの順に下げる。各候補は初期サイズより 1 ページ少なく作って 1 ページ伸ばし、作成と伸長の両方が通った最初の候補を使う。16,384 ページ（改訂前の最大値）も確保できないときは、改訂前と同じく、アプリは serial の module で実行し（§4.7）、Node の host は失敗にする。JavaScript の host は、Wasm から受け取るポインタと長さを符号なし（`>>> 0`）で扱う（`docs/web/abi_v2.md` §3・§6） | 1 GiB は Rust の `wasm32-wasip1-threads` ターゲットの既定の link 引数（`--max-memory=1073741824`）で、技術的な上限ではなかった。取り込むメモリの最大値はモジュールが宣言した最大値を超えられないので、上げるには link の引数を変える（wasm-ld は最後の `--max-memory` を使う）。変更の前後で threaded の reactor の差は import 節の最大値の 3 バイトだけで、code と data の節は同じ（`docs/evidence/wasm_memory_max_20261012/README.md`）。65,536 ページにしない理由：メモリのバイト数が 32 ビットに収まらなくなり（wasi-libc の `sbrk(0)` と dlmalloc の区画の終端が 0 に折り返す）、実測でも最後の 1 ページは割り当てに使われなかった。1 GiB より下げない理由：serial の module のメモリは前もって予約されず端末が許すところまで伸びるので、小さい最大値の threaded よりも大きな検索を終えられることがある（改訂前の動作を悪くしない）。段階的に下げる理由：共有メモリは作るときに最大値の分のアドレス空間を予約する。JavaScriptCore は予約できないと `RangeError` を投げ、guard 領域を使わない V8（Android、アドレス空間の制限）は黙って小さい予約に下げ、最後は初期サイズだけになって伸ばせない。符号なしで扱う理由：2 GiB 以上のポインタは JavaScript に負の数で届き、`node:wasi` は `EINVAL` を返し、ブラウザの WASI shim は範囲外の例外か別の場所への書き込みになる（serial の module は最大値を宣言しないので、この問題は上限を外す前からあった） |
| TD-8 | 索引用の FASTA の走査（`scan`）は、アプリの抽出のためだけの例外として置く。検索に渡す入力は、各 program の解析器が読む。`scan` は解析器の種類（`bio::io::fasta` 型か、BLASTX の NCBI 型か）を受け取り、その解析器とだけ性質試験で照合する。食い違いの最終的な判定は、`register` の時点のエンジンの解析結果との照合で行う | BLASTX の解析器は NCBI の CFastaReader に従い、`;` などで始まる行を読み飛ばす（`LOSAT/src/algorithm/blastx/input.rs`）。`bio` はそうしない。1 つの走査で両方と一致させることはできない |
| TD-9 | 既存の不具合のうち、BLASTP と TBLASTN の outfmt 0 の座標の桁数（NCBI は 0 始まりの最大値、LOSAT は 1 始まりの最大値から求める）は、S07 で NCBI の規則の 1 つの関数にまとめて直す。BLASTX の関数は変えない（DW-10） | BLASTN の outfmt 0 も同じ規則を使うので、共有の部品として直すのが最も小さい。境界（最大の座標が 10 の累乗）でだけ出力が変わり、変わる凍結出力は NCBI と一致することを示せる（S06 の `docs/evidence/losat_web_e2a/AUTHORITY.md` §D.1） |
| TD-10 | BLASTN の得点のオプション（既定以外の reward / penalty / gap）は、S07+ で NCBI と同じにするか、明示的に拒否する。アプリが認証されていない BLASTN の得点を出さないよう、S12 の前に終える | S06 で、NCBI が拒否する 34 の組合せを LOSAT が実行し、NCBI が受け付ける 17 の組合せで結果が違うことが分かった（`AUTHORITY.md` §D.5）。outfmt 0 の移植（S07）とは原因が別なので、段階を分ける |
| TD-11 | reactor は、ビルドした checkout のパスと `CARGO_HOME` を `--remap-path-prefix` で固定の名前に置き換えてビルドする。TD-6 の rustflags の比較は、この置き換えだけを差として認める。S07 で入れ（reactor を作り直し、full の V-ABI を再実行するため）、S16 の V-PRIV で公開物にローカルのパスが無いことを確かめる | アダプタは LOSAT を path 依存として使うので、エンジンのコードの panic の位置に checkout の絶対パスが入り、登録簿の crate の位置には `CARGO_HOME` が入る（S05 の独立監査、`docs/web/abi_v2.md` §2）。公開物にビルドした機械のパスを残さない。置き換えはコードの働きを変えない。S07 で、置き換えの後の reactor にローカルのパスが無いことを確かめた。バイトは checkout のパスにはなお依存する（path 依存の crate の Cargo の metadata hash が記号の名前に入る）ので、同一性の記録に checkout のパスを残し、再現は同じパスで行う |
| TD-12 | BLASTN の入力は、LOSAT の `bio` の読み方と NCBI の `CFastaReader` の読み方が同じものだけを受け付ける。違いは `U`（NCBI は `T` として読む）だけを移植し、ほかの違い（定義行の先頭の空白・制御文字・非 ASCII、IUPAC の文字以外の残基）は明示的に拒否する。v2 のアダプタは `register` で同じ検査をする。NCBI の読み込み器の移植は未決事項にした（§10） | NCBI の読み込み器の移植には、アダプタの索引の走査（TD-8）に新しい解析器の種類が要り、S07+ の範囲を超える。拒否する入力は研究で使う FASTA では稀で、黙って違う結果を出すより安全である（S07+、`docs/evidence/losat_web_e2c/AUTHORITY.md` §E） |
| TD-13 | BLASTP・TBLASTN・TBLASTX の既定以外のオプション（行列、gap、threshold、word size、window、`-comp_based_stats`、`-seg`、遺伝暗号、e-value の書き方など）は、S08+ で NCBI と同じにするか、明示的に拒否する。BLASTX は SX で同じことを行う。S12 の前に終える | 認証済みの fixture は既定の値だけを使う（`LOSAT/tests/blastp_parity_options.sh` など。例外は承認済みの遺伝暗号だけ）。S07+ で BLASTN の既定以外の値に多くの差が見つかった（`docs/evidence/losat_web_e2c/AUTHORITY.md`）が、ほかの program は比べていない。これらのオプションはアプリの検索画面に出るので、S07+ と同じ扱いにする（2026-09-29、推奨案で進める保守者の指示による）|
| TD-14 | BLASTN は、複数の query を NCBI と同じ query の batch（`CBatchSizeMixer`、`good_init_extends` による後の batch の大きさ）に分けて検索する。S07++ で移植し、S07+ の batch に依存する明示的な拒否をなくす。S12 の前に終える | S07+ の第 7 回の独立監査で、NCBI の近似の ungapped 伸長が query の塊（batch）の端で止まるため、batch の境の query の端で、既定のオプションでも LOSAT の HSP が増えることが分かった（`docs/evidence/losat_web_e2c/AUTHORITY.md` §K）。以前からの差で、S07+ の範囲（得点のオプションと入力の読み方）の外の、エンジンの構造の変更なので、段階を分ける（2026-09-30、推奨案で進める保守者の指示による）|
| TD-15 | BLASTN の `BATCH_SIZE`・`CHUNK_SIZE`・`OVERLAP_CHUNK_SIZE`・`PRE_FETCH_SEQS_LIMIT` の整数でない値は、明示的に拒否する（NCBI の `NStr::StringToInt` の失敗と同じ値を、NCBI の誤りの文言を再現せずに止める） | NCBI の誤りは `CStringException::what()` で、オラクルの build のソースのパスと行の番号（`/opt/conda/conda-bld/…/ncbistr.cpp`）を含み、NCBI の公式の build とも違う build に固有の文字列なので、バイト一致の対象にできない（S07+++b の技術判断。終了コードも NCBI の 255 と違う 1） |

---

## 1. 現状とのギャップ

`0627c88f5`（`origin/main`）時点のコードを調べた結果である。行番号はこの commit のものである。

| # | 設計書の要求 | 現状（根拠） | 必要な作業 |
|---|---|---|---|
| G1 | 5 program（`REQ-01`） | 5 program すべてが `main` にある。BLASTX は PR #106 で統合されたが、BLASTX v0.2.0 の受入判定は HARD_FAIL、リリースは HOLD のままである（merge commit のメッセージと `docs/evidence/losatx_stage_g_authority_v3/`） | BLASTX の認証は LOSATX 計画で完了させる。このブランチでの BLASTX の扱いは、その後に行う（DW-10、SX） |
| G2 | 全 program で outfmt 0（`REQ-01`） | BLASTN は 6/7 だけ（`LOSAT/src/algorithm/blastn/hsp.rs:30-43`）。TBLASTX は 6 だけ（`LOSAT/src/blastinput/value_parsers.rs:313-320`）。BLASTP・TBLASTN・BLASTX は 0/6/7 | BLASTN の outfmt 0、TBLASTX の outfmt 0/7 を移植する（DW-6） |
| G3 | 1 回の検索から複数の出力（設計書 §10.1） | どの入口も、1 回の実行で 1 形式だけを書く（`LOSAT/src/web_api.rs:614-760`）。出力の書き先も program ごとにばらばらである。TBLASTX は少なくとも 4 か所から書き、そのうち 1 つは writer thread（`LOSAT/src/algorithm/tblastx/blast_engine/run_impl.rs:1352`）、1 つは `wasm-threads` のときだけコンパイルされる（同 `:3061-3064`） | 出力を 1 か所に集め、1 回の結果を複数の formatter に配る（§4.3） |
| G4 | 構造化結果（設計書 §10） | program をまたぐ共通型は `common::Hit`（`LOSAT/src/common.rs:78-183`）だけで、subject frame・整列文字列・ID を持たない。`report::PairwiseHit`（`LOSAT/src/report/pairwise.rs:76-102`）は outfmt 0 の入力で、BLASTP・TBLASTN・BLASTX が outfmt 0 のときだけ作る。BLASTN と TBLASTX は作らない | 全 program が、並べ終えた最終の HSP 一覧から `PairwiseHit` を作る（§4.4） |
| G5 | 入口の構成 | BLASTP にはレコードを受け取る共通の経路があり、CLI と v1 はそこを通る（`LOSAT/src/algorithm/blastp/blast_engine.rs` の `run_resolved_with_records`）。ほかの program のメモリ上の入口は wasm32 のときだけコンパイルされる（例：`blastn/blast_engine/run.rs:4349`、`tblastx/blast_engine/run_impl.rs:572`）。TBLASTN にはファイルを読む `run(self)` しか無い（`LOSAT/src/algorithm/tblastn/args.rs:382`）。BLASTX は 10,002 文字ごとの query バッチで検索と整形を繰り返す（`LOSAT/src/algorithm/blastx/web.rs:100-147`、`query_setup.rs:81`） | ターゲットに依存しない 1 本の入口 `run_local` にまとめる（TD-2、§4.2） |
| G6 | 警告 | 警告はプロセスの stderr に直接書かれる。BLASTX は formatter の中で query ごとの警告を書く | 警告の書き先を 1 つにし、形式を増やしても 1 回だけ出す（§4.3） |
| G7 | Subject の保持（`REQ-07`） | 呼出しをまたいで保持するのは、解析済み FASTA のハンドルだけで、対応するのは BLASTP と BLASTX（`web_api.rs:695-760`）。過去の Wasm 性能計画には「永続 Worker pool や検索間の可変状態 cache を混ぜない」とある（`docs/archive/wasm_remaining_work_implementation_plan_20260915.md:86`） | 出力バイトの同一性を条件に、PD で許可した（§4.6） |
| G8 | 取消と進捗（`REQ-08`） | エンジンにも ABI にも無い。gbdraw は Worker を終了して取消している | 初期は Worker の終了で取消す（§2.3）。進捗は段階と経過時間（DW-5）と、道具の run が入力を読んだ割合（DW-61） |
| G9 | 領域の指定（`REQ-06`） | BLASTN・BLASTP・TBLASTX は `-query_loc` / `-subject_loc` を定義しておらず、CLI が未知の引数として拒否する。TBLASTN は `-query_loc` を未移植の名前として拒否し（`LOSAT/src/cli.rs:187-193`）、`-subject_loc` も拒否する（`LOSAT/src/algorithm/tblastn/args.rs:364`）。BLASTX は v0.2.0 の範囲外として両方を拒否する（`cli.rs:238-246`） | 4 program へ移植する（S11）。BLASTX は SX で移植する（DW-11） |
| G10 | 引数（設計書 §11.2） | BLASTX の Web 入口は、CLI と同じ clap パーサに argv を渡す（`LOSAT/src/algorithm/blastx/web.rs` の `parse_args`）。BLASTN・BLASTP・TBLASTX の v1 は、手書きの小さな引数パーサと、それ自身の既定値を持つ（`web_api.rs:227-610`）。TBLASTN は Web に公開されていない。TBLASTX の v1 は outfmt を検証せず常に 6 を出していた（S01 で修正済み） | v2 は argv と clap で統一する。v1 のパーサは凍結する（TD-1）（2026-11-24 注: v2 と CLI は線 RG の K4i-2b から NCBI の引数の読み手で読み、K4i-3c から各 option の型が `from_args` で読む。clap が残るのは v1 の BLASTX・TBLASTN の凍結した command の写しだけ） |
| G11 | ブラウザでの並列実行（設計書 §9.1） | rayon のプールは検索ごとに作られ、N-1 本を thread-spawn する（`LOSAT/src/utils/threading.rs:93`）。serial のビルドは `-num_threads` が 1 を超えると拒否する（同 `:64-77`）。ブラウザ用の host は gbdraw にしか無い | スレッド版 reactor 用のブラウザ host を新設する（S09）。serial に切り替えるときは argv の `-num_threads` を 1 にする（§4.7） |
| G12 | メモリ（設計書 §9.2） | スレッド版の共有メモリの最大値は 1 GiB（16384 ページ）だった。これは Rust のターゲットの既定の link 引数だった。reactor を繰り返し呼ぶとメモリが増える問題が未解決（`docs/wasm_reactor_memory_followup_20260914.md`） | 最大値を 65,535 ページに上げた（DW-28、TD-7）。端末ごとに確保できた最大値を実測して記録する。instance を作り直す方針を持つ（§5.5） |
| G13 | 検証の表示（`REQ-18`） | v0.2.0 のリリース判定では browser/reactor ABI は認証の範囲外（`docs/release/v0.2.0.md`）。既存の manifest は 1 件につき 1 形式だけを固定している | 升目ごとに期待値の出どころを決める（TD-5、§6） |
| G14 | フロントエンド | リポジトリにフロントエンドもブラウザの CI も無かった | S01 で `web/app` と `.github/workflows/web.yml` を新設した |

**変えてはいけない制約**：BLASTN・BLASTP・TBLASTX・TBLASTN は、subject を外側に回すループで検索し、全検索が終わってから query 順に出力する。BLASTX は query バッチごとに検索と整形を繰り返す。TBLASTX は全 query の平均長を使い（`run_impl.rs:1003-1005`）、TBLASTN は 20,000 残基の query バッチ単位で統計を取る（`tblastn/args.rs:468-472`）。したがって、**query や subject を分割して独立に検索し、結果をつなぐことはしない**（結果が変わる）。

---

## 2. SOLID / KISS / DRY / YAGNI の適用

### 2.1 アーキテクチャでの適用

| 原則 | 決定 |
|---|---|
| **S** 単一責任 | 変更の理由ごとに 3 つに分ける。`LOSAT/`：NCBI パリティ（変わる理由は NCBI との差だけ）。`web/adapter/`：ABI の契約（ポインタの受け渡し、ハンドル、直列化、FASTA 索引）。`web/app/`：利用者の体験（画面、ジョブ、保存、書き出し） |
| **O** 開放閉鎖 | program の違いは `ProgramDescriptor` の表に書く。program を足すときは、descriptor 1 行と試験 manifest 1 つを足すだけにし、画面・Worker・書き出しのコードは変えない |
| **L** 置換可能性 | `BlockStore`（OPFS / Memory）と `EngineRuntime`（threaded / serial）は、同じ契約試験を通る実装どうしとして入れ替えられる。「同じ入力なら同じバイト」を契約試験で保証する |
| **I** インターフェース分離 | UI は wasm のポインタも Worker のメッセージも知らない。アプリ層が使うのは `EngineGateway`・`DataGateway`・`Downloader` の小さな interface だけ |
| **D** 依存性逆転 | アプリ層は上の interface にだけ依存し、実装は起動時に組み立てる。試験では FakeEngine などを差し込む。これにより、エンジン側が出来る前からアプリ側を進められる |
| **KISS** | 物理構成は UI・Data worker・Engine worker（＋スレッド用 worker）の 3 種類だけ。検索条件の表現は LOSAT CLI の argv ひとつ。取消は Worker の終了だけ。進捗は段階と経過時間、道具の run では入力を読んだ割合も（DW-61） |
| **DRY** | ① program ごとに核の入口は `run_local` の 1 本（TD-2）。② argv ひとつで、実行・入力検証・CLI コマンドの表示・セッションをまかなう。③ 既定値・選択肢・help は CLI の定義から取る（2026-11-23 から、選択肢は NCBI の引数の表、既定値は NCBI の XML の `<default>`。線 RG の K4i-2b。2026-11-24 から help・takes_value・option の一覧と順も NCBI の引数の表。線 RG の K4i-3a）。④ 検索に渡す FASTA は各 program のエンジンの解析器が読む（索引用の走査は TD-8 の例外）。⑤ NCBI 形式の数値整形と詳細アラインメントは、既存の formatter の出力をそのまま使い、TS で作り直さない。⑥ 応答ヘッダーは `web/app/public/_headers` の 1 か所で定義する |
| **YAGNI** | 結果アーカイブ形式、協調取消、部分読み出し、前処理キャッシュ、形式ごとの別の検索、複数の計算プール、query ごとの途中経過は作らない。そのうち前の 5 つは §2.3 のトリガーが立ってから入れる（共有メモリの拡大は DW-28 で行った） |

**`web/` の中の線引き**：BLAST が定義する値（スコア、E 値、identity、被覆率、NCBI 形式の数値やアラインメントの整形）を計算・整形するコードは `web/` に置かない。必要なものはエンジンから受け取る。こうすると、NCBI 参照コメントの要らないアプリのコードと、NCBI が権威となるコードとが混ざらない。

### 2.2 ワークフローでの適用

| 原則 | 決定 |
|---|---|
| S | 1 セッションで扱うのは 1 段階で、成果は 1 つのゲート記録。エンジンのパリティ作業とアプリの作業を同じコミットに混ぜない。エンジンの中でも、入口のまとめ直し（出力を変えない変更）と移植（出力を変える変更）を別のセッションにする |
| O | 新しい program や実行経路は、manifest と検証の升目の表に行を足すだけで検証の対象に入る |
| KISS | ゲートの種類は「バイトの同一性」と「E2E 試験の合格」の 2 つに揃え、エンジンのまとめ直しには性能の非退行を足す。ブランチと worktree は、エンジン側とアプリ側の 1 つずつ（DW-7） |
| DRY | 共通の手順（ブランチの確認、コミット、引き継ぎ、レビュー）はセッション README に一度だけ書き、計画書と各指示書はそれを参照する。期待値は既存の凍結バイトを参照し、コピーしない |
| YAGNI | 各セッションの指示書には、目的・入口の条件・作業・完了条件だけを書く。実測に依存する細部は、前のセッションが引き継ぎのときに書き足す |

### 2.3 簡素化と後から入れる条件（トリガー）

| 設計書の提案、または起こり得る要求 | 初期の実装 | 後から入れる条件 |
|---|---|---|
| 共有メモリ上の協調取消フラグ（設計書 §9.4） | Engine worker とスレッド用 worker をすべて終了する。Data worker の保持物は残す | 取消の後の再準備（instance の生成と Subject の再登録）の実測時間が、保守者の決める閾値を超えたとき。そのときは NCBI の `TInterruptFnPtr` を移植する（§4.9）。S09 の実測：取消そのものは 0〜1 ms、取消の後の再準備は最大 0.61 s（Firefox、4.6 Mb の Subject と 5.5 Mb の query）、Chromium と WebKit は 0.14 s 以下で、Subject の長さにほぼ比例する。閾値は 1 秒（DW-22）：公開する対応規模の最大の入力で、取消の後の再準備が 1 秒を超えたとき（S17 で測り直す） |
| SequenceProvider、部分読み出し、巨大な単一レコードへの範囲供給（設計書 §6.3、§8.2） | 選択したレコードの原バイトを、wasm メモリへまとめて渡す。1 つの入力は 2,145,000,000 バイトまでで、それを超える Subject は database にして検索する（DW-62）。扱える規模の上限は実測して公開する | 目標とするデータ規模が、実測したメモリ上限を超えるとき |
| 共有メモリの最大値の拡大 | wasm32 の上限まで上げた：65,535 ページ、4 GiB − 64 KiB（DW-28、TD-7） | 4 GiB を超える拡大（64 ビットの Wasm、Memory64）は、Safari の安定版が Memory64 を出し、かつ Rust に wasm64 でスレッドを使える経路（`wasm64-unknown-emscripten`、または wasm-bindgen の threads の memory64 対応）ができたときに見直す。それまでは、大きなデータを linear memory の外に置いて分けて読む（調査：`docs/evidence/wasm_memory_max_20261012/memory64_study.md`） |
| PreparedSubject（エンコード・翻訳のキャッシュ）（設計書 §5、§8.1） | 解析済みのレコードと warm な instance を保持する（§4.6 の R1） | DW-8：ブラウザでの実測で、前処理が warm 実行時間の 20% 以上を占めた program |
| 形式ごとに解決した検索オプションが違う場合の、形式ごとの別の検索 | `run_local` が明示的なエラーで止める（TD-4） | いずれかの program が `-num_descriptions` / `-num_alignments` を移植したとき（実施済み 2026-10-25：`docs/web/abi_v2.md` §7） |
| 構造化バッチ、結果アーカイブからの再整形（設計書 §10.1） | 実行の完了時に、その program が対応する形式と構造化レコードを同時に作り、保存する | 生成していない形式（例：別のカスタム列）を後から出す要求が確定したとき |
| 一時領域の staging から committed への移動（設計書 §7.1） | 移動しない。Data worker の登録簿で「確定」かどうかを区別する | 無し |
| 残存領域の回収（設計書 §7.2） | Web Locks の保持状態だけで判断する。時刻では判断しない。Web Locks が使えない環境では回収しない | 無し |
| レコード表の保存（設計書 §7.1 の `datasets/<revision>/index.blocks`） | Data worker のメモリに置く（S10）。S12 の実測：10 万レコード（34 MB）の索引は 3〜10 秒、表は 1 つの写しで約 51 MiB（V8 での見積り）。負担にならないと判断した | S17 で公開する対応規模が 10 万レコードを大きく超えるとき、または V-MOB の実機で負担が見えたとき |
| Memory の BlockStore の上限 | 1 つのタブで 512 MB（S09。`MEMORY_RESULTS_CAPACITY_BYTES`）。超えた実行は理由付きで失敗し、前の結果は残る | 実機（V-MOB）で 512 MB が合わないとき |
| 進捗率と残り時間（設計書 §3.1） | 検索では出さず、段階と経過時間だけを出す。道具の run では、入力を読んだ割合も出す（DW-61）。残り時間は出さない | 検索について、エンジンが測定できる進捗を持ったとき |
| 図と一覧の集約表示（設計書 §11.1） | 仮想化した一覧と Canvas での描画だけ | 描画件数の実測値が、保守者の決める閾値を超えたとき |
| 複数の計算プール、独立した直列 Wasm の並列実行（設計書 §9.1） | 作らない | 作らない（単一 query の高速化には効かないため） |
| 別 origin の GA4 計測文書 | 作らない。Google の標準のタグを使う（§5.10） | 作らない |

---

## 3. 全体アーキテクチャ

### 3.1 構成要素と責任

```text
Main thread ─ Vue UI（表示だけ）
            └ Application coordinator（Vue に依存しない TS）
                 Draft / Queue / Runs / 結果の索引 / ViewState / Candidates
                 │ postMessage                         │ postMessage
                 ▼                                     ▼
Data worker（作業中はずっと動く）          Engine worker（取消のときに終了し、作り直す）
  ├ SourceStore：File の参照、レコード表     ├ adapter wasm（threaded / serial の reactor）
  │   └ serial の adapter wasm で索引を作る  ├ WASI shim と ThreadHost ─► スレッド用 worker（再利用する）
  ├ BlockStore：OPFS | Memory               └ 結果とツール出力のチャンクを main thread へ送る
  ├ Run の登録簿（仮 / 確定）、GC              （main thread が Data worker へ渡す。buffer は移し、コピーしない）
  └ Web Lock（作業ごとの名前空間）
Service Worker：固定した release のファイルを Cache Storage から答えるだけ（5.9）
```

- worker どうしを直接つなぐ MessagePort はない。LOSAT Web はスレッドの間で MessagePort を移さない（`web/app/tests/unit/message-ports.test.ts` が守る）。検索結果のチャンクは Engine worker から main thread へ届き、main thread がそれを Data worker へ渡す。ツール（makeblastdb など）の出力のチャンクは、main thread のツール出力の受け口が `DataGateway.toolOutput` で Data worker へ渡す。どちらもチャンクの buffer を移し（transfer）、コピーしない。スレッド用 worker と memory の keeper が main thread へ知らせることは、共有 buffer の上で伝える（`web/packages/losat/src/infra/engine-worker/signals.ts`）。

- 検索の実行中でも次のジョブのためにファイルを開けるように、FASTA の索引は Data worker で作る。そのため、Data worker は serial の adapter instance を別に持つ。
- Engine worker は、作業状態の唯一のコピーを持たない（設計書 D01）。終了させても、失うのは warm な instance とそこに登録した Subject だけで、どちらも Data worker から作り直せる。

### 3.2 コード配置

```text
web/
  AGENTS.md                  # web/ 以下の規約
  adapter/                   # S05 で新設。Rust cdylib。ABI v2。wasm32-wasip1 と wasm32-wasip1-threads の reactor
    Cargo.toml               # losat = { path = "../../LOSAT", default-features = false }、features は parallel / wasm-threads を明示
  app/                       # Vite + Vue 3 + TypeScript（S01 で新設）
    public/_headers          # 応答ヘッダーの唯一の定義（COOP / COEP / CORP / CSP）
    build/headers.ts         # _headers を読み、Vite と試験に渡す
    src/
      domain/                # program、argv、出力形式、run の型（Vue 非依存、何にも依存しない）
      application/           # coordinator（キュー、状態機械、グループ）、draft（検索画面の下書き、S12）、
                             # attention（Wake Lock、離れる前の注意、復帰時の確認、S12）、Store（Vue 非依存）
      ports/                 # EngineGateway / DataGateway / Downloader / InputChecker / PagePort の interface
      infra/                 # fake/（FakeEngine、FakeScanner、describe.json）、data/（BlockStore の OPFS / Memory、DataService、セッション）、
                             # data-worker/、run-output/（Engine worker から Data worker への出力の経路）、browser/（ダウンロード、SHA-256、ページ）、
                             # engine-worker/（Engine worker、ThreadHost、Auto と作り直しの規則、S09）、reactor/（ABI v2 の結合、入力の検査、S09・S12）
                             # 後で sw/ を足す
    build/reactors.ts        # LOSAT_WEB_REACTORS の reactor をビルドに入れる（無ければ FakeEngine）、threaded の module の共有メモリの guard（S09）
      ui/                    # Vue コンポーネント
      composition.ts         # 実装を選んで組み立てる唯一の場所
    tests/  unit/ contract/ e2e/（harness/、support/）
  tools/                     # Node で wasm32-wasip1 の試験を動かす runner など
docs/web/                    # 設計書、要求トレース表、ABI v2 の契約
docs/product_decisions/PD-LOSAT-WEB-APP-BOUNDARY.md
docs/evidence/losat_web_<stage>/
```

使う Wasm のターゲットは、認証済みの command-WASI と同じ系統の `wasm32-wasip1` と `wasm32-wasip1-threads` だけにする。`wasm32-unknown-unknown` と wasm-bindgen は使わない。

### 3.3 依存の向き

`ui → application → ports ← infra` とし、`domain` は他のどこにも依存しない。`ui` は `application` を通して操作し、表示のために `domain` と `ports` の型と定数だけを import できる。`src/main.ts` と `src/composition.ts` だけが全層を import できる。`infra/engine-worker → web/adapter → LOSAT` の向きにする。これらは `web/app/eslint.config.js` の `no-restricted-imports` で検査し、`web/app/tests/unit/layers.test.ts` がその規則自体を試験する。

---

## 4. エンジン側の契約

### 4.1 方針

エンジンへの変更は、Web に必要な「核の入口」「出力の配布」「観測者」「警告の書き先」と、DW-6・S11・SX の移植に限る。検索の本体と、認証済みの formatter のバイト出力は変えない。変更はすべて、ルートの `AGENTS.md` の規約（NCBI 参照コメント、パリティのゲート、独立監査）と `.agents/skills/verify-ncbi-parity-and-speed/SKILL.md` に従う。これらの LOSAT 側の配管は、`PD-LOSAT-WEB-APP-BOUNDARY` が名前を挙げて許可している。

### 4.2 核の入口 `run_local`（TD-2）

`LOSAT/src/api/local_blast.rs`（今は再 export だけ）に、NCBI の局所検索（subject 集合を一度用意し、query バッチごとに `CLocalBlast` を実行して整形する、§4.9）に相当する入口を置く。

S02 で次の形に確定した（`LOSAT/src/api/local_blast.rs`）。

```rust
pub enum OutputSink<'a> {
    Stdout,                                  // CLI（-out なし）。バッファする
    File(&'a Path),                          // CLI（-out）。整形を始めるときに作る
    Writer(&'a mut (dyn Write + Send)),      // 呼び出し側の writer。ここではバッファしない
}
pub struct FormatOutput<'a> { pub outfmt: &'a str, pub sink: OutputSink<'a> }
pub type HspIndex = usize;                   // 最終の HSP 一覧の中での番号。全形式で共通の ID
pub trait FormatObserver {                   // 行・節の開始と終了。書くバイトは変えない
    fn hsp_begin(&mut self, format: usize, hsp: HspIndex);
    fn hsp_end(&mut self, format: usize, hsp: HspIndex);
}
pub struct ReportOutputs<'a> {               // すべて Send（整形はスレッドプールの中で走る）
    pub formats: Vec<FormatOutput<'a>>,                                // CLI は 1 つ
    pub diagnostics: &'a mut (dyn Write + Send),                      // CLI の stderr に当たる警告
    pub hits: Option<&'a mut HitsSink<'a>>,                           // 最終の HSP 一覧（dyn FnMut(Arc<Vec<PairwiseHit>>)、複製しない）
    pub observer: Option<&'a mut (dyn FormatObserver + Send)>,
}

// program ごとの入口（S02 で BLASTP、S03 で TBLASTN、S04 で BLASTN と TBLASTX。BLASTX は SX）
pub fn run_local(args: BlastpArgs, queries: &[fasta::Record], subjects: &[fasta::Record],
                 query_label: &str, subject_label: &str, outputs: &mut ReportOutputs<'_>) -> Result<()>;
pub fn run_local(args: TblastnArgs, queries: &[fasta::Record], subjects: &[fasta::Record],
                 outputs: &mut ReportOutputs<'_>) -> Result<()>;   // api::local_blast::run_local_tblastn
pub fn run_local(args: BlastnArgs, queries: &[fasta::Record], subjects: &[fasta::Record],
                 outputs: &mut ReportOutputs<'_>) -> Result<()>;   // api::local_blast::run_local_blastn
pub fn run_local(args: TblastxArgs, queries: &[fasta::Record], subjects: &[fasta::Record],
                 outputs: &mut ReportOutputs<'_>) -> Result<()>;   // api::local_blast::run_local_tblastx
```

BLASTN と TBLASTX は、S07・S08 で `PairwiseHit` を作るまで `hits` を呼ばない。観測者は outfmt 6/7 の行について知らせる。

BLASTP の `query_label` / `subject_label` は v1 のためにある（空なら `-query` / `-subject` の値を使う）。ほかの program の入口は、表示名を `-query` / `-subject` の値からだけ取り、ラベルの引数を持たない（BLASTN と TBLASTX の v1 はラベルを渡していなかった）。TBLASTN の CLI は、エラーのときに途中までの出力を残さないために、`OutputSink::Writer` でメモリに書き、成功したときだけ stdout / `-out` に書く（以前と同じ）。

program をまたいで振り分ける関数は、それを呼ぶアダプタを作る S05 で足す（使う側の無い振り分けを先に作らない）。

- CLI の `run` は「ファイルを読んで `run_local` を呼び、stdout / `-out` に書く」だけになる。v1 の `run_web_pair*` も `run_local` を呼ぶ。こうして program ごとの核の経路を 1 本にする。
- `run_local` はターゲットに依存しない。そのため `cargo test` で、CLI と同じ経路の出力を fixture で確かめられる。`wasm-threads` のときだけコンパイルされる TBLASTX の出力箇所（G3）は、ネイティブでは通らないので、threaded の V-ABI で確かめる。
- `-query` / `-subject` の値は表示名にだけ使う（outfmt 7 の `# Database:` 行などに出る）。CLI で比較するときも同じ名前を渡す。
- まとめ直しは出力を変えない変更である。完了条件は、変更の前に取った全 program の基準（凍結バイトを優先する）との一致、v1 の reactor の検査（`LOSAT/tests/check_wasi_reactor.js`、`check_wasi_api_limits.js`）、性能の非退行である（§6.2 の V-PERF）。共有の formatter（`LOSAT/src/report/`）を変えたときは、それを使うすべての program のゲートを実行する。
- BLASTX の入口と、BLASTX だけが使う formatter の経路は、SX まで変えない（DW-10）。BLASTX と共有する関数を変える必要があるときは、関数の本体と引数を変えずに、呼出し側か新しい関数で観測者を受ける。

### 4.3 1 回の検索から複数の出力（TD-4）

- 形式ごとに検索オプションを解決する。解決した検索オプションがすべての形式で同じなら、1 回の検索の結果を、形式ごとの formatter に順に渡す。違う形式があれば、`run_local` は明示的なエラーで止める（§2.3）。
- 形式ごとにしか効かない表示のオプションは、その formatter にだけ渡す。
- 警告は `diagnostics` に 1 回だけ書く。formatter の中で書かれている警告（BLASTX）は、SX で、形式の数だけ重ならないように整理する。
- 根拠：NCBI は 1 つの結果（`CSearchResultSet`）を、再検索せずに `CBlastFormat` で整形できる（`blast_formatter`）。複数の形式は、同じ結果に対する複数の `CBlastFormat` に当たる（§4.9）。
- ゲート：どの形式のバイトも、その形式だけを指定した CLI の実行のバイトと一致すること。

### 4.4 構造化結果：`PairwiseHit`

新しい結果の型は作らない。全 program が、並べ終えた最終の HSP 一覧から `PairwiseHit` を作り（BLASTN と TBLASTX は S07・S08 で作るようにする）、それを構造化結果にする。各 HSP の ID は、その実行の最終の HSP 一覧の中での番号（`HspIndex`）で、どの出力形式でも同じ HSP を指す（S02 で確定）。ABI の HSP レコードは、この番号と、そこから求めた `q_idx`・`rank` を持つ。アダプタが直列化する内容は、[`docs/web/abi_v2.md`](web/abi_v2.md) の「HSP record」にある。

**表に出す値は、outfmt 6 の該当行を分割して使う。** NCBI 形式の数値整形を TS で作り直さないためである。並べ替えには原値を使う。

### 4.5 formatter の観測者（TD-3）

formatter は、HSP の行（outfmt 6/7）や節（outfmt 0 のスコアの行とアラインメント。subject の見出しは含まない）を書き始めるときと書き終えるときに、その HSP の ID を観測者に知らせる。書くバイトは変えない。アダプタは、そのときの書き込み位置から、HSP ごとのバイト範囲を記録する。outfmt 0 に現れない HSP（例：BLASTX の既定で 251 番目以降の subject）は、範囲を持たない。詳細画面には、選んだ HSP の subject 見出しと節を outfmt 0 の原文のまま表示する（見出しの範囲を得る方法は S05 で決める。S02・S03 の観測者は見出しを節に含めない）。midline（`|` や `+`）やマスクの表示規則を TS で作り直すことはしない。

### 4.6 Subject の保持

- **R1（初期）**：アダプタのハンドル表に、登録した Subject を保持する（v1 の `FASTA_STORE` と同じ考え方を、全 program 共通にする）。コンパイル済みの `WebAssembly.Module` と warm な instance も保持する。instance を失ったら、Data worker が原バイトから登録し直す。
  WindowMasker の counts（`-window_masker_db`、DW-53）も instance ごとに多くて 1 つ保持する。BLASTN の run の間は持ち続け、違う counts を使う run・BLASTN 以外の run の前と、instance を捨てるときに放す（`file_release`）。
- **R2（DW-8 のとき）**：program ごとの前処理キャッシュ（エンコード済みの subject など）。NCBI では、subject 集合から `CLocalDbAdapter` を一度作り、query バッチごとに `CLocalBlast` を作り直す構成がこれに当たる（§4.9）。query に依存する構造（例：全 query から作る lookup）は再利用しない。
- **ゲート**：同じ Subject に対して query や条件を変えて連続で実行したとき、どの出力も、毎回新しく実行した CLI の出力と一致すること。

### 4.7 取消・進捗・serial への切り替え

- 取消：初期は Engine worker とスレッド用 worker を終了するだけ（§2.3）。
- 進捗：host から段階（準備・検索・整理）を観測し、経過時間と一緒に出す。道具の run では、入力を読んだ割合も出す（DW-61）。query ごとの途中経過は出さない（DW-5）。
- serial への切り替え：threaded を使えないとき、host は argv の `-num_threads` を 1 にして serial のモジュールで実行し、理由を RunRecord に書く。RunSnapshot には利用者が要求した値を残す（スレッド数は出力を変えない）。

### 4.8 ABI v2

契約は [`docs/web/abi_v2.md`](web/abi_v2.md) にある（S01 で下書き、S05 で確定）。`describe` は program ごとに対応する出力形式を返し、`run` はその形式だけを出す。アプリ側から見た型は `web/packages/losat/src/ports/engine.ts` で、HSP レコードの項目を変えるときは同じコミットで両方を変える。成果物は `losat-web-serial.wasm` と `losat-web-threads.wasm` の 2 つで、ビルドの条件は TD-6、共有メモリの最大値は TD-7 のとおりにする。

### 4.9 NCBI 側の拠り所（固定 commit `598d8ae6a72b923127ba2fbfaffd48e4c83bfbf4`、`/mnt/c/Users/genom/GitHub/ncbi-blast/`）

| 用途 | NCBI の箇所 |
|---|---|
| subject 集合を一度用意し、query バッチごとに検索して整形する | `c++/src/app/blast/blastx_app.cpp:197-297`（`CLocalDbAdapter` を一度作り、`PrintProlog`、バッチごとの `CLocalBlast(...).Run()` と `PrintOneResultSet`、最後に `PrintEpilog`） |
| 再検索せずに結果を整形する | `c++/src/app/blast/blast_formatter.cpp:429-465`、`c++/src/algo/blast/format/blast_format.cpp:1411` |
| hitlist の大きさと出力形式 | `c++/src/algo/blast/blastinput/blast_args.cpp:2894-2978` |
| 範囲の指定 | `c++/src/algo/blast/blastinput/blast_args.cpp:1946-1997`（`-query_loc`）、`:2373`（`-subject_loc`）。範囲は入力元が読むすべてのレコードに適用される（`c++/src/algo/blast/blastinput/blast_fasta_input.cpp:433-459`） |
| 中断コールバック（トリガーが立ったときだけ） | `c++/include/algo/blast/core/blast_def.h:335-354`、`c++/src/algo/blast/core/blast_engine.c:571` |
| Subject 一覧の集約列（採用した列だけ） | `c++/src/objtools/align_format/showdefline.cpp:89`、`:1215` |

実装するセッションは、これを起点に呼出し経路を読み、Rust の直上に引用を置く。ここに挙げた行は起点であり、それだけで移植の根拠になるという意味ではない。

---

## 5. アプリ側の設計

### 5.1 レイヤー

- `domain`：純粋な型と関数。座標（1 始まりで両端を含む、strand、単位）の変換はここ 1 か所に集める。
- `application`：coordinator と状態機械。副作用は `ports` を通してだけ起こす。
- `infra`：Worker、wasm、OPFS、Service Worker。
- `ui`：Vue。application の状態を表示し、操作を application に渡すだけ。UI・ヘルプ・エラーは英語（`REQ-02`）。

### 5.2 ドメインモデル（設計書 §5 を簡約したもの）

| オブジェクト | 内容 | 設計書からの変更 |
|---|---|---|
| SourceRef | File の参照、または貼り付けたテキスト | そのまま |
| DatasetRevision | source、レコード表（レコードごとの位置、ID、長さ、核酸かタンパク質かの推定）、選択・除外。領域は、その役割のレコードが 1 つのときだけ持つ（DW-9） | 不変。編集すると新しい revision になる |
| RunSnapshot | program、正規化した argv、入力の名前・バイト・SHA-256、要求スレッド数、グループ ID | argv を中心に据えた（S01 で実装） |
| RunRecord | 実際の経路（threaded / serial）、実スレッド数、切り替えの理由、エンジンの build、段階の時刻、エラー | そのまま（S01 で実装） |
| ResultSet | 形式ごとのテキストのブロック参照、HSP レコード、query ごとの状態（ヒット無し、上限到達の可能性） | そのまま |
| ViewState、Candidate | 設計書のとおり | そのまま |
| PreparedSubject | アプリのオブジェクトとしては持たない。Engine worker の中のハンドルだけ | R1 に合わせて縮小 |
| RunState | 状態は §5.5 のとおり | 途中経過を持たない（DW-5） |

Combined は、複数ファイルのレコードをつないだ 1 回の実行にする。Separate は、ファイルごとの RunSnapshot を同じグループ ID で積む。「グループを取消」は、実行中のものを取消し、同じグループで待機中のものを除く操作とする（原子性は求めない）。

### 5.3 検索条件の表現は CLI の argv ひとつ

- フォームは、`ProgramDescriptor`（program ごとに、表示する引数・節・ラベルを並べた表）と、`describe` の JSON から組み立てる。既定値・選択肢・help・対応する出力形式はエンジンから取る（DW-4）。
- 「Add to queue」を押したとき、`validate(argv)` が通った場合にだけ RunSnapshot を確定する。エラーは CLI と同じ文で出す（S01 で実装）。
- この argv を、実行、CLI コマンドの表示、NCBI との比較用コマンド、セッションで共通に使う。`-query`・`-subject`・`-out`・`-num_threads` はアプリが管理し、利用者はパラメーターとして入力できない（S01 で実装。Additional options の `-num_threads` は「-num_threads is set in the form: Threads」）。`-outfmt` はフォームに欄が無く、Additional options に CLI のとおりに書ける（DW-47、DW-51）：run は値によらず outfmt 0・6・7 を書き、ほかの形式（5、8〜16、20、BLASTN の 17）と、6 / 7 で番号の後に語がある値（列、`delim=`）はその出力を足す。値はエンジンが CLI のとおりに読み、CLI が拒む値は CLI の文で拒む。13・14 は CLI の `-out` が要らず、出力は master と side file の ZIP（DW-52）。
- 表示する CLI コマンドは、出力ごとに作り、必ず `-outfmt` を付ける。いくつかの program は CLI の既定の形式を受け付けないためである（S01 で実装）。outfmt 0・6・7 のコマンドは argv の `-outfmt` を除いて `-outfmt N` を付け、足した出力のコマンドは argv のまま（利用者の `-outfmt` が 1 回）にする（DW-47）。
- `-query` / `-subject` の名前の規則：利用者のファイルが 1 つで、レコードを除外していなければ、そのファイル名（D21）。それ以外（貼り付け、複数ファイルをつないだもの、レコードを除外したファイル）は、アプリが作るファイルで、その実行の接頭辞（出力と同じ `losat-run<N>-<program>[-<task>]-<UTC 時刻>`）と役割で名付ける：`<接頭辞>.query.fa` / `<接頭辞>.subject.fa`（line WQA の D22、DECISIONS 44）。接頭辞は実行の番号と時刻を含むので、別の実行のファイルと名前が重ならず、どのブラウザーでもそのまま保存される。つなぐとき、末尾に改行の無いファイルには改行を 1 つ補う。
- 利用者のファイルそのものではない入力（貼り付け、つないだもの、レコードを除外したもの）は、「この実行に使った入力 FASTA」（エンジンに渡したバイトそのもの）を、argv の名前のまま、Download All と Outputs から書き出せる（失敗した実行も）。CLI での再現には、このファイルを使う。何でできているか（どのファイルのどのレコードを除いたか）は、Run details の From と Outputs の行が言う。
- 領域は、その役割のレコードが 1 つのときだけ指定でき、`-query_loc` / `-subject_loc` として argv に入る（DW-9）。

### 5.4 入力と索引

- 元の File は読むだけで、コピーしない。Data worker は `File.slice` で必要な範囲だけを読む。
- 検索に渡すのは、選んだレコードの原バイトをそのまま並べたものである。検索の入力は、その program のエンジンの解析器が読む（session SF からは NCBI BLAST+ の `CBlastFastaInputSource` の移植。核酸の入力は kind 1、タンパク質の入力は kind 2 の flag）。
- 抽出のための索引は、アダプタの `scan` が作る（レコードの位置、行の配置、残基の内訳。TD-8）。行長が揃っていれば計算式で、揃っていなければ 64 Ki 残基ごとのチェックポイントで位置を引く。`scan` は解析器の種類を受け取り、その解析器の結果との一致を性質試験で確かめる。アプリは program と役割の kind で走査する（DW-38）。
- `register` の時点で、エンジンが解析したレコードの ID と長さを `scan` の表と照合し、食い違えば止める。索引の誤りが、抽出の誤りとして表に出ないようにするためである。
- 不正なレコードかどうかは、エンジン自身の入力変換で判定する（アダプタが、レコードごとのエラーを返す）。TS で検証規則を作り直さない。配列種別の警告（例：「タンパク質に見える」）だけはアプリの推定で出し、program は変更しない。

### 5.5 実行・キュー・状態機械

- 状態は `Queued → Preparing → Running → Finalizing → Completed | Cancelled | Failed`。実行は常に 1 つで、待ち行列は FIFO（S01 で実装）。
- 取消と確定の順序：実行は `Finalizing` に入るまで取消せる。`Finalizing` の後の取消は受け付けず、その実行は完了する（S01 で実装）。
- 段階のイベントは、実行中で取消されていない実行のものだけを受け付ける。S09 で Worker を作り直すようになったら、イベントに `runtimeGeneration` を付け、古い世代のものを捨てる。
- Auto のスレッド数（S09 で決めた。上限は 2026-10-18 に変えた）：入力（query と subject の FASTA）が 20,000 バイト未満なら serial、それ以上なら論理プロセッサの半分（1 MB 未満は最大 8、1 MB 以上は最大 32）。手動の指定はそのまま使う（`web/packages/losat/src/infra/engine-worker/policy.ts`）。結果の印は、V-BR がその program をその数のスレッドで走らせた時だけ Supported になるので、V-BR は program ごとに 1 から 32 の全部の数を走らせる（WA-RS-03、2026-11-04）。
- instance の作り直し（S09 で決めた）：検索の後の linear memory が 512 MiB 以上なら作り直す（S09 の時点の threaded の最大値 1 GiB の半分。最大値を上げた後も 512 MiB のままにする：linear memory は縮まないので、大きな検索の後のメモリをブラウザに返すための値である）。実行回数では作り直さない（G12 の対策。linear memory は最初の 1〜3 回の検索で水準に達し、増え続けなかった）。
- 設計書 §9.4 の Wake Lock の選択、終了前の注意、スリープやバックグラウンドからの復帰時の状態確認（S12、`REQ-22`）：Wake Lock は利用者が選び、Run が実行中か待っている間、ページが見えている間だけ持つ。Run が実行中か待っている間は離れる前に注意する。2026-11-04（WA-IN-06、`ncbi_ui_mapping.md` §4）からは、結果のある Run（Completed）がある間と、検索フォームに入力（貼った文か source）がある間も注意する：次の訪問で戻さず（REQ-20）server にも無いので、再読み込みで消えると戻せない。Run を消す操作が無いので、最初の Run が完了した後は tab の間ずっと注意する。候補（5.7）がある間も注意する。候補は完了した Run からしか作れないが、判断は候補そのものに尋ねる。Run があるまま 1 秒以上隠れたページが戻ると、隠れていた時間、Run ごとの前と今の状態、Data worker の応答を示す。タブを閉じても検索が続くとは言わない。

### 5.6 保存層と寿命

- `BlockStore` は、ブロック単位で追記して読むだけの契約にする。実装は OPFS（Data worker の同期アクセスハンドル）と、OPFS が使えない環境向けの Memory の 2 つ。両方に同じ契約試験をかける。
- 配置は `tmp/<session-token>/runs/<run-token>/…`。ファイル名に入力名を入れない。
- 作業ごとに `navigator.locks` のロックを持ち続ける。起動時には、ロックを誰も持っていない `tmp/*` だけを消す。停止中や旧版のタブもロックを持ち続けるので、誤って消されない。
- 容量不足（`QuotaExceededError`）が起きたら、その実行を理由付きで失敗にし、過去の結果は残す。使用量は、操作を妨げない表示で示す。
- 次回の起動時に自動で復元することはしない（設計書 T01、`REQ-20`）。
- S10 の判断（`docs/evidence/losat_web_w2/README.md`）：確定はファイルを動かさず、Data worker の登録簿が持つ。所有の印は作業ごとの Web Lock だけで、ロックを持てないタブは OPFS を使わず Memory にする（他のタブがそのデータを放置と見なさないため）。OPFS が開けないとき（放置されたデータでクォータが一杯のときなど）は、先に回収してからもう一度開く。

### 5.7 結果画面・抽出・候補

- 画面の流れ：Run → Query → Subject 一覧 → HSP →（ドットプロット / 詳細）。選択の中心は HSP の ID で、行番号やヘッダーは使わない。
- Subject 一覧の列は、outfmt 6 の値と、outfmt 0 の見出し部の値から始める。Total score や Query cover のように NCBI Web にしか無い集約列は、列定義表（設計書 §11.2）で採用が決まったものだけを、NCBI の `align_format` からエンジンへ移植する（S13 で判断し、必要ならセッションを挿入する）。TS で独自に計算しない。
- ドットプロットは Canvas で描く。軸の単位（nt / aa）と frame・向きを示す。未採用の全対全計算を裏で行うことはしない。
- 抽出の座標は `domain` の 1 か所（`web/app/src/domain/coordinates.ts`）で計算する。既定は元のレコードの向き。flank は左右を別々に指定でき、端で切り詰めたときは要求した範囲と実際の範囲を両方記録する。複数の HSP は、別々の配列にするか、間を含む 1 区間にするかを選べる。ギャップ付きアラインメントは HSP レコードの整列文字列（`query_aligned`・`subject_aligned`）をそのまま書き、原配列の抽出とは区別する。ファイルの見出しの形は設計書 §11.4。
- 原配列の文字は、検索に使ったエンジンの読み取りから読む（ABI 20、S14R）。レコードごとに読むが、改行に単独の CR と LF の両方を含む入力だけは、入力全体を先頭から一度読む。アプリは FASTA の第 2 の読み取りを持たない。`-db` の検索の subject は、エンジンの `blastdbcmd` に OID で尋ねる。見出しの後ろにはレコードの題名（入力の定義行か、`blastdbcmd` の答え）を付ける。ファイルは読んだ分から順に書く。持つのは、まとめて読むレコード（約 420 万文字まで）の、選んだ区間の文字だけである。それより長い配列は、レコードに 1 つだけなら読みながら書き、複数の配列に使うときは、その区間を持ってから書く。
- 候補（`application/candidates.ts`）は application 層の状態で、元の run・HSP への参照（入力レコードと outfmt 6 の値を含む）とメモと追加した時刻を持つ。完了した run の HSP だけ足せる。ブラウザが run の結果を消しても候補とメモは残り、配列はその run の入力かデータベースから書けるが、アラインメントは書けない。保存はしない（セッションの file は S15）。
- 画面（`docs/web/ncbi_ui_mapping.md`）：Descriptions の「select all」と行の印と「Download」（NCBI の「FASTA (complete sequence)」「FASTA (aligned sequences)」）、LOSAT の「Add to candidates」を Descriptions の帯、Alignments の subject の帯と各 Range、Dot Plot のポップアップに置く。主タブ「Candidates (n)」は候補の表（メモ、並べ替え、上下、結果へ戻る、削除）、「Download the selected candidates」（Sequence、Region、HSPs on the same sequence。「Download FASTA」と「Download gapped alignments (FASTA)」）、候補を出した run の一覧を持つ。
- 判断（Owner-delegated、常設指示 2026-09-29 / 2026-10-07、2026-12-21）：文字はエンジンの読み取りで読む（OLD の TypeScript の読み取りを持ち込まない）。HSP の同一性は run・query・round・rank。翻訳する側の区間は核酸の区間で、単位は配列の種類で決める。FASTA でない query（`-in_msa`、`-in_pssm`）の配列は書けない理由を示す。Subject を query として見つけた結果は、その query の文字を書く。候補は主タブに置く（複数の run の HSP を集めるため）。

### 5.8 出力・セッション・再現性

- 互換出力（outfmt 0/6/7 のうち、その program が対応するもの。argv の `-outfmt` がほかの形式か 6 / 7 の列指定ならその出力も、DW-47、DW-51）：保存したバイト（outfmt 9 と、13・14 の ZIP は binary）を、1 バイトも変えずに書き出す。範囲は実行の結果全体だけで、フィルターや選択を反映した互換出力は作らない（S01 で書き出しを実装）。
- CSV・JSON・レポート：HSP レコードから作り、ViewState のフィルターや選択を反映できる。アプリ独自の形式と明記し、NCBI と一致するというラベルは付けない。レポートは外部スクリプトも計測も含まない静的 HTML にし、入力はすべてエスケープする。
- 設定ファイル：検索条件（program、argv のうち入力名以外、スレッドの設定）だけを書き出し、読み込むとフォームに入る（`REQ-15`）。
- セッションファイル：manifest（schema の版、app / engine の版、RunSnapshot、レコード表、入力の SHA-256）と、テキスト・レコードのブロックを長さ付きで並べた単純なコンテナにし、`CompressionStream` で gzip する（依存ライブラリ無し）。読み込んでも検索は始めない。flank や全長の抽出には元の FASTA を選び直してもらい、SHA-256 が一致したときだけつなぎ直す（`REQ-23`）。候補とメモを含めるかは、S15 の前に保守者が決める。
- CLI コマンドと NCBI との比較用コマンドは、RunSnapshot の argv から、出力形式ごとに作る。TBLASTX や TBLASTN で既定以外の subject 遺伝暗号を使う場合は、承認済みの例外（`AGENTS.md`）であることを注記する。

### 5.9 オフラインと明示更新

形は DW-60。release は build 1 回分のサイトで、`/release.json`（`web/app/build/release.ts`）がその全ファイルの path・SHA-256・大きさと、応答ヘッダーの規則（`web/app/public/_headers`）を持つ。ID はこの両方から決まり、ヘッダーだけを変えた build も別の release になる。`index.html` は自分の release ID を `<meta name="losat-release">` に持つ。

- 固定：ブラウザが開く release は 1 つに固定され、変わるのは利用者が「Update」を押したときだけ。固定の ID は Cache Storage の `losat-pin` に置く。
- 最初の訪問：engine の読み込みが終わってから、ページが自分の release の全ファイル（2 つの wasm、Worker、文字、小さい Example、ライセンスを含む。約 20 MB）を取得し、SHA-256 を確かめて Cache Storage の `losat-release-<ID>` に置き、最後に固定する。保存するファイルには、その release の規則が決めるヘッダーを付ける（前の release から写すファイルにも）。利用者の配列や結果はここに入らない。
- Service Worker（`/sw.js`）：固定した release の `index.html` と、保存した release のファイルを Cache Storage から答えるだけ。`/release.json` と `/sw.js`、ほかの origin には手を出さない。保存した release が読めなければネットワークに任せる。`skipWaiting` は使わず、どの worker が動いても開く release は固定が決める。
- 更新：ページを開いたときと、最後に尋ねてから 1 時間以上たって表示されたときに `/release.json` を読む。engine の読み込みを待つのは最初の訪問だけで、release を保存したブラウザはすぐに読む。別の release なら System notices に知らせる。利用者が「Update」を押す → 新しいファイルだけを取得して確かめ、固定を切り替える → 開いている作業がなければ読み込み直す。入力・結果・候補とそのメモ・実行中の検索・実行中の self-test か、既定から変えた設定（Job Title を含む）があれば、失うものを言って「Reload」と「Later」を選んでもらう。取得が途中で終わる、サイトがその間に変わる、保存する場所が足りないときは、理由を言って今の release のままにする。
- 古い release：開いているタブが使っている間は消さない（Web Lock）。使うタブがなくなり、固定が外れて 10 分たった後、ページが次に `/release.json` を読む前に消す（10 分は、その release から開いている途中のページのため）。次の更新で保存する場所が足りないときは、10 分を待たずに消してからもう一度保存する。
- サイトを `release.json` のある古い build に戻したときも、別の release として同じ文（「A new version of LOSAT is available.」。ページは順序を知らない）で知らせ、利用者が選ぶまで変えない。

限界：

- ブラウザは、ディスクが足りないときなどにサイトの保存したデータを消すことがある。Safari は 7 日間使わなかったサイトのデータを消す（どちらもブラウザの仕様で、試験していない）。消えた後の最初の訪問はネットワークが要り、最新の release を開く。
- サイトのデータの保存を止めているブラウザや window では、今までどおりネットワークから最新の release を開き、ページの下に理由を出す。
- WebKit の private window（Playwright の WebKit で確かめた）では、LOSAT のタブを全部閉じて数秒たつと保存したファイルが消える。オフラインで使えるのはタブが開いている間だけになる。
- 最初の訪問で保存が終わる前は、ネットワークが要る。その間にサイトが別の build に変わると、開いているページの release は保存できず、「Update」で新しい release を保存する。
- accession の取得と、ダウンロードする Example の取得は、ネットワークが要る。各 mode の小さい Example、「Test this browser」、「Getting started」はサイトの一部なので要らない。
- 強制再読み込み（Ctrl+Shift+R など）は Service Worker を通らず、その 1 回だけサイトの最新の release を開く（Chromium で確かめた）。固定は変わらず、次に開くと保存した release に戻る。
- サイトを `release.json` の無い build（この形より前のもの）に戻しても、release を保存したブラウザには知らせが出ず、保存した release を開き続ける。保存した release に、更新を知らせられなくなる欠陥があるときも同じ。どちらも `web/deploy/README.md` の手順で、保存したものを消す `/sw.js` を公開して直す。公開している間に訪問しなかったブラウザには効かない。

### 5.10 GA4 と、研究データを送らない境界

- 決定（2026-12-21）：公開サイトの訪問数は、Google の標準のタグ（gtag.js）を既定の設定のまま読み込んで数える。読み込むのは、測定 ID（環境変数 `LOSAT_WEB_GA_MEASUREMENT_ID`）を渡したビルドだけで、そのページは最後の 1 文でそれを示す。測定 ID は `web/deploy/site.ts` にあり、`web/deploy/build.mjs` が、losat.app に公開する main のビルドにだけ渡す。ほかのビルド（試験、手元）は Google から何も読み込まず、何も示さない。送られるもの、cookie、止め方は [docs/web/analytics.md](web/analytics.md)。
- LOSAT がタグに渡すのは測定 ID だけ。タグはページの中で動き、ページの URL・タイトルと、押されたリンクを読む。そのため、これらに研究データを入れない。
- 採らなかった形：別 origin の計測文書を iframe で埋め込む形（もう 1 つのサイトの運用が要る）と、自分の Cloudflare Worker から GA4 の Measurement Protocol へ転送する形（Google の説明では、タグを補うためのもので、これだけでは一部の報告しか出ない）。
- CSP は `web/app/public/_headers` にあり、どのビルドでも同じ。タグの読み込み元と送り先の Google の host を含む。
- 研究データを送らないことの試験（V-PRIV）：固有の試験文字列を、配列・ヘッダー・ファイル名・メモ・不正な入力に入れる。正常・取消・失敗・書き出し・再読込・更新・GA4 の各経路で、Playwright がすべての要求を捕まえ、許可した origin とだけ通信していること、どの要求にも試験文字列が含まれないことを確かめる。

---

## 6. 検証戦略

### 6.1 3 段階の同一性

```text
NCBI BLAST+（oracle） ─[既存の認証]─► ネイティブ LOSAT の凍結バイト ─[新設のゲート]─► ブラウザの LOSAT Web
```

- ブラウザのゲートでは、NCBI の正解を新しく作らない。同じ argv と入力に対して、ブラウザの出力が期待値と一致することを確かめる。
- 期待値の出どころは、升目ごとに TD-5 のとおりに決め、`docs/web/verification_cells.tsv`（S02 で作る）に一覧する。認証済みの凍結バイトと一致した升目だけが、認証を引き継ぐ。
- この一覧は試験の記録で、画面には出さない。run の option が記録にあるかどうかの印（検証バッジ、「Supported」／「Not yet supported」）は 2026-12-21 に外した（DW-59）。NCBI との承認済みの差のうち、Run details の先頭の 1 文が言うのは、手元の subject の遺伝暗号（`-db_gencode`）のものである（`web/app/src/domain/ncbi-difference.ts`）。ほかの差は `docs/manual/src/differences.md` に書く。

### 6.2 試験の種類と実行場所

| ID | 内容 | 実行場所 |
|---|---|---|
| V-NAT | `run_local` の各形式 = 期待値。既存の CLI の回帰ゲートも含む | `cargo test` と既存の比較スクリプト |
| V-ABI | adapter の serial / threaded reactor × 升目 × スレッド 1/2/4 が期待値と一致する。Subject を保持した連続実行と、TBLASTX の `wasm-threads` 専用の出力箇所を通る場合を含む | Node（`LOSAT/tests/wasi_thread_host.js` と同じ方式、CI） |
| V-BR | 実アプリの EngineGateway を通した V-ABI の一部。取消 → 回復、instance の作り直しも含む | Playwright：Chromium・Firefox・WebKit（CI では一部、公開前は全部） |
| V-APP | domain と application の単体試験、層の規則の試験、BlockStore の契約試験、主な操作の E2E | Vitest と Playwright（CI） |
| V-PRIV | §5.10 の試験 | Playwright（CI） |
| V-OFF | オフラインでの起動、明示更新、新旧の資産が混ざらないこと | Playwright（CI） |
| V-MOB | iOS Safari と Android Chrome の実機 | 手動で記録する |
| V-PERF | 1 回の暖機と 3 回の計測（`AGENTS.md` の手順）。エンジンのまとめ直し（S02〜S04、SX）では、変更した program ごとに 1 つの fixture で、ネイティブと command-WASI の中央値が基準の中央値の +5% 以内であること（超えたら原因を調べて記録し、保守者に示す）。そのほかは cold / warm、serial / threaded、規模別に測る | ローカル。公開する上限値と DW-8 の判断の根拠 |

### 6.3 証拠の置き方

`docs/evidence/losat_web_<stage>/` に、ゲート記録の `README.md`、`evidence.sha256`、再現スクリプト、実行ごとに変更しない `run-<UTC>/` を置く。エンジン側の主張は、独立監査の観点（セッション README の「レビュー」）で確かめる。アプリ側は、段階ごとに E2E の記録と画面の記録を残す。回帰の基準は凍結バイトを優先し、無ければ、S02 の最初にこの worktree で全 program について 1 回だけ取った出力を使う（後の変更で基準が汚れないようにする）。そのために別の worktree を作らない。

---

## 7. 段階計画

セッションは、エンジン側とアプリ側のそれぞれの中で表の順に 1 つずつ実行し、2 本までを並行する（DW-7）。アプリ側の S10 は、S08 を入口の条件とする S09 より先に行う（S10 の本物の reactor への接続は S09 が行う）。指示書は `docs/losat_web_gui_sessions/` にある。この表の完了条件が正本である（§0.3 の 4）。

| セッション | 段階 | 内容 | 完了条件（証拠） |
|---|---|---|---|
| S01 | **W0** 契約と骨格 | PD、`web/AGENTS.md`、ルートの `AGENTS.md` への範囲の追記、要求トレース表、ABI v2 の下書き、`web/app` の骨格（層、FakeEngine、キューと状態機械、書き出し）、CI `web.yml`、`_headers`。TBLASTX の v1 で outfmt を黙って置き換える不具合の修正 | `npm run check` と `npm run e2e`（FakeEngine の一連の操作、`crossOriginIsolated`）が通る。TBLASTX の修正の単体試験が wasm32-wasip1 で通り、作り直した serial reactor で outfmt 0/7 が拒否される。ゲート記録と `evidence.sha256` がある。**完了（2026-09-29）** |
| S02 | **E1a** 核の入口：共通部と BLASTP | 最初に全 program の基準を取る。`run_local`、`ReportOutputs`（形式ごとの writer、`diagnostics`、`hits`、observer）、形式ごとのオプション解決と食い違いの検出（TD-4）を作り、BLASTP の CLI・v1 をそこに通す。`docs/web/verification_cells.tsv` を作る | 変更したコードを使う全 program の既存ゲートと Gate A の該当ハッシュが変わらない。v1 の serial / threaded reactor の検査が通る。V-NAT。V-PERF の非退行。独立監査。**完了（2026-09-29）** |
| S03 | **E1b** 核の入口：TBLASTN | 同じことを TBLASTN に行う | TLOSAN 計画の Stage G のゲートが変わらない。v1 の reactor の検査。V-NAT。V-PERF の非退行。独立監査。**完了（2026-09-29）** |
| S04 | **E1c** 核の入口：BLASTN と TBLASTX | 同じことを BLASTN と TBLASTX に行う（出力は 6/7 と 6 のまま）。TBLASTX の出力箇所を 1 つにまとめる | 既存のゲートと Gate A のハッシュが変わらない。v1 の reactor の検査。V-NAT。V-PERF の非退行。独立監査。**完了（2026-09-29）** |
| S05 | **E1d** アダプタと ABI v2 | `web/adapter` の crate、ABI v2 の確定、2 つの reactor、ビルドの同一性の検査（TD-6）、V-ABI の Node の仕組み、`scan` の性質試験（TD-8） | V-ABI（BLASTP・TBLASTN・BLASTN・TBLASTX の、その時点で対応する全形式 × スレッド 1/2/4）が期待値と一致。同一性の検査が通る。**完了（2026-09-29）** |
| S06 | **E2a-1** BLASTN outfmt 0：権威と fixture | NCBI の呼出し経路（`blast_format.cpp` → `align_format`）の記録。比較する fixture と NCBI の出力の固定 | 経路の対応表、固定した fixture と SHA-256。**完了（2026-09-29）** |
| S07 | **E2a-2** BLASTN outfmt 0：実装とゲート | S06 で見つかった BLASTN の panic の修正、座標の桁数の共有の関数（TD-9）、移植、`PairwiseHit` の作成、`run_local` と観測者への接続 | 固定した fixture（S06 の manifest の BLASTN・BLASTP・TBLASTN の 34 件、stderr を記録したものは stderr も）で NCBI とバイト一致。既存の 6/7 に退行なし。TD-9 で変わる BLASTP・TBLASTN の凍結出力は、すべて NCBI の出力と一致する。BLASTN の全升目（0/6/7 × スレッド 1/2/4）の V-ABI。独立監査。**完了（2026-09-29）** |
| S07+ | **E2c** BLASTN の得点のオプションと入力の読み方 | NCBI のオプションの検査（同じ拒否と文言）の移植。既定以外の得点で NCBI と違う原因の調査と修正。直せない組合せの明示的な拒否（TD-10）。S07 で見つかった、query の組成に依存する ungapped Karlin block と、FASTA の読み方・警告の時点の差 | S06 の `scoring_sweep.py` の全組合せが、NCBI と同じ拒否、outfmt 6 のバイト一致、明示的な拒否のどれかになる。直した組合せの fixture で NCBI とバイト一致。既存の BLASTN のゲートと S07 の fixture に退行なし。V-PERF の非退行。独立監査 |
| S07++ | **E2f** BLASTN の query の batch | NCBI の query の batch（`CBatchSizeMixer`、batch ごとの query の塊・lookup table・対角線の表）と query の分割（`CQuerySplitter`、塊ごとの予備の段階と HSP の合わせ方）の移植と、batch に依存する S07+ の拒否の置き換え（TD-14、DW-12） | 複数の query の sweep が NCBI とバイト一致。S07+ の検査、既存の BLASTN のゲート、S07 の fixture に退行なし。V-PERF の記録。BLASTN の V-ABI。独立監査 |
| S07+++ | **E2g** BLASTN の経路の棚卸しと一括の移植 | アプリが出す BLASTN のオプションの範囲で、NCBI の実行経路（`blastn_app` から検索・traceback・整形まで）に現れる関数の棚卸しと、未移植・差のある移植の一括の transpile（DW-12） | 棚卸しの表（関数ごとの NCBI のファイル・行、LOSAT の対応、状態）が経路を網羅し、未移植と差のある移植が残らない（残すものは明示的な拒否か承認済みの例外）。S07+ と S07++ の全検査、既存の BLASTN のゲート、fixture に退行なし。V-PERF の非退行。棚卸しの表を基準にした独立監査 |
| S08 | **E2b** TBLASTX outfmt 0/7 | 権威の記録、fixture の固定、移植、`PairwiseHit` の作成 | 固定した fixture で NCBI とバイト一致（承認済みの遺伝暗号の例外を除く）。既存の 6 に退行なし。TBLASTX の全升目の V-ABI。独立監査 |
| SD | **E2i** BLASTN の dc-megablast と blastn-short | NCBI の discontiguous megablast の経路（task の既定値、`-template_type`・`-template_length`、`s_DiscWordOptionsValidate`、discontiguous の template の lookup と走査、拡張）と blastn-short の task の既定値の棚卸しと一括の移植（DW-18） | 固定した fixture で NCBI とバイト一致（outfmt 0/6/7、スレッド 1/2/4、dc-megablast は template の種類・長さ・word size の全組、blastn-short は短い query と既定値の上書き）。NCBI が受け付ける両 task の組合せの sweep が、同じ拒否、バイト一致、明示的な拒否のどれか。BLASTN の既存のゲートと fixture に退行なし。V-PERF の非退行（megablast と blastn）。両 task の升目の V-ABI。独立監査 |
| S08+ | **E2e** BLASTP・TBLASTN・TBLASTX の既定以外のオプション | NCBI のオプションの検査（同じ拒否と文言）の移植。既定以外の値で NCBI と違う原因の調査と修正。直せない値の明示的な拒否（TD-13） | 各 program の sweep の全組合せが、NCBI と同じ拒否、outfmt 0/6/7 のバイト一致、明示的な拒否のどれかになる。直した組合せの fixture で NCBI とバイト一致。各 program の既存のゲートと S07・S08 の fixture に退行なし。V-PERF の非退行。変えた program の V-ABI。独立監査。**完了（2026-10-05、[E2e のゲート記録](evidence/losat_web_e2e/README.md)）** |
| S09 | **W1** ブラウザでの実行基盤 | Engine worker、WASI shim、ThreadHost、機能の確認、serial への切り替え、取消、instance の作り直し、R1。DW-8 のための前処理の割合の実測。S10 の port（`RecordScanner`、`EngineInput`、run の出力の経路）を本物の reactor と Engine worker につなぐ | V-BR（BLASTX を除く 4 program、3 ブラウザ、n=1/2/4）。取消の後の実行が成功する。メモリの推移と前処理の割合を記録する。S10 の契約試験（`record-scanner`・`engine-input`・`run-output`）が本物の reactor と Engine worker で通る。**完了（2026-10-03、[W1 のゲート記録](evidence/losat_web_w1/README.md)）** |
| S09+ | **R2**（条件付き） | DW-8 の条件を満たした program ごとに、前処理キャッシュを移植する。S09 の実測で TBLASTN が条件を満たした（subject だけの前処理が命令数の 40.9%。その 76% は codon ごとの `GeneticCode::get`）。進め方は DW-22（翻訳の表引きを先にし、20% 未満になればキャッシュは入れない）。2026-12-22 の測り直し（DW-22）で subject だけの前処理は 10 月の組で 1.4%（8 スレッド）、20% 未満だったので、キャッシュは入れずに閉じた | 連続実行の出力が CLI と一致。独立監査。README の表に行を足して実施する |
| S10 | **W2** データ層 | Data worker、SourceStore、索引、DatasetRevision、BlockStore（OPFS / Memory）、登録簿、Web Locks、回収、容量不足 | 両方の実装が契約試験を通る。強制終了の後の回収、2 つのタブの保護、容量不足の試験が通る。**完了（2026-09-30、[ゲート記録](evidence/losat_web_w2/README.md)）** |
| S11 | **E2d** `-query_loc` / `-subject_loc` | BLASTN・BLASTP・TBLASTN・TBLASTX への移植（BLASTX は SX） | 固定した fixture で NCBI とバイト一致。独立監査。**完了（2026-10-06、[E2d のゲート記録](evidence/losat_web_e2d/README.md)）** |
| S12 | **W3** 検索画面 | program のタブ、入力、レコード一覧と除外、領域の指定（DW-9）、`describe` から作るフォーム、キュー、スレッド、段階と経過時間、診断、モバイル、Wake Lock など | 研究作業と境界条件の E2E。**完了（2026-10-06、[W3 のゲート記録](evidence/losat_web_w3/README.md)）** |
| S13 | **W4** 結果画面 | Subject 一覧、HSP、詳細、ドットプロット、Run の詳細、検証バッジ（DW-59 で外した）、フィルター、列定義表 | 対応済みの全 program の E2E。HSP と行・節との対応の試験 |
| S13b | **W4b** 画面を NCBI BLAST Web に寄せる | NCBI の参照画面を固定し、対応表を作り、検索画面と結果画面を NCBI の配置・節の順・言葉に寄せる。ブランドは写さず、値はエンジンが書いたまま示す（DW-25。[指示書](losat_web_gui_sessions/session_s13b_w4b_ncbi_style_ui.md)） | NCBI の参照画面との対応表、検索画面と結果画面がそれに従う（画面レビュー）、E2E と HSP の対応の試験、計測が S13 から大きく悪くならない |
| S14 | **W5** 抽出と候補 | flank、ヒット区間、全長、複数 HSP、multi-FASTA、ギャップ付きアラインメント、候補（主タブ「Candidates」）、メモ。Descriptions の印と「Download」、Alignments・Dot Plot の「Add to candidates」。エンジンの文字の読み出し（ABI 20、S14R）と `-db` の subject の文字（`blastdbcmd`） | 領域指定、端、逆向き、翻訳の各場合で原配列と一致。実エンジンの検索（BLASTN・BLASTX、`-db`、PSI-BLAST の round）で、書いたファイルの文字が入力と一致 |
| S15 | **W6** 出力と再現性 | CSV / JSON、レポート、設定ファイル、セッション、CLI コマンド、NCBI との比較用コマンド、使った入力 FASTA の書き出し | セッションを再読込しても再計算しない。元配列が無いとできない操作を明示する。勝手につなぎ直さない |
| S16 | **W7** 配信の仕上げ | オフライン、明示更新、GA4 の方式の決定と実装、V-PRIV、例題 5 つ、最短のチュートリアル、任意のブラウザ自己試験、Cloudflare のプレビュー（デプロイは保守者） | V-OFF と V-PRIV が通る。プレビューで `crossOriginIsolated === true` |
| SF | **E2h** FASTA の読み方（`CFastaReader` の移植） | NCBI の読み込みの経路（`CBlastFastaInputSource`・`CBlastInputReader`・`CFastaReader`・`CStreamLineReader` と、読んだ ID と題を使う報告）の棚卸しと一括の移植で、TD-12 と、E2b・E2e で TBLASTX・TBLASTN・BLASTP に入れた同じ種類の拒否をなくす（BLASTX は SX）。アダプタの `scan` に NCBI の読み込み器の種類を足し、`register` をそれで読む（TD-8、DW-13） | 棚卸しの表が経路を網羅し、未移植と差のある移植が残らない（残すものは明示的な拒否か承認済みの例外）。入力の読み方の fixture（abi_v2 の `register` の拒否の一覧と E2c の §E・§G・§M・§N の各場合、outfmt 0/6/7、スレッド 1/2/4、stdout・stderr・終了コード）で NCBI とバイト一致。入力の sweep が、一致、同じ誤り、明示的な拒否のどれか。新しい `scan` の種類がエンジンの読み込み器と性質試験で一致。各 program の既存のゲート、Gate A、TLOSAN の Stage G、fixture、sweep、v1 の検査に退行なし。変えた program の V-ABI。V-PERF の非退行。独立監査 |
| S13+ | **E2j** subject ごとの集約の値と HSP の鎖 | NCBI の `align_format` の subject ごとの集約の値（Max score、Total score、Query cover、E value、Per. ident）と `-sorthits` / `-sorthsps` の経路の棚卸しと移植、ABI v2 への追加、BLASTN の HSP の鎖（[指示書](losat_web_gui_sessions/session_s13p_e2j_subject_aggregates.md)） | NCBI の `align_format` の集約の値と HSP の鎖が ABI v2 で NCBI と同じ（S13 の判断 1〜3）。エンジン側、SF の後。S13 の判断 1〜3 は保守者の確認待ち。集約の値は ABI v2 の版 21（stream 15、WPUB の COL1、2026-12-21）で渡している。BLASTN の HSP の鎖は未着手 |
| SX | **BLASTX の統合**（条件付き） | 入口の条件：LOSATX 計画の v0.2.0 の認証が `main` に入っていること。`main` を取り込み、BLASTX を `run_local` に通し（formatter の中の警告の整理、形式ごとの表示数の解決を含む）、ABI v2・V-ABI・V-BR に加え、`-query_loc` / `-subject_loc` を移植する（DW-11） | LOSATX 計画の比較ゲートが変わらない（移植した範囲指定を除く）。範囲指定の fixture で NCBI とバイト一致。BLASTX の全升目の V-ABI と V-BR。V-PERF の非退行。独立監査。条件が満たされた後の最初のセッションの区切りで実施し、S17 の前に必ず終える |
| S17 | **G** 公開判定 | 受入表、対応環境の表、実機の記録、実測した上限値の公開、既知の例外の一覧、独立レビュー。最終の commit で 5 program の認証のゲートを再実行する | 要求トレース表の initial がすべて満たされている（設計書 §2.2「初期必須を省いたものを正式公開しない」） |

1 つのセッションで段階を終えられない場合は、同じ段階の続きを次のセッションとし（例：S07b）、README の表に行を足す。

---

## 8. リスク

| リスク | 影響 | 対策 |
|---|---|---|
| 核の入口へのまとめ直しで、認証済みの出力が変わる | 既存の認証 | 出力を変えない変更だけを S02〜S04 で行い、最初に取った基準と Gate A のハッシュ、v1 の reactor の検査、性能の非退行を完了条件にする |
| 共有の formatter の変更が、BLASTX の進行中の作業とぶつかる | 衝突、LOSATX の認証の前提が崩れる | BLASTX が使う関数の本体と引数は SX まで変えない（§4.2）。`main` の取り込みのたびに、該当するゲートを再実行する |
| BLASTN の outfmt 0 の移植が大きい（NCBI の `align_format`） | 公開の時期 | 権威と fixture の固定（S06）と移植（S07）を分ける |
| BLASTX の認証が HOLD のまま | 5 program での公開 | LOSATX 計画で完了させる。SX と S17 の前提にする |
| GA4 のタグがページの中で動き、ページの URL・タイトルと、押されたリンクを読む | 研究データが Google へ渡る | これらに研究データを入れない（§5.10）。タグの出す要求に試験文字列が無いことを確かめる |
| Chromium での共有メモリの境界の問題（Node には `LOSAT/tests/wasi_shared_memory.js` という回避策がある） | threaded の経路 | S09 で判定した：Chromium 149 で起きる（60 回に 1〜2 回）。Node と同じ guard をビルドの時に threaded の module にかける（`build/reactors.ts`） |
| 304（条件付きの要求への応答）に COOP / COEP / CORP が付かない | WebKit が、作り直す Engine worker の読み込みを拒否する（取消の後の検索が失敗する） | 開発とプレビューのサーバーは、すべての応答に付ける（S12）。本番の Cloudflare は S16 で確かめる |
| reactor を繰り返し呼ぶとメモリが増える | 長時間の作業 | instance を作り直す方針。メモリの推移を RunRecord に記録する |
| メモリの上限（wasm32 の 4 GiB、端末、モバイル） | 扱える規模 | host は宣言された最大値（65,535 ページ）から段階的に下げて共有メモリを確保する（TD-7）。確保できた最大値を記録し、実測して上限を公開する。上限を超えたら理由を示して失敗にする。iOS と Android の実機で確保できる大きさは未確認（`docs/evidence/wasm_memory_max_20261012/README.md`）。4 GiB を超える拡大は §2.3 |
| WebKit での OPFS の同期ハンドルと SAB の対応の差 | 機能の経路 | 機能を実際に確かめて経路を選ぶ。Memory / serial に切り替える |
| アダプタのビルドが認証済みの command-WASI とずれる | 性能と来歴 | TD-6 の同一性の検査 |
| `scan` とエンジンの解析器の食い違い | 抽出 | TD-8 の性質試験と、`register` の時点での照合 |
| 設計書の未決事項による範囲の膨張 | 期間 | 要求トレース表で initial とされた項目だけを実装する |

---

## 9. ワークフロー

### 9.1 ブランチと作業場所

規則はセッション README の規則 1〜2 にある（ブランチ・worktree・上流・`main` の取り込み方）。Rust のビルドの出力先は README の規則 4 にある。

### 9.2 セッション

共通の規則とレビューの観点はセッション README にある。毎セッションでコミットとプッシュを行い、次のセッションの指示書を、実測や結果に合わせて更新してから終える（§7 の完了条件は緩めない）。

### 9.3 レビューと判断

- 計画の改訂：大きな改訂の後に、計画レビューの観点で確認する。これまでのレビューの結果と対応は、[W0 のゲート記録](evidence/losat_web_w0/README.md)の「計画レビュー」の節にある。
- エンジン側（S02〜S08、S11、R2、SX）：独立監査。
- 画面（S12〜S16）：画面レビュー。
- 保守者が決めるもの：公開、デプロイ、GA4 の設定、§10 の項目。

---

## 10. 未決事項

設計書 §18 から持ち越すもの：表示フィルターと列の定義表、元の核酸文字列を並べて表示する時期、SVG / PNG、トラック、all-vs-all、ダークモード、NCBI との比較用コマンドのシェル形式、外部リンク、オフラインの範囲、モバイルの規模、旧版の提供、担当と期日。

この計画で新しく生じたもの：

| 項目 | 決める時点 |
|---|---|
| program の表示名（BLASTN 系か、LOSATN 系か、併記か） | 決定（2026-10-06、DW-21：BLASTN 系。2026-11-02、DW-32：呼び方は mode） |
| GA4 の方式 | 決定（2026-12-21：Google の標準のタグ。§5.10） |
| §2.3 の閾値（取消の後の再準備、描画件数） | 取消の後の再準備は決定（DW-22：1 秒、S17 で対応規模の最大の入力で測り直す）。描画件数は S13 の実測の後 |
| instance を作り直す条件 | 決定（S09：検索の後の linear memory が 512 MiB 以上。§5.5） |
| セッションファイルに候補とメモを含めるか | S15 の前 |
| Cloudflare に残す旧版の数、ドメイン名 | S16 の前 |
| engine の 1 ファイルの大きさ（Cloudflare Workers Static Assets の 1 ファイル 25 MiB の上限） | 決定（DW-58：gzip のファイルで配信する。threads 9,660,237 B で上限まで 2.7 倍の余地。上限を超える PR は web.yml の `browser-engine` で落ちる） |
| BLASTX の範囲の拡大（DW-11）を LOSATX 計画の範囲の記録に書くこと | SX の前（保守者） |
| v1 ABI の廃止 | gbdraw が v2 へ移る時点（TD-1） |
| BLASTN の FASTA の読み方を NCBI の `CFastaReader` に合わせる（TD-12 の拒否をなくす。アダプタの索引の走査の解析器の種類を足す）。NCBI の後の query batch の大きさの再現は S07++（TD-14）に移した | S17 の前の専用のセッション SF（2026-10-02 に保守者が決定、DW-13）。[指示書](losat_web_gui_sessions/session_sf_e2h_blastn_fasta_reader.md)は 2026-10-06 に作った（範囲は BLASTN・TBLASTX・TBLASTN・BLASTP の全入力。BLASTX は SX。DW-23） |
| `-num_threads` の NCBI の警告（CPU の数を超えると「Number of threads was reduced to N …」、`-subject` があると「'num_threads' is currently ignored when 'subject' is specified.」、`blast_args.cpp:3203-3236`）。LOSAT はどの program も `-subject` でスレッドを使い、警告を出さない（出力は同じ、stderr だけが違う。以前から。S07+ の第 4 回の監査、`docs/evidence/losat_web_e2c/AUTHORITY.md` §I）。承認済みの例外にするか、警告を出すか | S17 の前（保守者と相談） |
| 公開する版の名前 | S17 |
