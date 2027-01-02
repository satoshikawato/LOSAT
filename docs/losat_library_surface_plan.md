# LOSAT ライブラリ化計画（公開面の設計メモ）

> ユーザー向けの利用手順は [ユーザーマニュアル（Using LOSAT as a library）](manual/src/library.md) を参照してください。
>
> **現行ステータス（`v0.2.0`）：** §14・§15 の公開準備（crate 名 `losat` への改名、内部モジュールの `pub(crate)` 化、公開面検査、npm パッケージ `losat`）は `dev` に統合済みであり、`losat` `v0.2.0` は `crates.io` 公開ワークフロー（[`.github/workflows/publish-crate.yml`](../.github/workflows/publish-crate.yml)、[`RELEASE.md`](../RELEASE.md) §Publish、[`docs/release/v0.2.0.md`](release/v0.2.0.md)）向けにパッケージ化済みです（§0・§1 の初期調査メモおよび当初の crates.io 非公開方針を更新）。現在の `losat::api` 公開面の権威（authoritative surface）は [`LOSAT/tests/public_api.txt`](../LOSAT/tests/public_api.txt) です。

状態：**LIB-1 は `dev` に入った（#845）。段階 1（公開面を固める）は `dev` に入った（#846）。段階 2（結果と実行制御）と段階 3（`pylosat`）は `dev` に入った（#851）。§13（全機能をライブラリに）も `dev` に入り（#852、#859、#860、#861）、§14（公開の準備。保守者の決定、2026-11-05、2026-11-06）を経て v0.2.0 を公開した（2026-12-22）。** 設計メモは LIB-0（2026-10-31、保守者「OK」）。v0.2.0 自体は crates.io に出さない（release の決定 5、2026-10-25；その後 `v0.2.0` から `crates.io` 公開対象に変更（保守者の決定、2026-11-20、[`OWNER_DECISIONS.md`](decisions/OWNER_DECISIONS.md)）、上掲ステータス注記参照）。LIB-1 で決めたことは §9、順番の変更と段階 1 で決めたことは §10、段階 2 は §11、段階 3 は §12、全機能の段は §13、公開の準備は §14。最初の公開（v0.2.0）の後に足す 8 項目（保守者の決定、2026-12-24 の 2 回）は §18。2026-12-25 の開発方針（保守者の決定）による検索セッションは §19。

| 項目 | 内容 |
|---|---|
| 目的 | LOSAT を Rust crate（crates.io）、npm、PyPI から使えるようにするときの**公開面**（public API surface）を先に決める |
| 対象 | `LOSAT/`（エンジン crate）の公開面、`web/adapter/` との分担、配布の 3 チャネルの形と順番 |
| 対象外 | wasm-bindgen、ネイティブ C ABI（§8）（2026-12-25 注: C ABI はセッションの後に設計する、§19.5） |
| 基点 | `origin/dev` `4b2588e01` で確認し、`61fe55d2d` で関係するファイルに差分が無いことを確かめた（2026-10-31） |
| 規則 | ルートの [`AGENTS.md`](../AGENTS.md)（エンジンの変更は NCBI の権威と parity gate）、[`web/AGENTS.md`](../web/AGENTS.md)、[`PD-LOSAT-WEB-APP-BOUNDARY`](product_decisions/PD-LOSAT-WEB-APP-BOUNDARY.md)、[`PD-PURE-RUST-RUNTIME-AUTHORITY`](product_decisions/PD-PURE-RUST-RUNTIME-AUTHORITY.md) |
| 記録 | `losat-baselines/library-20261031/`（DECISIONS、STATE、次のセッションの指示） |

---

## 0. 結論

1. 三つのチャネルの前提は同じで、**公開面を `losat::api` の 1 モジュールに絞る**ことである（`cli` も隠す、§10.2）。今の lib は内部モジュールが全部 `pub` で（§1.2）、このまま publish すると docs.rs が内部実装の目録になり、互換の約束ができない。
2. 順番は **公開の前に Python で API を確かめ、全機能をライブラリに入れる**：公開面を固める → 結果と実行制御 → `pylosat` で検証 → 全機能 → 公開（§10.1。2026-11-05 に変更。初版の順番は crates.io → npm → PyPI）。
   - crates.io は、Cargo.toml のメタデータが既に揃っていて、`cargo package --list` が通る（§1.1）。公開面を絞る LIB-1 の後なら、残りは名前とメタデータだけである。
   - npm は **wasm-bindgen を使わず**、既にある 2 つの WASI リアクタと ABI v2 のホスト側 TypeScript をそのまま包む（§4.2）。他のチャネルと独立に進められる。
   - PyPI は **pyo3 の binding `pylosat`**（§4.3、§9.1、§10.1）。
3. 公開面の形は LOSAT Web の ABI v2（[`docs/web/abi_v2.md`](web/abi_v2.md)）を Rust の型にしたものにする（§3）。検索条件は CLI と同じ argv 1 本、入力はメモリ上の FASTA、出力は outfmt ごとのバイト列 + HSP レコード + 診断。ABI v2 がこの形で 4 program を既に動かしているので、設計の新しさはない。
4. エンジンの動作は変えない。blastn / blastp / tblastn / tblastx の façade（§3）は既存の入口（各 program の `run_local`、`ReportOutputs`、`FormatObserver`）を包むだけである。blastx には `run_local` が無く（§1.2）、ABI v2 も blastx を断っているので、blastx は LIB-1b で入口を足す（§5、§7 Q6）。（2026-11-05 注: dev では `fcbde1359`（2026-11-02）から blastx にも `run_local` があり、ABI v2 も blastx を動かす。LIB-1b は要らなくなった。§9）CLI の出力バイトは既存の gate で不変を確かめる（§6）。

## 1. 現状（dev `4b2588e01` で確認）

### 1.1 crate

- `LOSAT/Cargo.toml`: package 名 `LOSAT`、version `0.2.0`、`rust-version = "1.92"`、`[lib] crate-type = ["rlib"]`（2026-12-29 まで `cdylib` も）、`[[bin]] name = "losat"`、`readme = "../README.md"`、license / keywords / categories / exclude あり。feature は `parallel`（既定）、`wasm-threads`、`xstats`、`diagnostics`、`blastx-worker-probe`、`tblastx-wasm-scalar`。
- `cd LOSAT && cargo package --list --allow-dirty --no-verify` は通る（497 ファイル、`README.md` と `build.rs` を含む）。`exclude` の `"/matrix"` は、そのディレクトリがもう無いので死んでいる。非 test の `include_str!` に package の外を読むものは無い。
- `build.rs` は `wasm32-wasip1` / `wasm32-wasip1-threads` 以外では何もしない（cfg の宣言だけ）ので、docs.rs（Linux、既定 feature）でそのまま build できる。
- README §Installation（114 行目）は「crates.io、Homebrew、PyPI、Docker Hub、npm には出していない。Bioconda だけ」と明記している。この計画の各段が終わるごとに、この文を直す。
- 名前 `losat` は crates.io、PyPI、npm のどれも未取得である（2026-10-31 確認、HTTP 404）。

### 1.2 公開面

- `LOSAT/src/lib.rs` は `#![allow(warnings, clippy::all)]` で、19 のモジュール（`algorithm`、`core`、`seqdb`、`writedb`、`blastdbcmd`、`cli` など。`web_api` は wasm32 のみ）を全部 `pub mod` にしている。非公開のモジュールは無い。`pub` 項目 約 2,600、`pub(crate)` を含む行 約 1,600（`src/` 約 49 万行）。
- `api` モジュールは `mod.rs`（12 行）と `local_blast.rs`（353 行）だけで、中身は出力の束ね方（`OutputSink`、`FormatOutput`、`ReportOutputs`（`formats`、`diagnostics`、`hits`、`observer`）、`FormatObserver`、`HspIndex`）。
- 検索の入口は program ごとの `run_local(args, query_records, subject_records, outputs)` で、blastn（`blast_engine/run.rs`）、blastp（`blast_engine.rs`。query / subject のラベルが 2 つ余分）、tblastn（`tblastn_app.rs`。`-db` を断る: Web のホストにはファイルが無い）、tblastx（`blast_engine/run_impl.rs`）の 4 つにある。**blastx には無い**: 入口は `native::run`（CLI）と ABI v1 用の `web::run_pair`（`pub(crate)`）だけで、ABI v2 も blastx を断っている（`abi_v2.md` の冒頭、adapter `run.rs`）。（2026-11-05 注: これは `4b2588e01` の時点の記録。dev では `fcbde1359`（2026-11-02）から blastx にも `run_local` がある（`algorithm/blastx/local.rs`）。§9）
- `args` は clap 派生の `BlastnArgs` 等。`records` は **LOSAT 自前の** `blastinput::fasta_reader::FastaRecord`（`local_id`、`title: Vec<u8>`、`sequence`、`warnings`、`source`）で、reader は `FastaInputSource::from_bytes(bytes, ReaderConfig::query / subject(...))`。CLI と adapter（`store.rs`）が同じ reader を使う。rust-bio（`bio`）は 2026-11-05 に依存から外した（計画の DW-48）。
- 結果は返り値ではなく、`ReportOutputs` の writer（outfmt ごと）と `FormatObserver`（HSP の位置）と `hits` callback（`PairwiseHit`）に流れる。1 回の `run_local` の outfmt は同じ検索条件でなければならず（blastp は違うと断る）、adapter は hit list の大きさが違う outfmt を `search_groups`（`run.rs`）で別の検索に分けている。
- `cli` モジュール: `Cli` / `Commands`（blastx、blastn、blastp、tblastx、tblastn、psiblast、makedb の 7 つ。`blastdbcmd` は `Commands` の外で `main.rs` が扱う）、`try_parse_from`、`ncbi_version_request`、`exit_on_native_error`（`main.rs` 以外で `process::exit` を呼ぶ唯一の場所）、`report_standard_output`、`ReportStream`、`NativeError`、`inaccessible`、`command_line_bytes`。

### 1.3 利用者

| 利用者 | 入口 | 備考 |
|---|---|---|
| CLI `losat` | `LOSAT/src/main.rs`（323 行） | `cli::try_parse_from` → 各 program |
| LOSAT Web（`web/app`） | ABI v2（`web/adapter`、export 13 個、`losat_web2_*`） | WASI preview1 リアクタ 2 本（`wasm32-wasip1`、`wasm32-wasip1-threads`）。認定ビルドと同一性を検査（plan TD-6、`check_build_identity.py`） |
| gbdraw Web | ABI v1（`LOSAT/src/web_api.rs`、`losat_web_run_pair` など export 13 個） | 凍結（fail-fast の修正だけ、plan TD-1） |
| gbdraw ネイティブ | subprocess（解決順: 明示の path、conda、managed、PATH の `losat`、NCBI BLAST+。`--losat_bin` あり） | `gbdraw/comparisons/losat_runtime.py`。生の出力をキャッシュする |

### 1.4 ライブラリとして邪魔になる振る舞い

| 振る舞い | 場所 | 扱い（§3.4） |
|---|---|---|
| 進捗バー（indicatif 0.18、必須 dependency）を stderr に描く | blastn `run.rs` の 1 か所だけ（`subjects_parallel` = 並列 かつ subject 2 本以上 のとき無条件に `ProgressBar::new`）。tblastx は `ProgressBar::hidden()` | indicatif は stderr が端末でなければ描かない（`draw_target.rs` の `term()`、確認済み）。それでもライブラリの既定では作らない: 端末を持つ呼び出し側（例: Python の REPL）でも描かないため |
| stderr への診断 | `[TIMING]`（`LOSAT_TIMING`）、`print_summary`（`LOSAT_DIAGNOSTICS`）、`[losat-thread-pool]` / `[losat-thread-activity]`（`LOSAT_WASI_THREADS_DEBUG`）、tblastx の統計（`LOSAT_X_STATS`）、`BLEMIR_DEBUG`、`LOSAT_DEBUG_BLASTN`、`-verbose` | 全部 switch で gate されていて既定の経路では出ない（標本 15 か所。網羅は §6 の stderr 検査で）。`ignored_notices` の出力は `main.rs` だけ。そのまま |
| `process::exit` | `cli::exit_on_native_error` | `main.rs` 専用。façade は呼ばない（Web adapter も呼んでいない） |
| rayon の pool | `utils/threading.rs` `with_search_pool` | 検索ごとに local pool を作る（`build_global` は無い）。`-num_threads` 2 以上のときは rayon の worker の中からの呼び出しを断る（`current_thread_index().is_none()`）。1 のときは worker の中でも動く。API の文書に書く |
| 大域の状態 | `OnceLock` / `LazyLock` / `Mutex` / atomic（127 ファイル。`lazy_static` は無い）。`utils/xtiming.rs` の `START` と `SEARCH_SPANS` は process 全体で共有。`web_api.rs` の FASTA store は wasm32 のみ | 既定 build（`diagnostics` feature なし）で 2 検索を同時に走らせて出力が変わらないことを LIB-1 で検証し、文書に書く（§6）。診断を有効にした build では計時が混ざりうる |
| 環境変数 | `LOSAT_X_*`（性能 switch と診断） | 読む。診断系は `diagnostics` feature の build だけが読む（`utils/xdiag.rs`）。ライブラリの利用者には「診断用、既定で off」と文書に書く |

## 2. 方針

- **P1 検索条件は argv 1 本。** CLI と同じ NCBI の引数の読み手で読み（2026-11-23、線 RG の K4i-2b から。それまでは clap）、読んだ引数を各 program の option の型が自分で読む（`from_args`、`cli::try_parse_from`。2026-11-24、線 RG の K4i-3c から。それまでは clap が型にしていた）。NCBI のオプション互換の実装を 1 か所に保つ。ABI v2 §7 と同じ。
- **P2 入力はメモリ上の FASTA か、`-db` の path。** メモリ入力は LOSAT 自前の `FastaRecord` を公開して受け、CLI / adapter と同じ reader（`FastaInputSource` と `ReaderConfig`）で読む。`-db` はファイルシステムのあるホストだけ（ネイティブ）。
- **P3 出力は、要求した outfmt ごとのバイト列 + HSP レコード + 診断。** HSP レコードの項目は ABI v2 §8 と同じ。バイト列は CLI の出力と一致する（§6）。
- **P4 公開面は `api` だけ（§10.2）。** 他のモジュールは `#[doc(hidden)]` を付け、semver の保証外と README に書く。`pub(crate)` 化は別の線（dead-code 警告が今は `allow(warnings)` で隠れていて、一斉に出る）。（2026-11-07 注: 保守者の決定で、段 P-V1〜P-V5 として段ごとに `pub(crate)` にする。§14）
- **P5 ライブラリは stdout / stderr に触れず、`process::exit` しない。** 出力は呼び出し側の writer だけに書く。
- **P6 新しい BLAST の動作を入れない。** 4 program の façade は既存の入口を包むだけ。blastx の入口（LIB-1b）は `native::run` を `run_local` の形に分けるもので、動作は変えない。`AGENTS.md` の規則（NCBI の権威、参照コメント、parity gate）はそのまま適用する。参照は NCBI の API 層（`c++/src/algo/blast/api/`、`local_blast`、`blast_results`）で、`api/mod.rs` の既存の参照と同じ。
- **P7 版。** crate の version は CLI の version と同じ。0.x の間は `api` の破壊的変更で minor を上げる。ABI v2 §10 と同じ考え方。

## 3. 公開面（案）

最終の signature は LIB-1 の PR の review で決める。ここでは形と境界を決める。実装した形は §9.2 と §10.2。

### 3.1 `losat::api`

```rust
pub mod api {
    /// 既存の reader をそのまま公開する（CLI と adapter が使うもの）。
    pub use crate::blastinput::fasta_reader::{FastaRecord, FastaInputSource, ReaderConfig};
    pub enum Role { Query, Subject }
    /// adapter の register と同じ ReaderConfig::query / subject で bytes を読む。
    pub fn read_fasta(program: Program, role: Role, bytes: &[u8]) -> Result<Vec<FastaRecord>, Error>;

    /// API で使える program。blastx は LIB-1b から（§5）。psiblast と makedb は CLI のみ（§8）。
    pub enum Program { Blastn, Blastp, Tblastn, Tblastx, Blastx }
    /// program の option と outfmt の一覧（adapter の describe.rs を移す。choices は NCBI の引数の表、既定値は NCBI の XML の `<default>`、2026-11-23。2026-11-24 の線 RG K4i-3a から、option の一覧・順（`-help` の usage 行の順）・種類・takes_value・help（NCBI の option の説明文を LOSAT の言葉で）も NCBI の引数の表から。clap は読まない）。
    pub fn describe(program: Program) -> Description;

    /// argv を CLI と同じ読み手で検証した結果。失敗は `Error::Argv`、文言は CLI が標準エラーに書くものそのまま（2026-11-23。NCBI の短い usage、`=` 72 個の行、空行、NCBI の 2 つの post。LOSAT が走らせない NCBI の option の断りは `Error: ` を除いた文）。
    pub fn validate(program: Program, argv: &[&str]) -> Result<Search, Error>;
    pub struct Search { /* 検証済みの Commands。-out / -outfmt / -query / -subject は §3.3 */ }

    pub enum Subject<'a> { Records(&'a [FastaRecord]), Db(&'a std::path::Path) }
    pub struct Inputs<'a> { pub query: &'a [FastaRecord], pub subject: Subject<'a> }

    /// 低水準: 1 つの検索条件で、既存の ReportOutputs に書く（writer を呼び出し側が持つ。ストリーム）。
    pub fn run(search: Search, inputs: Inputs<'_>, outputs: &mut ReportOutputs<'_>) -> Result<(), Error>;
    /// 高水準: 要求した outfmt のバイト列と HSP レコードと診断を集めて返す。
    /// hit list の大きさが違う outfmt は、adapter の search_groups と同じく別の検索に分ける。
    pub fn run_collect(search: Search, inputs: Inputs<'_>, formats: &[&str]) -> Result<Outcome, Error>;
    pub struct Outcome { pub formats: Vec<(String, Vec<u8>)>, pub hsps: Vec<HspRecord>, pub diagnostics: Vec<u8> }

    /// ABI v2 §8 の項目をそのまま。
    pub struct HspRecord {
        pub index: usize, pub q_idx: usize, pub s_idx: usize, pub rank: usize,
        pub raw_score: i32, pub bit_score: f64, pub e_value: f64,
        pub q_start: usize, pub q_end: usize, pub s_start: usize, pub s_end: usize,
        pub query_frame: Option<i32>, pub subject_frame: Option<i32>, pub subject_length: Option<usize>,
        pub query_aligned: Option<String>, pub subject_aligned: Option<String>,
        pub out6: Option<(u64, u64)>, pub out0: Option<(u64, u64)>, pub out0_subject: Option<(u64, u64)>,
    }

    pub enum Error { Argv(String), Input(String), Search(String) }   // 文言は CLI と同じ（ABI v2 §4 の規則）
    // 既存のまま公開: OutputSink, FormatOutput, ReportOutputs, FormatObserver, HspIndex
}
```

- `run_collect` は、`search_groups` の分け方で `run` を呼び、`Vec<u8>` の writer と observer で集める。`search_groups` は program 非依存なので `api` に移す（LIB-1 でモデルにし、LIB-2 で adapter がそれを使う）。
- スレッド数は argv の `-num_threads`（CLI と同じ検証）。2 以上を rayon の worker の中から呼ぶと `Error::Search`（§1.4）。
- 同時に 2 検索を走らせてよいかは LIB-1 で検証して文書に書く（§1.4、§6）。
- 中断（cancel）はバッチの境界で扱う（段階 2、§10.1）。ブラウザではホストが worker を止める（§8）。

### 3.2 `losat::cli`

~~今のまま公開する。~~ `#[doc(hidden)]` にした（§10.2）：`Commands` は全オプションの引数構造体を含み、オプションを足すたびに破壊的変更になる。argv を取るホストには `validate` がある。Web adapter、`main.rs`、tests は `LOSAT::cli` をそのまま使える。

### 3.3 argv の扱い

ABI v2 §7 を基にするが、入力の渡し方が違う。

- `-outfmt` と `-out` は argv で受け取らず、`run` / `run_collect` の引数で指定する。argv にあれば `Error::Argv`（ABI v2 と同じ規則。adapter の文言を流用。保守者委任、§7 Q5）。
- ABI v2 は `-query <name>` / `-subject <name>` に登録した入力の名前を要求するが、API は `Inputs` でレコードを直接渡す。`Inputs` にレコードを渡すときに argv に `-query` / `-subject` があれば `Error::Argv`。`Subject::Db` のときの `-db` は argv に書く（path は呼び出し側のファイルシステム）。LIB-2 で adapter は、名前 → `Inputs` の対応を自分の store で持つ。
- `-num_threads`、`-task`、`-evalue` などの検索条件は argv のまま。既定値は CLI と同じ。

### 3.4 隠すもの

- `lib.rs` の `api` 以外の `pub mod` に `#[doc(hidden)]` を付ける。項目は今までどおり使えるが、docs.rs に出ず、semver の保証外（README と crate の doc に書く）。`api` が再 export する `FastaRecord` 等は `blastinput` の中にあるので、再 export の側だけを文書化する（これは rustdoc に出なかった。`FastaRecord` は §14.1 の P-D1 で crate 直下の private module に移した）。
- 進捗バーは `ReportOutputs` に `progress: Option<...>` を足して CLI（`main.rs`）だけが渡すか、indicatif を optional dependency にして CLI の feature だけで有効にする（LIB-1 で決める）。
- `anyhow::Error` は `api::Error` に包む。argv が API だが、2026-11-24（線 RG の K4i-3c）から argv は NCBI の引数の読み手と各 option の型の `from_args` が読み、native の build（CLI・library・pylosat）は `clap` を link しない。`clap` が残るのは LOSAT Web の凍結した ABI v1（wasm32、`web_v1_argv`）とその test だけ（derive feature 無し）。

## 4. 配布の 3 チャネル

### 4.1 crates.io（LIB-3）

| 項目 | 案 |
|---|---|
| crate 名 | **`losat`（小文字）に改名**（保守者委任、§7 Q1）。bioconda / PyPI / npm と同じ綴りになる。crates.io は大文字小文字を区別せずに名前を予約するので、`LOSAT` で publish しても `losat` は使えないし逆も同じ。`[[bin]] name = "losat"` は今のまま。`LOSAT::` の path を使うファイルは 49（`src` 1、`tests` 43、`web/adapter` 5）で、機械的な置換（Sonnet の仕事） |
| メタデータ | `rust-version` あり。`readme = "../README.md"` は `cargo package` が `README.md` として入れることを確認済み。死んだ `exclude` の `"/matrix"` を消す。`[package.metadata.docs.rs]`（既定 feature、Linux）を足す |
| feature | 今の 6 つはそのまま。進捗バーは §3.4 |
| gate | `cargo publish --dry-run --locked`（`release-readiness.yml` に足す）、`cargo doc --no-deps` が `api` だけを示す、tarball の大きさ（`cargo package` の出力） |
| publish | 保守者が行う（外向きの操作）。最初の版は cut 後の dev の checkpoint から |
| 版 | CLI と同じ（`0.2.x` の patch か `0.3.0`。どちらかは保守者、§7 Q4） |

### 4.2 npm（LIB-4）

**wasm-bindgen は使わない。** 理由: (a) ターゲットが `wasm32-unknown-unknown` になり、`wasm32-wasip1-threads` のスレッド版が無くなる（wasm-bindgen のスレッドは `wasm-bindgen-rayon` と build-std の組み合わせで、認定ビルドと別物になる）、(b) ABI v1、v2 に続く第 3 の ABI になる、(c) plan TD-6 の「認定ビルドとの同一性」が成り立たない。

代わりに、**既にあるものを包む**:

| 内容 | 出どころ |
|---|---|
| `losat-web-serial.wasm`、`losat-web-threads.wasm` | `web/adapter/tools/build_reactors.py`（同一性の記録つき） |
| ABI v2 のホスト側 | （LIB-4 で `web/packages/losat/src/` へ移した、§15。以下は移す前の場所）`web/app/src/infra/reactor/abi.ts`（`losat_web2_*` の呼び出し）、`infra/reactor/wasi.ts`（WASI shim。npm の `@bjorn3/browser_wasi_shim` に依存）、`infra/engine-worker/*`（worker、`thread-host.ts`）、`ports/engine.ts`（型と `EngineGateway`）。アプリが使う層と同じものを package にし、重複させない（切り出し方は LIB-4 で決める。`web/AGENTS.md` の規則の下） |
| 型 | `HspRecord`、`ProgramDescription`、`ValidationResult`（`engine.ts` に既にある） |
| README | cross-origin isolation（COOP / COEP）が threads 版に必須、メモリの候補（ABI v2 §3）、`abi_version` |

- package 名は **`losat`（スコープなし）**（保守者委任、§7 Q2）。版は engine の version、`losat_web2_abi_version` を同梱の表に書く。
- gbdraw Web が ABI v1 から v2 へ移る道になる。移るかどうかは gbdraw の製品判断で、この計画の対象外。

### 4.3 PyPI（LIB-5）

保守者の決定（§9.1、§10.1）：**pyo3 の binding `pylosat`** を `api` の上に薄く作る。初版の案（maturin の bin wheel だけ）は採らない。

- 置き場は `python/`（独自の Cargo root）で、`web/` と同じ境界規則を当てる（[`PD-LOSAT-PYTHON-BINDING-BOUNDARY`](product_decisions/PD-LOSAT-PYTHON-BINDING-BOUNDARY.md)、[`python/AGENTS.md`](../python/AGENTS.md)）。その PR は保守者が merge する。NCBI にない要素（Arrow など）はそこに置き、`LOSAT/` には入れない。
- `panic = "unwind"` はその crate の profile で設定する。LOSAT の既定の `abort` のままだと、panic が Python の process ごと落とす。
- 段階 3 は path 依存のまま動かし、Python 版の gbdraw で確かめる。関門は gbdraw が subprocess なしで動くこと。
- 配布は wheel のマトリクス（manylinux x86_64 / aarch64、macOS arm64 / x86_64、Windows x64）。release のバイナリと同じ build（`release-readiness.yml` / release workflow）から作る。詳細は LIB-5。

## 5. 実装の段（cut 後、PR はすべて `dev` へ）

順番は §10.1 の 4 段階。LIB-1 と段階 1、2 の後に `pylosat`（LIB-5 の先行版）で API を確かめ、LIB-3、LIB-5、LIB-4 を公開する。LIB-1c は要望に応じて前後させ、LIB-2 は段階 3 の後で、公開の前提ではない。

| 段 | 内容 | 触る場所 | gate |
|---|---|---|---|
| LIB-0 | この計画（このメモ） | `docs/` | — |
| LIB-1 | façade（4 program）: `api::{read_fasta, Program, describe, validate, Search, Inputs, run, run_collect, HspRecord, Error}` と `search_groups` の移設、`#[doc(hidden)]`、進捗バーの切り離し、`examples/library_search.rs` | `LOSAT/src/lib.rs`、`LOSAT/src/api/`、`LOSAT/src/main.rs`（進捗バー） | 既存の parity gate 全段（出力バイト不変）、adapter の V-ABI quick、`cargo doc --no-deps`、例の出力 = CLI の出力、同時 2 検索（§6） |
| LIB-1b | ~~blastx の入口~~ 不要（Web の線の SX で入った、§9） | — | — |
| LIB-1c | `-db` の入口: 各 program の `run_local` が `-db` を断る（§9.2）。ネイティブのホストに database の subject を開く入口を足す（`Subject::Db`、§3.1）。動作は CLI の `-db` と同じ | `LOSAT/src/algorithm/*/`、`LOSAT/src/api/` | `-db` の parity gate（既存の database fixtures） |
| LIB-2 | adapter を `api` の上に載せ替え: program 非依存の部分（`run.rs` の parse / validate / `search_groups` / HSP の収集、`describe.rs`）を `LOSAT/src/api` へ移し、adapter は WASI の export、store（名前 → `Inputs`）、scan、emit だけにする | `web/adapter/`、`LOSAT/src/api/` | V-ABI full（定義は `docs/losat_web_gui_plan.md` と `web/adapter/tools/v_abi_cases.py`）、同一性の検査（TD-6） |
| LIB-3 | crate 名、メタデータ、`cargo publish --dry-run` の gate、README の文、changelog | `LOSAT/Cargo.toml`、49 ファイルの path、`.github/workflows/release-readiness.yml`、`README.md` | `cargo publish --dry-run --locked`、CI 全緑 |
| LIB-4 | npm package | `web/`（切り出し方は LIB-4 で決める）、`.github/workflows/web.yml` | V-ABI quick を package の build 物で、`npm pack` の内容の確認 |
| LIB-5 | PyPI の `pylosat`（pyo3、§4.3）。先行版は段階 3 | `LOSAT/` の外の crate、release workflow | gbdraw が subprocess なしで動く（段階 3）、wheel で fixture 1 件 |

LIB-1、LIB-1b、LIB-2 は `LOSAT/src` を触るので `AGENTS.md` の規則の対象（NCBI の参照コメント、parity gate）だが、動作の変更は無い。LIB-1 が設計の判断を含む唯一の段で、残りは機械的。

## 6. 受け入れ条件

- CLI の出力バイトが不変（`fast output regressions` と skill `losat-gates` の full tier）。
- Web の V-ABI（LIB-1 は quick、LIB-2 は full）。
- `cargo doc --no-deps` が `api`（と `#[doc(hidden)]` でない再 export）だけを示す。
- `examples/library_search.rs`: 2 つのメモリ上のレコードで blastp を走らせ、`run_collect` の outfmt 6 と outfmt 0 のバイト列が、同じ fixture の CLI の出力と一致する（`tests/` の 1 ケースにする）。stderr に何も出ない（subprocess で確かめる）。
- 同時 2 検索: 既定 build で 2 スレッドから `run_collect` を同時に呼び、1 検索ずつの出力と一致する（`tests/` の 1 ケース）。
- `cargo package --list` と `cargo publish --dry-run --locked` が通る。

## 7. 保守者への問い（委任した推奨と、違う選択肢）

常設指示（2026-09-29、2026-10-07 再確認）により、推奨を採って進め、ここに記録する。違う選択をするときは保守者が言う。

| # | 問い | 委任した推奨 | 他の選択肢 |
|---|---|---|---|
| Q1 | crate 名 | `losat`（小文字）に改名 | `LOSAT` のまま（code の変更なし、綴りが他のチャネルと違う） |
| Q2 | npm の名前 | スコープなしの `losat` | `@satoshikawato/losat` など（org / user が要る） |
| Q3 | Python | ~~maturin の bin wheel だけ~~ → **pyo3 の binding `pylosat` を作る（保守者 2026-11-05、§9.1、§10.1）** | maturin の bin wheel だけ |
| Q4 | 時期と版 | cut（11-01）後に LIB-1 を dev で始め、`0.3.0` で出す | `0.2.x` の patch に入れる |
| Q5 | argv の `-outfmt` / `-out` | ABI v2 と同じく断る | 受け取って既定にする |
| Q6 | blastx | LIB-1 は 4 program、blastx は LIB-1b で入口を足してから | LIB-1 に含める（LIB-1 が blastx の engine の変更を抱える） |

## 8. 対象外と決めないこと

- wasm-bindgen（§4.2）。pyo3 は §9.1 で対象に入った（LIB-5、段階 3）。
- ネイティブの C ABI（`cdylib` は wasm の reactor の build だけが作る（`build_wasi_artifacts.py`）; C のヘッダと FFI は作らない）。（2026-12-25 注: 検索セッション（§19）の使い方を確かめてから設計する。§19.5）
- 検索の途中での中断。バッチの境界で止めることは対象に入った（段階 2、§10.1）：Python の Ctrl-C は同じ process の中で止めるほかない。ブラウザではホストが worker を止める。バッチの中で止めるには NCBI の `SetInterruptCallback` に当たるものをエンジンに入れる（まだやらない）。
- 内部モジュールの `pub(crate)` 化（別の線。`#[doc(hidden)]` で足りる間はやらない）。（2026-11-07 注: 対象に入った。`#[doc(hidden)]` は文書を隠すだけで、外の crate からの呼び出しを止めない。§14 の P-V1〜P-V5）

## 9. LIB-1 の決定（2026-11-05、PR `feature/library-api`）

基点は `origin/dev` `701657e69`。dev では blastx にも `run_local` が入っていて（`algorithm/blastx/local.rs`、Web の線の SX）、ABI v2 も blastx を動かす。LIB-1b（§5）はもう要らず、LIB-1 は 5 program を包む。

### 9.1 保守者の決定

| # | 問い | 決定 |
|---|---|---|
| Q3 | Python | **pyo3 の binding を作る**（2026-11-05。§4.3 の推奨を変更）。`api` の上に薄く、LIB-5 で。保守者の呼び名は `pylosat`；PyPI の名前は LIB-5 で確定する |
| Q1 | crate の形 | 計画どおり（別の façade crate ではなく、エンジン crate の `api` に足す。改名は LIB-3） |
| — | 段 | LIB-1 を 1 PR で。npm（LIB-4）と PyPI（LIB-5）は後の PR |

### 9.2 公開面（実装したもの；§3 の案との違い）

`run`、`spans`、`search_groups`、`Inputs` の field、`cli` の扱いは段階 1 で変えた（§10.2）。

`LOSAT/src/api/`：`program.rs`（`Program`）、`input.rs`（`Role`、`read_fasta`、`Inputs`）、`describe.rs`（`describe`、`Description`、`Parameter`）、`search.rs`（`validate`、`Search`、`API_OWNED`）、`run.rs`（`run`、`run_collect`、`search_groups`、`Outcome`、`Report`、`HspRecord`）、`error.rs`（`Error`）。`local_blast.rs` は不変。

| 項目 | §3 の案 | 実装 | 理由 |
|---|---|---|---|
| 入力の名前 | argv の `-query` / `-subject` は `Error::Argv`、名前は無し | `Inputs { query, subject, query_name, subject_name }`（既定 `query` / `subject`、`Inputs::named`） | 報告は `-subject` の名前を印字する（outfmt 7 の `# Database: User specified sequence set (Input: NAME)`、outfmt 0 の `Database:`）。CLI と同じバイトを出すには名前が要る。`run` は argv の前に `-query NAME -subject NAME` を置いて CLI の parser に渡す |
| `-db` | `Subject::Db(path)` | 無し。argv の `-db` は `Error::Argv`（`API_OWNED`） | 5 program の `run_local` はどれも `-db` を断る（`-db (a database search) is not supported in the browser yet`）。`-db` の入口はエンジンの変更（別の段、LIB-1c として §5 に足す） |
| `-parse_deflines` | — | `Error::Argv`（`validate`） | adapter と同じ理由：レコードはオプションを知る前に読む（`read_fasta`） |
| `validate` | parser + option の検査 | parser と API の規則だけ。範囲・scoring・hit list の検査は `run` / `run_collect` が CLI の文言で返す | 検査は format と入力に依る（adapter は group ごとに検査している）。重複を作らない |
| `Outcome.formats: Vec<(String, Vec<u8>)>` | | `Outcome.reports: Vec<Report { outfmt, bytes }>`、要求した順 | 名前付き |
| `HspRecord.out6 / out0 / out0_subject` | | `spans: Vec<Option<Range<usize>>>` と `subject_headings: Vec<Option<Range<usize>>>`、`reports` と同じ順 | API は任意の `-outfmt`（`6 qseqid ...`、`7`、`10`、…）を取るので、format 番号で固定しない。npm の JSON はこれを ABI v2 の形に写せる |
| `run_collect` の失敗 | | どの検索の失敗も `Error::Search`（fail fast） | adapter の「hit list 0 で断られた検索を許す」規則は Web の 3 format 固定の都合。API では要求した format が CLI でも失敗する |
| HSP レコードの出どころ | | 最初の検索（tabular 群）。他の群の report には span を付けない | adapter の `link_format0` は Web の UI 用。API は report ごとの正しい span だけ返す |
| `describe` | adapter の JSON を移す | 型付き（`Description`、`Parameter`）。adapter の `defaults`（661 行の解決）は LIB-2 で | `defaults` は Web のフォーム用 |
| `search_groups` | adapter から移す | `api::search_groups(command, numbers) -> Vec<Vec<usize>>`（format 番号の列の位置で群を返す、program 非依存） | adapter は LIB-2 でこれを使う |
| 進捗バー（§3.4） | `ReportOutputs` に足すか feature | `BlastnArgs::progress_bar`（`#[arg(skip)]`）。CLI の `run` が `true` にし、`run_local` は触らない | `ReportOutputs` の構築箇所が 20 を超え（blastp の block、tblastn の stage E、adapter、ABI v1）、field 追加は engine の広い編集になる。feature は `parallel` と抱き合わせになる |
| エラーの型 | `Error { Argv, Input, Search }` | 同じ。`#[non_exhaustive]`。`Error::message()` | |

受け入れ条件（§6）の実装：`LOSAT/examples/library_search.rs`（`<program> <query.fa> <subject.fa> [options...]`、outfmt 6 を標準出力へ）、`LOSAT/tests/library_api.rs`（`common` suite：CLI とのバイト一致、同時 2 検索、例の stderr が空、`-db` の拒否）。

### 9.3 この PR で検証できたこと／残ること

- この PR の作業機は Rust 1.97.0（1.92.0 と wasm32 target を取得できない網）、NCBI BLAST+ 無し。quick tier（fmt、clippy、`cargo test --lib api::`、`cargo test --test common library_api::`、`cargo doc --no-deps`）はここで、`fast output regressions` と `rust` は CI で、V-ABI quick は `web.yml` で。
- 残り（保守者の機）：full tier の parity gate（出力バイト不変の確認。変更は `api/` の追加、`lib.rs` の `#[doc(hidden)]`、`BlastnArgs::progress_bar` の 3 行、`web_api.rs` の field 1 行）。

## 10. 段階 1：公開面を固める（2026-11-05、PR `feature/library-api-values`）

基点は `origin/dev` `4fa76ca`。もとの調査は保守者の文書「相同性検索ライブラリのAPI調査とLOSATへの提言」（2026-11-05）。

### 10.1 保守者の決定と順番

| # | 問い | 決定 |
|---|---|---|
| 1 | 中断 | 対象に入れる。バッチの境界で止める（§8） |
| 2 | binding の置き場 | `LOSAT/` の外で、`web/` と同じ境界規則（§4.3）。PD は段階 3 で書き、その PR は保守者が merge する |
| 3 | PyPI の名前 | `pylosat` |
| 4 | 最初の公開の `-db` | ~~含めない。`Inputs` は足せる形にする（§10.2）。LIB-1c は要望に応じて~~ 公開より先に、`-db` を含む全機能をライブラリで使えるようにする（保守者、2026-11-05、§13） |
| 5 | 順番 | 公開の前に `pylosat` で確かめる（下の表）。LIB-2 は段階 3 の後で、公開の前提ではない |
| 6 | 段階 3 の検証先 | Python 版の gbdraw |

| 段階 | 内容 | 関門（次の段に進む条件） |
|---|---|---|
| 1 公開面を固める（この PR） | §10.2 | 型付きの値と `-outfmt` の列の一致テスト |
| 2 結果と実行制御 | `queries()` と `subjects()`、`run_batches`（逐次返却、進捗、境界での中断）、`Parameter` の `value_kind`、`-parse_deflines` | 分割実行と一括実行の全行一致 |
| 3 `pylosat` で検証（LIB-5 の先行版） | PyO3 で薄く包む（path 依存）、Arrow、GIL の解放、Ctrl-C、pickle。gbdraw とノートブックで API の不足を洗い出す | gbdraw が subprocess なしで動く |
| 全機能（§13） | `-db`、残りの拒否、`psiblast`、`makeblastdb`、`blastdbcmd` をライブラリに。`pylosat` はその後に追う | 各機能が CLI の固定バイトと一致する |
| 4 公開（LIB-3、LIB-5、LIB-4） | crate 名 `losat`、crates.io と PyPI。npm は ABI v2 を包むだけなので独立に進められる | 公開面の差分検査（cargo-semver-checks、cargo-public-api）を CI に足す |

### 10.2 公開面の変更（§9.2 からの差分）

| 項目 | 実装 | 理由 |
|---|---|---|
| `HspRecord` の数 | `length`、`num_ident`、`num_positives`、`mismatch`（`i64`）、`gap_open`、`gaps`、`query_length`、`subject_length`（`usize`） | 数えるために報告を解析しなくてよくする。値は `-outfmt` の列（`length nident positive mismatch gapopen gaps qlen slen`）と同じ |
| `num_positives` | `PairwiseHit::positives`、無ければ `num_ident` | BLASTN の hit には無く、列は一致数を印字する（行列が無い） |
| `query_length` | record の長さ、`-query_loc` があれば範囲の長さ | `Hit::query_length` は program で違う（TBLASTX は 0）。`qlen` は `m_QueryRange.GetLength()`（`tabular.cpp:880-887`）で、範囲が record を越えてもそのまま。`slen` は `-subject_loc` でも record の長さ |
| 鎖 | `query_strand`、`subject_strand`：`Option<Strand>`、タンパク質は `None` | `sstrand` の規則（`tabular.cpp:1061-1067`）。1 文字の行は plus |
| 枠 | `query_frame`、`subject_frame`：翻訳する側だけ `Some` | 文書どおりにする（BLASTP の hit の `Some(1)` は写さない）。列の `qframe` / `sframe` は翻訳しない側にも数を印字する（BLASTN 1 / ±1、BLASTP 1 / 1、BLASTX の `sframe` 0、TBLASTN の `qframe` 0）が、それは報告の形で、鎖は `Strand` が持つ |
| 区間 | `HspRecord::query_range()`、`subject_range()`：plus 鎖の上の 0 始まり半開 | `Bio.Align`、PAF、BED の形。NCBI の `BlastSeg` の `offset` と `end` も同じ数え方 |
| 連結と組成補正 | `sum_n`、`comp_adjust_method` | E 値とスコアの読み方を変える値。`PairwiseHit` にある |
| 報告の中の位置 | `spans`、`subject_headings` を `Report` へ。`hsps` と同じ長さで、`HspRecord::index` で引く | HSP ごとの `Vec` 2 本をやめる。範囲は報告の中の位置なので報告に置く |
| 検索統計 | `Outcome::query_stats: Vec<Option<QueryStats>>`（`eff_space`、`hsp_len`、`lambda`、`kappa`、`entropy`）、`Inputs` の query の順。無効な query は `None` | NCBI の `CBlastAncillaryData`。E 値は検索全体の値なので、結果と一緒に返す |
| 統計の渡し方 | `FormatObserver::query_stats`（既定は何もしない）。5 program の XML の値を作る部分を関数にして、observer があるときだけ呼ぶ | `ReportOutputs` に field を足さない（§9.2 の進捗バーと同じ理由）。observer が無い CLI の経路は通らない |
| `run` | `(outfmt, writer)` の列と `diagnostics` を取る。hit list の大きさが違う format は `run_collect` と同じく別の検索に分ける | `ReportOutputs` は `PairwiseHit` を公開する（`HitsSink`）。`ReportOutputs` を取る `run` を使う呼び出し側は無かった |
| 隠すもの | `api::local_blast`（`ReportOutputs` 系と `FormatObserver`）と `cli` を `#[doc(hidden)]`。`api` の子モジュールは private（公開の path は `api::X` だけ）。`search_groups` は `pub(crate)`（adapter は LIB-2 まで自分のものを使う）。`FastaInputSource`、`ReaderConfig` は `api` から外す | 隠しモジュールの型が公開面に出ないようにする。後から公開するのは破壊的変更にならないが、逆はなる |
| `FastaRecord` | `#[non_exhaustive]`。`new`、`seq`、`title` と `local_id`、`title`、`sequence`、`warnings` だけが公開面。ほかは `#[doc(hidden)]` | engine 用のメソッドが `report` の型を連れてくる |
| `Inputs` | field を `pub(crate)` に。`-db` は別の constructor にする | 最初の公開の後に `-db` を足せる形にする（決定 4） |
| 足せる形 | `Report`、`Program`、`FastaRecord` に `#[non_exhaustive]`、`API_OWNED` は `&[&str]` | 公開の後の追加を破壊的変更にしない |
| format なしの呼び出し | `Error::Argv`（`no output format was requested`） | engine が断る（文言も同じ）。検索の前に揃えて断る |

engine の変更は 2 つで、どちらも CLI の出力に触れない：統計の受け渡し（上の表）と、BLASTX の field list つき tabular の行に observer の印を足したこと（`algorithm/blastx/tabular.rs`。`run_collect` の `spans` がその行に無かった。CLI では `probe` が `None`）。

残ること：

- BLASTX の `run_local` は outfmt 0、6、7 だけで、ほかは `not supported in the browser` と断る（段階 2 で広げた、§11.1）。
- `HspRecord` は `pident` を持たない。`100 * num_ident / length` で、印字は報告の列を読む。
- `Outcome` の型付きの結果だけが欲しい呼び出しでも、報告を 1 つ要求し整列行を描く（文書の「計算段階」。後回し）。

### 10.3 検証

- 関門のテストは `LOSAT/tests/library_api.rs`：5 program の 13 検索（`-query_loc`、`-subject_loc`、minus 鎖を含む）の全 HSP で、`length nident positive mismatch gapopen gaps qlen slen qstart qend sstart send qframe sframe sstrand score bitscore evalue` の列と `HspRecord` が一致し、`query_range` と `subject_range` が整列行の文字と一致する。統計は CLI の outfmt 5 の `Statistics` と query ごとに一致する（バッチに分かれる入力、BLASTP の block の経路、有効な context が無い query、`-query_loc` が飛ばす query を含む）。
- CLI の出力バイトは `fast output regressions`（CI）。full tier は保守者の機で（§9.3 と同じ）。

## 11. 段階 2：結果と実行制御（2026-11-05、PR `feature/library-api-batches`）

基点は段階 1 の `feature/library-api-values`。

### 11.1 公開面に足したもの

| 項目 | 実装 | 理由 |
|---|---|---|
| ビュー | `Outcome::queries()`、`Outcome::query(q_idx)`、`Batch::queries()` が `QueryHits`（`q_idx`、`stats`、`hsps`）を返し、`QueryHits::subjects()`、`QueryHits::subject(s_idx)` が `SubjectHits`（`q_idx`、`s_idx`、`hsps`）を返す。`hsps` の範囲でコピーしない | NCBI の `CSearchResultSet::operator[]` と `GetResults(qi, si)`。hit list は query の順で、query の中で subject ごとに隣接する（全ケースをテストで固定） |
| 逐次返却 | `run_batches(search, inputs) -> Batches`。`Batches` は `Iterator<Item = Result<Batch, Error>>` で、`next` が 1 バッチを検索する。`Batch` は `query_indices`（inputs の添字の範囲）、`hsps`、`query_stats`、`diagnostics` | 結果を 1 バッチ分ずつ持てばよい。NCBI の `for (; !input.End(); ...)` そのもの |
| 進捗と中断 | `Batch::query_indices` と `Batches::query_count()` が進捗で、次を求めなければ止まる（iterator を捨てる）。callback は無い | Python の generator にそのまま写る。Ctrl-C は `next` の間に効く（§10.1 の決定 1）。バッチの中は止まらない |
| 型付きのみ | `run_batches` の対象は `HspRecord` と `QueryStats` だけ。報告は無い | outfmt 0 と 7 は run 全体の頭と尾を持つ |
| オプションの型 | `Parameter::value_kind: ValueKind`（`Flag`、`Boolean`、`Integer`、`Real`、`Path`、`Text`）。parser が作る型から決める | NCBI の `CArgDescriptions::EType`。Python の引数と型スタブをここから作る |
| `-parse_deflines` | `read_inputs(search, query, subject)` が `(query, subject)` の records を返す。subject を先に、id の scope を共有して読む。`validate` は受け付ける（BLASTX を除く）。`read_fasta` の records で走らせると `Error::Argv` | scope は 1 組の入力のものなので、`Search` には持たせない。NCBI も subject を先に読む |
| BLASTX の format | `run_local` が outfmt 5、8、9、10、12、15、16、20 も書く（CLI の writer）。断るのは 11 と 13、14 だけで、文言から `in the browser` を除いた | 「各報告は CLI のバイトと同じ」の約束を BLASTX でも守る。LOSAT Web は adapter が 0、6、7 に絞る |

### 11.2 文書の見込みとの違い

文書は「`run_batches` はエンジンを変えず、バッチごとに `run_local` を呼ぶだけで作れる」としたが、3 点で足りなかった。

1. **run の警告がバッチごとに繰り返される。** subject の reader の警告、`Subject sequence contains no data`、オプションの警告（`-max_target_seqs 1` など）は `run_local` の頭で毎回書かれる。CLI は 1 回。`FormatObserver::queries_begin`（既定は何もしない）で run の分の終わりを教え、2 番目以降のバッチではそこまでを捨てる。
2. **BLASTN のバッチの大きさは固定でない。** `CBatchSizeMixer` が直前のバッチの extension 数から次の大きさを決める（`blastn_app.cpp:261-300`）。バッチが違えば lookup table の選び方も変わりうるので、CLI と同じ境界にする。`QueryBatchSizes`（`blast_engine/run.rs`）が同じ計算をし、`FormatObserver::batch_extensions` で各バッチの数を受け取る。入れ子の `run_local` が自分の mixer で切り直さないよう、`BlastnArgs::one_query_batch`（`#[arg(skip)]`、CLI は設定しない）で渡した records を 1 バッチにする。

3. **警告の `Query_N` は入力全体の番号。** BLASTN、BLASTP、TBLASTN、TBLASTX の警告は query の位置から番号を作るので、入れ子の `run_local` ではバッチの中の番号になる。各 program の引数に `first_query_ordinal`（`#[arg(skip)]`、CLI では 0。NCBI の `SetLocalIdCounterInitValue` に当たる）を足した。BLASTX の警告は record の id を使うので要らない。

どれも observer があるとき、または `run_batches` からのときだけ値が変わり、CLI の経路の出力は変わらない。

### 11.3 残ること

- バッチごとに `run_local` を 1 回呼ぶので、subject の準備もバッチごとにやり直す。文書の測定では 20 分割で 0.75 s が 0.87 s。`-db` の後で測り直す（再利用状態の項）。
- ~~BLASTX の `-parse_deflines`：`run_local` が records の id を持ち越さない（`blastx_record`）。~~ §13 で解決した。
- `Batches` は `Search` と records を借りる。`pylosat` の generator は所有する形を要するかもしれない（段階 3 で決める）。→ API は変えなかった（§12.1）。

### 11.4 検証

`LOSAT/tests/library_api.rs`：

- `run_batches` の `hsps`、`query_stats`、`diagnostics` を連結すると `run_collect` の値と全項目で一致する。5 program の 13 検索と、バッチに分かれるコピー入力（BLASTN は `-task blastn`、BLASTP は 2 ブロック分）で。
- run の警告は 5 program とも 1 回だけ（`-max_target_seqs 1` と残基のない subject）。
- BLASTN のバッチ数は、全 query の検索が engine から報告する数と一致する（`blastn`、`megablast`）。
- 全 HSP が `queries()` と `subjects()` のちょうど 1 か所に、hit list の順で現れる。
- `-parse_deflines` の報告（outfmt 6、0、7）が CLI とバイト一致する（BLASTN、BLASTP、TBLASTN、TBLASTX）。
- outfmt 5、8、9、10、12、15、16、20 の報告が 5 program で CLI とバイト一致する。

## 12. 段階 3：`pylosat` で確かめる（2026-11-05、PR `feature/pylosat`）

基点は段階 2 の `feature/library-api-batches`。使い方は [`python/README.md`](../python/README.md)。

### 12.1 形

| 項目 | 実装 | 理由 |
|---|---|---|
| 二層 | Rust は `run`、`Batches`、`HspTable`、`Hsp`、`describe`、`validate` と例外（`python/src/`）。ほかは Python（`pylosat/_api.py`） | dataclass なら等価と pickle を書かずに済み、公開の形を型つきの Python のまま読める |
| 引数 | `Search("blastn", evalue=1e-5)` は `describe` の表で `-evalue 1e-05` にして parser に渡す。`Search.from_argv` は語のまま | 検索条件の定義は argv 1 か所のまま。値の種類が違えば `TypeError`。`repr(float)` は同じ値に戻る |
| 型スタブ | `pylosat/_options.pyi` を `tools/generate_option_stubs.py` が同じ表から作る。`Search.__init__` は program ごとの overload に `Unpack[TypedDict]` | 表と stub のずれはテストが見る |
| 入力 | `Sequences.from_fasta`、`from_text`、`from_pairs`。bytes か path を持ち、検索の開始時に `read_inputs` で読む | reader は program と `-parse_deflines` で変わるので、作るときには読めない。`from_pairs` は FASTA の bytes にする |
| 表 | `HspTable` の中身は Arrow の `RecordBatch` 1 個。`Hsp` はその 1 行、slice と `queries()` はコピーしない | 保持を 1 か所にして、表、行、pickle を同じものから作る。`HspRecord` は `#[non_exhaustive]` で、外から作り直せない |
| 列名 | `-outfmt` の名前で、既定の報告の 12 列が先頭（`qaccver saccver pident ...`）。`Hsp` は `HspRecord` の名前 | 文書の方針どおり。文書の例の `qseqid` ではなく `qaccver`：既定の列がそれで、`-parse_deflines` のとき値が違う |
| Arrow | `arrow-array` の `ffi` で `__arrow_c_stream__` を直に作る。pyo3-arrow は使わない | 使うのは capsule 1 個で、pyo3-arrow は numpy、chrono-tz、arrow-cast を連れてくる。要求された schema は無視する（interface は best effort）。文字列は `LargeUtf8`（`qseq` の合計が 2 GiB を越えても切れない） |
| pickle | 表は Arrow IPC の bytes、`Hsp` は 1 行の表、ほかは dataclass | process pool で結果を返せる。`arrow-ipc` は `zstd` なし |
| `Batches` の所有 | binding が `self_cell` で `Search` と records を一緒に持つ。API は借りる形のまま | Rust の呼び出し側に `Arc` を強いる理由が無い。`unsafe` も書かずに済む |
| Ctrl-C | `Batches.__next__` と、報告なしの `run` の各バッチの前に `check_signals` | 決定 1。報告なしの `run` は `run_batches` で動かす（§11.4 で全項目一致）。報告ありは `run_collect` 1 回で、戻るまで効かない |
| GIL | 入力の読み込み、検索、表の作成、IPC を `Python::detach` の中で | 検索中も他の Python スレッドが動く |
| panic | `python/Cargo.toml` の release profile は LOSAT の写しで `panic = "unwind"` だけ違う | §4.3 |
| wheel | `abi3-py310` | wheel が Python の版ごとに要らない |

### 12.2 gbdraw とノートブックで見つかった API の不足

足したもの（`LOSAT/src/api`、規則は `LOSAT/` のまま）：

| 不足 | 足したもの | 根拠 |
|---|---|---|
| 行に id が無い。表が `qaccver` を持てない | `HspRecord::query_id`、`subject_id`（`api::Id`：報告の byte。record ごとに 1 回作る） | engine の `shown_id`、`subject_tabular_id`。列との一致は `check_columns` と `-parse_deflines` のテスト |
| `pident` は binding が計算できない | `HspRecord::percent_identity()`。式は `report/outfmt6.rs` の 1 か所 | `x_PrintPercentIdentical`（`tabular.hpp:437-442`） |
| ファイルは bytes にしてからで、`.gz` は呼び出し側が開けない | `read_input_file(role, path)`。CLI の開き方と文言 | `open_file_input`、`PD-LOSAT-CLI-NONSEARCH-DIFFERENCES` の例外 8 |
| エンジンの版が取れない（gbdraw の runtime 記録） | `api::VERSION` | `CBlastVersion`（`version.hpp`） |

→ 2026-11-20（branch `fix/lib-hsp-id-bytes`、最初の公開の前）：`query_id`、`subject_id` の型を `Arc<str>` から `api::Id` に変えた。`Arc<str>` は `String::from_utf8_lossy` で作るので、題の最初の語の UTF-8 でない byte（Latin-1 の file など）が U+FFFD になり、報告の byte と違っていた（2026-11-16 の報告）。`Id` は表形式の報告が `qaccver`、`saccver` に書く byte をそのまま持つ（`as_bytes`。NCBI の id は `std::string` で、byte のまま書かれる）。text は `to_str`（UTF-8 のときだけ）と `to_string_lossy`（maximal ill-formed subpart ごとに U+FFFD 1 個）。`Display` は持たない（U+FFFD の text は id ではないので、名前で頼む。std の `Path`・`OsStr`・`CStr` と同じ。後から足すのは壊さないが、消すのは壊す）。等しさ・順序・hash は byte のもので手で書き、`Borrow<[u8]>` を持つ（id を key にした map を `&[u8]` で引ける。`Borrow<str>` は `str` と `[u8]` の hash が違うので持たない）。比較は `str`・`&str`・`String`・`[u8]`・`&[u8]`・`[u8; N]`・`&[u8; N]`・`Vec<u8>` と byte で（`str`・`&str`・`[u8]` とは逆向きも）。clone は byte を写さない。名前は `AccVer` から `Id` に変えた（review 2026-11-20：値は accession.version とは限らない（`Query_1`、`BL_ORD_ID:5`、題の最初の語）、後の `sseqid`・`sacc`・`sallseqid` も同じ型で持てる）。NCBI が subject の `saccver` を書けない（lookup が失敗する）とき、`subject_id` は query と同じ規則の id（database の配列では題の最初の語）。database の `saccver`（`ReportedSubject::id`）も同じ型にした。pylosat の列と `Hsp` の id は text のまま（U+FFFD、README・manual・stub・getter の docstring に書いた）。

→ 2026-11-20（branch `fix/lib-api-message-bytes`、最初の公開の前）：`Error` の文言も CLI が書く byte にした。`Argv`・`Input`・`Search` は `Vec<u8>` を持ち、`message()` は `&[u8]`、text は `to_string_lossy()` と `Display`（U+FFFD）、`Debug` は種類と `Id` と同じ escape の文言（`Search("...'%\xC3'")`）、作るのは `"...".into()`。NCBI の blastdbcmd は書式の誤りで指定子の 1 byte を書く（`-outfmt '%é'` は `é` の最初の byte 0xC3 だけ。`seq_formatter.cpp:254-258`）ので、それまでの `String` の文言は CLI の標準エラーと違っていた。engine と CLI・報告の byte、Web の JSON は変えない。pylosat は text が既定のまま、byte を例外の `message_bytes`、`Outcome`・`Batch`・`ToolOutput` の `diagnostics_bytes` に足した（`run_to_file` は text の `str` から、同じ 2 つを持つ `FileOutcome` を返すようにした。ad-LIB-7 の判断、Owner-delegated 2026-11-20）。

足さなかったもの：

- 報告つきの検索は止まらない。`run_collect` は engine の 1 回の呼び出しで、バッチの境界を外に見せない。gbdraw は outfmt 6 の text が要るのでこの形になる。
- 1 query は 1 バッチなので、ゲノム 2 本の比較には境界が無い。gbdraw の検索はほぼこれで、subprocess なら kill できたものが、process の中では終わるまで待つことになる。NCBI の `SetInterruptCallback` に当たるものがエンジンに入れば解ける（文書の「後回し」のまま）。gbdraw が移るかどうかの判断材料になる。
- BLASTN の `-task` は `Parameter::choices` に出ない。parser が `String` で受け、engine が後で断るため（BLASTP は parser の list）。gbdraw の `losat_task_values` は `--help` を読んでいて、binding では検索の開始時のエラーになる。
  → 2026-11-06 解消（branch `fix/lib-blastn-task-choices`）：BLASTN の `-task` も他の program と同じ `task_parser`（表 `BLASTN_TASKS`）になり、`Parameter::choices` に megablast、dc-megablast、blastn、blastn-short が出る（pylosat の stub は `Literal`、Web の form は describe の一覧を使う）。
- 警告は `diagnostics` の text のままで、深刻度も query の番号も無い（文書の「後回し」）。Python の `warnings` には流さない。

### 12.3 関門

- gbdraw が subprocess なしで動く：`docs/evidence/pylosat_gbdraw/`。gbdraw `033a3aa` に小さな patch を当て（gbdraw の repository は変えない）、`subprocess.Popen` を断った状態で linear と circular の 7 シナリオ（`losatn`、`tlosatx`、`losatp`）を実行し、同じ commit の `losat` を使う実行と SVG と raw の bytes が一致した。gbdraw 自身の T-CLI-07 の図の test は通る。T-CLI-09 の表は同じ commit の `losat` でも一致しない：表を作った v0.1.0 の遺伝暗号表は、コード 2、3、5、13、21 の `ATA` とコード 31 の `TGA` が `gc.prt` と違っていた（今の 27 表は `gc.prt` と同じ）。ヒトの配列の 3107 番の `N` をまたぐ行も v0.1.0 と違う。
- ノートブックの流れ（進捗つきの `batches`、`polars` と `pandas` と `pyarrow` への受け渡し、`queries()`、`spans`、pickle）を `python/tests` と手元の script で確認した。
- `python/tests`：5 program で、報告（outfmt 6、7、0、10、列指定）のバイトと `diagnostics` が `losat` と一致し、表の値が列と一致する。Ctrl-C、GIL、2 スレッド同時、process pool、pickle、Arrow の 3 consumer。
- `LOSAT/tests/library_api.rs`：`qaccver`、`saccver`、`pident` の列と全 HSP で一致（§10.3 の 13 検索と `-parse_deflines`）。
- `.github/workflows/python.yml`：`python/` と `LOSAT/src` の変更で走る（`pylosat/_options.pyi` は command line 全体の表から作るので、`api` 以外の引数の変更でも検査が要る。2026-11-08）。必須の check にはしていない。

### 12.4 残ること

- 公開（段階 4）：wheel のマトリクス、release workflow、`cargo-semver-checks` と `cargo-public-api`。
  → 2026-11-13 wheel のマトリクスは CI に入った（P-W1、`.github/workflows/python-wheels.yml`）：release の 5 つの runner と toolchain、release profile で abi3 の wheel を 1 つずつ作り、CPython 3.10 と 3.14 の新しい環境に入れて blastp の報告 1 件を凍結 hash と比べる。dispatch、main への push、毎週の dev、`python/` を変える PR（Linux x86_64 だけ）で走り、wheel は 7 日の artifact。PyPI への公開は保守者。
- gbdraw の製品判断：`pylosat` を runtime に入れるか、その順番と記録の形。
- `panic = "unwind"` の経路はテストしていない（公開の API から panic を起こす手段が無い）。release profile の build は通り、`python/tests` と gbdraw の比較はその build でも通る。

## 13. 全機能をライブラリに（2026-11-05）

保守者の決定（2026-11-05）：「そもそも db とか全ての機能を library でも使えるようにするのが公開より先では」。順番は `-db` → 残りの拒否 → `psiblast`、`makeblastdb`、`blastdbcmd` → `pylosat` が追う → 公開。PR は最初から `dev` 向けで、積み重ねない（#849 と #850 は積んだ先の branch に CI なしで merge された、#851 の本文）。

### 13.1 `-db`（PR `feature/library-api-db`）

| 項目 | 実装 | 理由 |
|---|---|---|
| 入力 | `Inputs::database(&query, name)`。`name` は `-db` の値（空白区切りの複数名も同じ）で、CLI と同じく `BLASTDB` の探索で開く | 開く処理は engine の中にあり、順番（リスト → オプション → 開く → `Query is Empty!`）が NCBI の順である。開いたものを渡す形は順番を呼び出し側に出す |
| `validate` | `-subject` で解析し、失敗したら `-db` で解析する。`Search::command(inputs)` が入力の種類で解析し直す | argv は入力より先に検査する。`-subject_loc` と `-taxids` は片方の種類でしか解析を通らない |
| 入口 | 各 program の `run_local_database(args, query, query_end, settings, held, outputs)`。`api::run::search_database` が program ごとに呼び分け、LOSAT Web も同じ関数を使う。`held` は 1 回の呼び出しの検索が共有するデータベース（`api::held`）。`run_local` はブラウザの入口のままで、`-db` を拒否する | `settings` は呼び出しの application start のもの（`api::start::CallStart`、線 RG の E1w-2: 検索の呼び出しの始めに必ず走らせ（2026-11-21 の線 LIB E1 から。それまでは argv に `-logfile`・`-conffile`・`-dryrun` があれば始めに、なければ設定を初めて読む所だった）、NCBI の文を diagnostics と `-logfile` の file に書く。CLI は起動の `ApplicationStart::settings`）。レコードの検索も CLI と同じく始めに NCBI の設定を読み、CLI が断る設定（usage report の `maybe` など）で止まる（線 LIB E1。それまでは 3 語が無ければ読まなかった、§9）。データベースは `BLASTDB` と `.ncbirc` で見つかる |
| 共有 | データベースを開く塊を `open_search_database` に切り出し、`search_cli` と共有する。BLASTX は `reported_batch`、`database_search_error`、`ReportedAsks` を `native.rs` に切り出す | 重ねて書くと CLI との差が生まれる |
| BLASTX の複数形式 | `report_batches`：`-subject` と `-db` が同じ batch loop を通る。1 回の検索で全形式を書き、`for_batch` の引数は全形式の和（`ReportedAsks::or`） | CLI の `run_inner` は 1 形式で、ライブラリは 1 回の検索で全形式を書く |
| HSP の subject | `FormatObserver::database_subjects`（`ReportedSubject`：OID、`saccver`、長さ）。`HspRecord::s_idx` は database の順序 ID（`gnl\|BL_ORD_ID\|n` の n） | engine の `Hit::s_idx` は報告の rank で、バッチごとに意味が変わる。ID は表形式の報告が拒否するときも検索を失敗させない（`library_subject`） |
| `-parse_deflines` | `read_inputs(&search, query, b"")`。query の id のスコープは各 program が batch を切る所で作る（`query_batch::QueryScopes`、線 RG の Q1c） | NCBI は batch ごとにスコープを空にする（outfmt 5 と `-subject` は空にしない）。データベースの配列は報告する batch のスコープに query の id を尋ねるだけ |
| 読み手 | `read_fasta` と `read_inputs` は defline を保持する（`with_defline`）。`-parse_deflines` で最初の語に範囲のある record は、archive と search strategy に NCBI と同じ Seq-hist alignment とともに書く（読み手がその record に印を付け、保持した defline から読む。line RG-XT U11 で拒否をやめた）。弱い id の family（version の有無、accession の有無）の subject record は、どの形式の検索でも NCBI の読み手と同じく読んで検索する（線 DBID の s7v。それまでは outfmt 11 以外を求める検索で拒否した）。一方に題が無い組だけは、NCBI が題を作る形式（outfmt 0〜5、13〜16、18）の出力で拒否する（`query_batch::SubjectFinds::resolve`、CLI と同じ場所） | 読むときに形式が分からない。archive は defline をそのまま書く |
| BLASTN のバッチ | `QueryBatchSizes::of_database`：全体の文字数（リストがあっても全体）で `CBatchSizeMixer` を始める | `run_in_pool` と同じ値 |
| archive | `ReportOutputs::finish_archive`：失敗と、どの archive にも載らなかったメッセージの error archive を CLI と同じく書く | `PrintErrorArchive` |

BLASTX の `-parse_deflines` は `-subject` でも使えるようにした（`blastx_record` が `RecordSource` を持ち越す）。LOSAT Web の records は id を持たないので、ブラウザの拒否は残る。2026-11-19（線 WQA の D7）：この拒否は外した。CLI は id の無い record も `-parse_deflines` で走らせ（それは option 無しで読んだ records だけ）、LOSAT Web は `losat_web2_register_inputs` で id を持った records を読む。5 program とも `-parse_deflines` の records は `api::input::read_search_inputs` のもの。

### 13.2 検証

- `examples/library_command_line.rs`：CLI と同じ引数を受け、`api::run` で検索し、report を stdout、警告と失敗を stderr に書く。
- `tests/db_search_fixtures.py check --library`：同じ manifest の全行を、その example で NCBI の固定バイトと比べる。5 program の 2,247 行で、差は 0（1 thread と 2 threads）。1,987 行は stdout、stderr が全バイト一致。CI の `fast output regressions` が毎回走らせる。
  - 終了コードは 0 か 0 以外かだけ比べる（`Error` は CLI のメッセージを持ち、終了コードを持たない）。
  - `library-input-error`（26 行）：query の読み取りエラーは検索の前に `Error::Input` になる。文言は CLI と同じで、エラーの前のバッチの報告は無い。
  - `library-skip`（23 行）：outfmt 13、14（side file を書く先が API に無い）。
  - LOSAT の拒否の行（211 行）は文言だけを比べる：`run` は書きながら進むので、CLI のように拒否の前のバイトを止めない。`run_collect` は何も返さない。
- `LOSAT/tests/library_api.rs`：7 検索で outfmt 6、0、7、5、11 と列の一覧を 1 回の検索で書いて CLI と比べ、全 HSP の型付きの値と列、outfmt 5 の統計、バッチに分けた結果と一括の結果の一致を確かめる。失敗の文言は CLI の stderr と同じ。

### 13.3 残りの拒否（PR `feature/library-api-refusals`）

| 項目 | 実装 |
|---|---|
| outfmt 13、14 | `run_to_file(search, inputs, outfmt, path, diagnostics)`：CLI の `-out path` と同じで、side file は `path` の隣に書く。メモリ上の報告には置き場が無いので、`run` と `run_collect` は NCBI の `Please provide a file name` のままにする。engine は `args.out` を見る（CLI と同じ経路。`path` は parser に `-out` として渡すので、名の長さの検査も CLI と同じ: `Search::writing_to`）。file は CLI が `-out` を開く所（subject を読んだ後、options の処理の前）で `ReportOutputs::open_out` が作る（線 RG E1w-2b）。BLASTX は `report_batches` が `FsSideFiles` を使う |
| BLASTN の `-window_masker_db` | API の `run_local` が `FileCounts` を渡す。ブラウザはホストの counts のまま |
| BLASTX の `-subject` で outfmt 11 | `report_batches` の archive の枝を `-subject` でも使う |
| error archive | `-subject` でも `finish_archive`（4 program の `run_local`）。CLI が書く error archive が欠けていた（`kaempty.gaps_fmt11`） |

検証：`examples/library_command_line.rs`（`library_database.rs` を `-subject` と `-out` に広げた）を CLI の代わりに既存の固定バイトの検査に渡す。

- `check_losat.py`（`-subject`、outfmt 0、5 から 17 まで、5 program）：1,907 行が全部一致。
- `db_search_fixtures.py check --library`：2,247 行で差は 0。2,010 行が全バイト一致、211 行が拒否の文言、26 行が読み取りエラー（§13.2）。`library-skip` は無くなった。
- `blastn_regression_fixtures.py`、`tblastx_regression_fixtures.py`：stdout と stderr の差は、example が持たない経路（`-query -`、`-subject` なしの NCBI のエラー、書き込み失敗の文言）だけ。終了コードは比べられない。
- `fast output regressions` は `check_losat.py` も API で走らせる。

### 13.4 `psiblast`（PR `feature/library-api-psiblast`）

`Program::Psiblast`。LOSAT の `psiblast` は第 1 ラウンド（PSSM の無い検索）で、blastp の engine を使う（`algorithm::psiblast`）。API の `run_local` は `PsiblastArgs::into_blastp_args` のあとで blastp の入口を呼ぶ。形式の拒否は要求された形式ごとに行う（`PsiblastArgs::check_outfmt`）。`-num_iterations` が 1 以外の round は線 RG の Q5 で開けた（round の driver が round ごとに 1 回の検索を呼び、`FormatObserver::round_begin` と `rounds_converged` を受けた `api::parts` が `HspRecord::round`、`Outcome::rounds`・`Batch::rounds`（`QueryRounds`: round ごとの統計と収束）、`QueryHits::rounds` にする）。バッチは 1 query ずつ（`psiblast_app.cpp:468`）。

検証：`db_search_fixtures.py check --library --program psiblast` の 83 行（64 行が全バイト一致、19 行が拒否の文言）と、`check_losat.py --programs psiblast` の 12 行が全部一致。`library_api.rs` は `-subject` と `-db` の検索を CLI と比べる。

線 RG の Q5 の検証：`library_api.rs` の round の case（`-subject` と `-db`、2 query の batch、`-query_loc` が飛ばす record の後の query）が、round 1 = `-num_iterations 1` の検索、round ごとの統計 = その round の pairwise の報告が印字する値、outfmt 7 の各行がその `# Iteration: N` の下にあることを見る。`db_search_fixtures.py check --library` は round の 242 行（234 行が全バイト一致、8 行が拒否の文言）を n1 と n4 で通す（残りの round の 92 行は PSSM の file の行で `library-skip`）。

線 PS の PS2 で CLI は ASCII の PSSM を、PS3 で ASN.1 の PSSM（`-out_pssm`）を書くようになった。線 RG の Q6a から API も PSSM の file を argv の名どおりに CLI と同じ書き手（`PssmFiles`、`RoundFiles`）で CLI と同じ所に書き、`describe` は 4 つの option を出す。`-save_each_pssm` の番号は NCBI の `CAutoOutputFileReset`（run に 1 回作る、blast_args.cpp:1304-1318）と同じく run の引数の物 `PssmVersions`（`PsiblastArgs::pssm_versions`）が持ち、`run_batches` は 1 つを全 batch に渡すので、1 query ずつの batch でも番号は run を通して続く。`run`・`run_collect` で format が 2 回の検索に分かれる呼び出し（`-num_descriptions`・`-num_alignments`）が PSSM の file を書くなら検索の前に断る。engine の record の入口は CLI の入口と同じ検査（`check_pssm_titles`、`check_pssm_files`）を `check_psiblast_pssm_files` で同じ所にする。`-in_pssm`（query が PSSM の file）は断ったまま（Q6b で `Inputs` が名で持つ形にする）。`db_search_fixtures.py check --library` と `check_losat.py --library` は `-in_pssm` の行だけを `library-skip` にする。Q6a の検証: `--library` 全 4,454 行 n1・n4 差 0（PSSM の出力の行 131 = 全 byte 一致 122・拒否の文言 9、`-in_pssm` の 287 行と rpsblast・rpstblastn の 207 行が `library-skip`）、`check_losat.py --library` 2,585 件差 0（skip 41）、`library_api.rs` の `the_pssm_files_are_the_command_lines`（`run_collect`・`run`・`run_to_file`・`run_batches` の file が CLI と同じ bytes、2 回の検索の断り、最初の batch の run の検査）。

線 RG の Q6b から PSSM の query（psiblast と tblastn の `-in_pssm`）も入力: `Inputs::pssm(path, &subject)`・`Inputs::pssm_database(path, db)` は `Inputs` に PSSM の file の名を持ち（query の record は無い）、`Search::command` は `-query` の代わりに `-in_pssm <path>` を CLI の parser に渡す（`-query_loc` との排他は parser の誤り、`-in_pssm` は `API_OWNED`、`-` と psiblast・tblastn 以外は `Error::Argv`）。file を読むのは engine の 1 か所（`check_options`）で、CLI の入口の PSSM の分岐は program ごとに 1 つの関数（blastp `search_pssm_query`、tblastn `search_pssm_query`）になり、record の入口（`run_local_formats`、`search_database`）も同じ所でそれを呼ぶ。engine は作った query の record を observer に渡し（`FormatObserver::pssm_query`）、`Parts::finish` がそれを query 0 にする（`Outcome::query_stats`・`rounds` は 1 つ、`run_batches` は 1 batch。NCBI は `-in_pssm` で query の batch を読まない）。`-parse_deflines` の record の入口は subject の record の id から scope を作り直す（`pssm_search::scope_of_subjects`; CLI は subject を読んだ scope に query を足す）。Web は自分の表を持つ（`records_refused_options`: tblastn は `-in_pssm` を PSW1 まで断る、adapter の `run` も engine を呼ぶ前に `refuse_browser_pssm_query`）。pylosat は `Pssm.from_file(path)` を query に取る。

### 13.5 `makeblastdb` と `blastdbcmd`（同じ PR）

| 項目 | 実装 |
|---|---|
| `run_makeblastdb(argv, input, output, diagnostics)` | CLI と同じ application start（`api::start`: usage report の文、`-logfile`、版の語は `output` へ、`-conffile`）の後、CLI の語をそのまま parser に渡し、`-dryrun` は設定の検査の後で終わり、`run_with` を呼ぶ。`input` は CLI の標準入力で、`-in -` か `-in` なしのときに読むので、メモリ上の FASTA から database を作れる。データベースの書き先は `-out` |
| `run_blastdbcmd(argv, input, output, diagnostics)` | NCBI の引数読み（`ncbi_app::args`）をそのまま使う `run_with`。`input` は CLI の標準入力（`-entry_batch -`、`-ipg_batch -`、`-taxidlist -`）、`output` は CLI の標準出力 |
| `run_dustmasker(argv, input, output, diagnostics)` | blastdbcmd と同じ殻（`ncbi_app`）の `dustmasker::run_with`。`input` は CLI の標準入力（`-in -` と `-in` なし）、`output` は CLI の標準出力。呼び出しごとに CLI と同じ application start を走らせる（`-logfile`・`-conffile`・`-dryrun`・版の語、線 RG の E1w-2） |
| `run_segmasker(argv, input, output, diagnostics)` | `run_dustmasker` と同じ殻の `segmasker::run_with`（線 RG の K2）。標準入力・出力・`-conffile`・`-dryrun` の扱いは `run_dustmasker` と同じ |
| `run_convert2blastmask(argv, input, output, diagnostics)` | `run_dustmasker` と同じ殻の `convert2blastmask::run_with`（線 RG の K3）。標準入力・出力・`-conffile`・`-dryrun` の扱いは `run_dustmasker` と同じ |
| 失敗 | `Error::Search` で、文言は CLI が標準エラーに書いたものそのまま（`diagnostics` にも書く）。`run_makeblastdb` の引数の誤りと断り（2026-11-23 から NCBI の読み手の誤り。それまでは clap の parser の拒否）は `Error::Argv`。`run_blastdbcmd`・`run_dustmasker`・`run_segmasker`・`run_convert2blastmask` は NCBI の引数読みの拒否も CLI と同じ usage と報告を書くので `Error::Search` |

CLI の `run_with` はもとから writer を取っていたので、`run_makeblastdb` と `run_blastdbcmd` を足した時は engine の変更は無かった。標準入力は 2026-11-13（線 RG の K1b）に共有の殻 `ncbi_app` の 1 か所（`files::Cin`）にし、CLI は process の stdin を、library は呼び手の reader を渡す。

検証：`dropin_corpus.py check` を example で走らせて、210 行のうち 191 行が一致（`makeblastdb` と `blastdbcmd` の行を含む）。残り 19 行は example が持たない経路（標準入力の query、`-version`、`-help`）で、API の差ではない。`library_api.rs` はメモリ上の FASTA から database を作り、`-info` と `-entry all` を CLI と比べ、同じ database を検索する。

### 13.6 `pylosat`（PR `feature/pylosat-database`）

binding は API が持つものを Python の形にするだけで、engine の変更は無い。

- `Database(name)`：`Search.run`、`Search.batches` の subject の位置に置く。`-db` と同じように名前を解決する（`BLASTDB`、`.ncbirc`）。`Hsp.s_idx` はデータベースの ordinal id で、バッチをまたいで同じ。
- `Search.run_to_file(query, subject, outfmt=, path=)`：`run_to_file`。outfmt 13、14 の side file は `path` の隣に書く。`python/tests` は CLI の `-out` と全ファイルを比べる。
- `"psiblast"` が `PROGRAMS` に入り、`_options.pyi` に `PsiblastOptions` が増えた。
- `makeblastdb(*words, input=b"")`、`blastdbcmd(*words)`：`ToolOutput`（`bytes`、`text`、`diagnostics`）を返す。失敗は `SearchError`、引数の誤りは `ArgumentError`。

### 13.7 残ること
- ~~`-db` のバッチごとの再利用：`run_batches` はバッチごとにデータベースを開き直す（§11.3 の測定の続き）。taxonomy データベースについて NCBI が 1 回だけ書くメッセージも、読むバッチごとに出る。~~ 線 LIB-SESSION PR A（#2431）で解決した：1 回の呼び出しはデータベースを 1 度だけ開き、taxonomy データベースを開くときのメッセージも 1 回だけ出る。`taxdb.btd` が `taxdb.bti` より短いときの LOSAT の警告も 1 回だけ出る。

## 14. 公開の準備（2026-11-06）

保守者の決定（2026-11-06）：「推奨通りに進めましょう」。公開（§10.1 の段階 4）の前に次の 3 つをこの順で行う。記録は `losat-baselines/library-20261031/`（DECISIONS 7、8）。

| 段 | 内容 | 始める時 |
|---|---|---|
| P-S1 | crate の外から安全に呼べる `pub fn` が範囲外を読まないようにする（`#[doc(hidden)]` は呼び出しを止めない）。可視性を狭めるのが先で、テストが呼ぶ物は検査つきの `pub` と検査なしの `pub(crate)` に分ける | すぐ |
| P-CI1 | 公開面の差分検査を CI に（§14.1） | すぐ |
| P-R1 | crate 名を `losat` に（LIB-3、§4.1）。済み（§14.2） | P-S1 と P-CI1 の後 |
| P-V1〜P-V5 | `#[doc(hidden)] pub` の top-level module を段ごとに `pub(crate)` にし、外の crate が名指す物は狭い隠した façade 1 つに集める（保守者の決定 2026-11-07「すべて推奨通り」、DECISIONS 13）。P-V1 = 外の利用者の無い `sequence`、`seqid`、`web_api`（ABI v1 の export は同じ）。P-V2 = `tests/unit/**` を crate の中の試験へ。P-V3 = binary の本体（`main.rs`）を引数の無い関数 `main_entry`（定義は `cli/main_entry.rs`）へ移し、crate 直下で隠して再公開（`main.rs` は `LOSAT::main_entry()` を呼ぶだけで、隠した module を名指さない）。これは adapter 用の façade の外に残る隠した項目で、façade は adapter だけのもの（DECISIONS 13）。P-V3b = `common`、`stats`、`core`、`writedb`、`blastdbcmd` を `pub(crate)` に（P-V3 の後は crate の外に利用者がいない）と、それで見えた dead code の削除。P-V4 = adapter（web/adapter）は engine を `api` と隠した façade `web_adapter` 1 つ（`src/web_adapter.rs`、項目を 1 つずつ再公開）だけで名指す。`web/adapter/tests/engine_boundary.rs` が、ほかの名指しが無いこと、façade に glob と module が無いこと、façade の項目がみな adapter に使われていることを見る（DECISIONS 13 の 2 点目）。P-V5 = 残りの `algorithm`、`blastinput`、`cli`、`config`、`report`、`utils`、`seqdb` と `api::local_blast` を `pub(crate)` に。`LOSAT/tests` の試験は、binary と比べる物を `api` を通す形に書き直し、`api` に無い engine の項目を試す物を crate の中（`#[cfg(test)]`）へ移した（両方を試す物は assertion ごとに分けた）。それで見えた dead code は P-V3b と同じ規則で削除した（約 7,100 行）。crate の外から名指せるのは `api`、隠した `web_adapter`（adapter 用）と `main_entry`（binary 用）だけで、compiler がそれを守る。P-V5b = P-V5 が crate の中に残した物: private item の rustdoc の警告 49 件を直し（CI の rust lint に `--document-private-items` の段を足す workflow の変更は別の PR）、`seqid` の試験専用の読み手（`DeflineSet::first_taxid` ほか）を消して台帳の試験を出荷の形（`ParsedSubject`、`TabularTaxonomy`、tabular の writer）で回し、BLASTX `search_core` の `diagnostics: bool`（試験だけが立てた）を畳み、blastp の block 探索が file か標準出力の sink を含む複数 output を断る理由を試験にした | P-S1 の後 |

### 14.1 公開面の検査（P-CI1、PR `ci/lib-public-api`）

| 項目 | 実装 |
|---|---|
| 一覧 | `LOSAT/tests/public_api.txt`：cargo-public-api 0.52.0 の `--simplified`（blanket impl を除く。auto trait と derive の impl は残す：無くなると呼び出し側が壊れる）。`LOSAT/tests/check_public_api.py check` が一致を見る。意図した変更は `update` で書き直し、同じ PR で commit する |
| CI | `ci.yml` の `public api`。必須の `rust` が待つ job に入れた。失敗すると新しい一覧を artifact `public-api` に置き、差分を job summary に書く |
| semver | `semver checks (report)`：PR の base の commit と cargo-semver-checks 0.51.0 で比べ、結果を job summary と warning に書く。報告だけで、PR は止めない。PR ごとに crates.io の版を取得して build することはしない（Owner 2026-12-30。同じ日の #2511 で入れた、公開した版を基準にした必須の job をやめた）。取得は crates.io の download 数にも入る。公開した版の API を壊す変更は次の 0.x の版でだけ出せる。`public_api.txt` の変わった行と消えた行を review で見る（公開した版の一覧は `git show v<版>:LOSAT/tests/public_api.txt`）。公開した版の Cargo の feature を消すこと（一覧に出ない）と、`#[non_exhaustive]` の無い enum に variant を足すこと（足した行にだけ出る）も壊す変更 |
| toolchain | 両方 `nightly-2026-05-24`。cargo-public-api は stable を `nightly` に切り替え、rustdoc JSON の形式 57 だけを読む（形式 57 を書くのは 2025-11-22〜2026-06-23 の nightly）。cargo-semver-checks 0.51 は形式 57、60、61 を読み、1.92.0 の形式 56 は読めない。版の組は script と `ci.yml` の 2 か所にあり、`test_check_public_api.py` が一致を見る。script は何も入れない（無ければ入れ方を示して終わる） |

見つかったこと：`api` が再公開する `FastaRecord` は、定義が `#[doc(hidden)]` の `blastinput` にあるため、rustdoc（HTML と JSON）から型ごと消える（`#[doc(inline)]` を付けても戻らない、2026-11-06 に確認）。一覧には `pub use LOSAT::api::FastaRecord` の 1 行だけで、`read_fasta` と `read_inputs` の型には `crate::blastinput::fasta_reader::FastaRecord` が出る。docs.rs では入力の型の説明が出ず、2 つの検査もその型の変更を見ない。P-D1（PR `fix/lib-fastarecord-docs`）で直した：定義（struct と `new`、`seq`、`title`）を crate 直下の private module `record` に移し、`api` と `blastinput::fasta_reader` の両方から再公開する。rustdoc は private module の項目の再公開を inline するので、`api::FastaRecord` の頁と一覧の行（4 つの field、3 つの method、derive と auto trait の impl）ができ、`read_fasta` と `read_inputs` の型は `LOSAT::api::FastaRecord` になる。engine の method（`#[doc(hidden)]` の impl）と `RecordSource` は隠しモジュールの `fasta_reader` に残る。`api` に定義して `blastinput` が import する形は、下位の module が `api` に依存するので取らなかった。

### 14.2 crate 名 `losat`（P-R1、PR `chore/lib-crate-name-losat`）

| 項目 | 実装 |
|---|---|
| 名前 | package と library crate が `losat`（`use losat::api`、依存の key は `losat = { path = ".../LOSAT" }`）。directory `LOSAT/`、実行ファイル `losat`、製品名、`LOSAT_*` の変数、release の archive の名前（`LOSAT-<版>-<triple>`）と SBOM の名前は変えない |
| 名前を照合する検査 | adapter の `engine_boundary.rs`、pylosat の `test_boundary.py`、`check_fp_contract.py`（demangle した symbol 名は crate 名で始まる）が新しい名前を読む。古い名前のままだと、前の 2 つは何も見ずに通り、最後の 1 つは失敗する |
| reactor の file | ABI v1 の WASI reactor（cdylib）の build 物は `release/losat.wasm` で、WASI の command と同じ名前。command を作る WASI の build はみな `--bin losat` を付ける（付けないと Cargo が両方を同じ path に置き、"output filename collision" の警告で片方が上書きされる）。`build_wasi_artifacts.py` が公開する名前（`losat-<kind>.wasm`）は変わらない。gbdraw Web の build 手順は `LOSAT.wasm` を写すので、gbdraw が LOSAT を更新するときに直す（2026-12-29 から library の crate は rlib だけ: reactor は `python3 LOSAT/tests/build_wasi_artifacts.py --kind serial-reactor …` で作る） |
| 版の道具 | v0.2.0 の contract・workflow・`prepare_release_candidate_v020.py` は同じ commit の crate 名に従う（`losat-0.2.0.crate`、crate の root は contract の file 名から）。v0.1.0 の道具は v0.1.0 の commit を作るので `LOSAT-0.1.0.crate` のまま |
| メタデータ | `[package.metadata.docs.rs]`（Linux x86-64、既定 feature）、死んだ `exclude` の `/matrix` を削除、`rust-version` はそのまま。crate 名のためだけだった `[lints.rust] non_snake_case = "allow"` を削除（隠していた 1 件、分割代入の局所名を直した） |
| 確認（2026-11-13） | `cargo publish --dry-run --locked` 成功：659 file、25.7 MiB、圧縮 6.3 MiB（6,571,648 B、crates.io の上限 10 MB の内）。`cargo doc --no-deps` の crate の頁は module `api` だけ。release の binary は dev と出力・help の文字が同じ（`.text` は fat LTO の symbol 名の違いで +512 B、関数 5 つの大きさが違う）。`cargo publish --dry-run` の段は最初の公開（版 0.3.0、保守者）の release workflow に置く。v0.2.0 の workflow には足さない（v0.2.0 は crates.io に出さない） |

## 15. npm の package `losat`（LIB-4、P-N1、2026-11-14）

記録は `losat-baselines/library-20261031/`（DECISIONS 27）。§4.2 の「アプリが使う層と同じものを package にし、重複させない」をこの形にした。

| 項目 | 形 |
|---|---|
| 置き場 | npm workspaces `web/package.json`（`packages/losat` と `app`）、lock は `web/package-lock.json` 1 つ。アプリは `"losat": "0.2.0"` で workspace の link を使い、package の source を import する |
| 中身 | `web/packages/losat/src`：§4.2 の表の host（`infra/reactor`、`infra/engine-worker`、`ports/engine.ts`）と、host が使う ports（inflate、input-check、scan、run-output）、run output の writer と receiver、`sha256Hex`。domain は host が要る部分だけ（program の id と入力の種類、record の key と scan の型、出力形式、`describe` の解決済み既定値、入力を指す option 名、counts file の型）。form の表はアプリに残る |
| 層 | package も `domain` → `ports` → `infra`（web/AGENTS.md 規則 5）。アプリの `domain` は `losat/domain` だけ、`ports`・`application`・`ui` は `losat/domain` と `losat/ports`、`losat`（package の infra）は `infra` と composition root だけが import する |
| 入口 | `losat`（すべて）、`losat/domain`、`losat/ports`。内部（instance-use、protocol、thread host、memory keeper、runtime、warm-up）は出さない |
| build（P-N1 の PR b） | `npm run build -w losat`（`LOSAT_WEB_REACTORS` が要る）が `dist/` を作る: tsc の JS と型（相対 import は `.js`、worker の URL も `.js`）、Engine worker の試験用の旗 `__LOSAT_TEST_HOOKS__` を `false` に（アプリの build の define と同じ。識別子だけを構文木で置き換える）、2 つの reactor（読み込みとガードは `build/reactors.ts`、アプリの build と同じ関数）と同一性の記録 `reactors/artifacts.json`、URL と digest の `losat/reactors`（`ENGINE_ASSETS`）、`abi.json`（package・engine の版と、serial reactor が返す `losat_web2_abi_version`）、公開用の `package.json`、README、LICENSE。版は `LOSAT/Cargo.toml` と同じでなければ build が止まる |
| 関門 | web.yml の `v-abi` job: package を build して試験（`npm pack --dry-run` の中身が src の module ごとの JS と型・reactor・記録・README・LICENSE だけ、公開用の manifest、試験用の旗が残らない、ABI の表、reactor の digest、README の例が NCBI の凍結 bytes と同じ）、その `dist/reactors` で V-ABI quick、`npm pack` の tarball を artifact `npm-package`（7 日）に。`npm publish` は保守者（`dist/` で、または artifact の tarball で） |

## 16. query の reader の誤りは、その record の batch で（線 WQA の D10、2026-11-19）

CLI は query を batch ごとに読む（`CBlastInput::GetNextSeqBatch`、`blast_input.cpp:140-152`）。reader が読めない query record は、その前の batch の報告を書いたあと、その record を読む batch で run を終える。`read_inputs` は全部を先に読み、最初の報告の前に失敗していた。LOSAT Web も同じで、入力のカードが run の前に断っていた（DECISIONS 15：CLI と同じに始まり、同じに終わる）。

| 項目 | 形 |
|---|---|
| 読む | `read_input_records(search, query, subject)` が `InputRecords { query, query_end, subject }` を返す。`query_end: QueryEnd` は `Input`（入力の終わり）、`BlankLines`（空行と comment 行だけ。NCBI の eEOF で batch が終わり、何も無ければ最初の batch に query が無く `Empty CBlastQueryVector`）、`Error(QueryError)`（reader の誤り。CLI の文言と、その record について reader がそれまでに書いた警告）。subject の誤りはここで失敗する（CLI は最初の query の前に subject を全部読む）。`read_inputs` は形を変えず、`Error` のときは従来どおり `Error::Input` |
| 検索 | `Inputs::query_end(&end)`（`InputRecords::inputs`、`database`）。`run` と `run_batches` は records の後にその終わりを置き、CLI の batch と同じ所で誤りを返す。各 program の `run_local` は query の次に `query_end` を取り（`run_local(args, query, query_end, subject, outputs)`、blastp は subject の後にラベル 2 つ）、`QueryReading` に渡す。BLASTX の batch の繰り返しは、その batch で誤りを上げる |
| CLI | CLI の読み方（`fasta_reader::read_queries`、`QueryReading`）は変えない。確認（2026-11-20）：`check_losat.py --only pd.` の 131 行と、`fasta_input_fixtures.py check` の読み手の誤りの行（`_bad`、`title_`、`after_error`、`hyphen_first_only`、`semicolon_short`）395 行が NCBI の凍結出力と同じ |
| 例 | `examples/library_command_line` は `read_input_records` で読み、query の読み手の誤りで CLI と同じ所で終わる |
| LOSAT Web | adapter の `register` と `register_inputs` が `read_query_records` で読み、終わりを handle に持たせて run に渡す。scan は reader の誤りで止まり、`reader_error`（offset と文言）を返す（docs/web/abi_v2.md §4、§9） |
| Seq-id の scope（review M3、2026-11-20） | `-parse_deflines` の `QueryScopes` は reader が渡した batch だけから作る。誤りで終わる batch は渡されないので、その batch の同じ id は数えず、run は reader の誤りで終わる（CLI と同じ）。BLASTX の `run_local` は outfmt 5、13 から 16 のときだけ事前の読み（`scan_xml_queries`、CLI の `scan_query_stream` と同じ形）で scope を作り、それ以外は batch ごとに足す（以前は `-subject` で全 record から作り、outfmt 6 でも最初の batch の前に断っていた。CLI は最初の batch の行を書いてから断る）。`run_batches` は各 batch をその呼び出しの前に run の scope（`QueryScopeSpan::Run`）に足し、前の batch の query と同じ id があれば断り（`ScopeRefusal`）を呼び出しの引数（`scope_refusal`）で渡す。呼び出しの program はその batch を足すところで、CLI がその batch を足すところと同じ形でそれを出す（line WQA D10 round 5、2026-11-20。round 4 は BLASTN と BLASTX では検索の後に足し、BLASTP、TBLASTN、PSIBLAST、TBLASTX では CLI の batch の読みで先に断りの batch を知っていた）。失敗した batch で `run_batches` は終わるので、NCBI が失敗させる batch の後の batch は足されない（review M-b、2026-11-20）。同じ id の断りは、どの program でも NCBI の batch の誤りと同じ形でその batch で run を止める：前の batch の report を書いてから断る（最初の batch なら prolog だけ。TBLASTX の断りについての Owner の決定 Q-X2c、2026-11-16 と同じ形）。そのため前の batch の検索での NCBI の誤り（psiblast の Karlin-Altschul parameter の無い query、`-searchsp` に対して短すぎる subject の平均長）が先に出る（line WQA D10 round 4、2026-11-20。以前は BLASTP、TBLASTN、PSIBLAST と BLASTX の XML の事前の読みが最初の batch の前に断り、TBLASTX と BLASTN の XML と JSON は前の batch の report を書かなかった）。`run_batches` は断りの batch の前の batch を順に返し、その batch で止まる。断りの batch は 6 program、CLI と library で一つの形で止まる（`query_batch::refused_batch_error`、line WQA D10 round 5、review 3 の M1）：その batch の reader の message の後、set-up の前の検査（query splitter の環境、文字の無い query の batch など）の後で、`-export_search_strategy` ならその batch の request を書かずに断る（NCBI の request は繰り返しの id に前の record の文字を持つ。batch が一つならファイルは空）。そうでなければ、その batch で scope に初めて出る id の record だけを set-up し、その set-up が NCBI の誤り（`-searchsp` に対する subject の平均長、database の最初の読み）を出せばその誤り、そうでなければ断る（検索の前）。batch は NCBI の batch と同じ（line WQA D10 round 6、2026-11-20、review 4 の M1）：NCBI の reader は record を scope のその id の長さで batch に数える（`CBlastInput::GetNextSeqBatch` の `sequence::GetLength`）ので、繰り返しの record は最初の record の長さで数えられる。LOSAT も batch を切るすべての所（`read_batches`、BLASTN と TBLASTX の loop、TBLASTX の pipe の plan、`api::Batches`、BLASTX の stream と library の reader）で一つの数え方（`query_batch::BatchCount`、scope は batch ごとに空になるが `-subject` と outfmt 5 では run のもの。`-query_loc` が飛ばす record も scope に入り何も足さない）を使う（NCBI BLAST+ 2.17.0 の probe `r6/probe`：`chainB50`、`chainB5`、`run55`、`skip2`）。そのため set-up は NCBI の batch のもので、scope に初めて出る id の record（`Meets::New`）は自分の文字で、繰り返し（`Meets::Repeat`）は前の record の文字で読まれる。LOSAT は前者だけを set-up し、それに valid な context があれば NCBI の set-up も valid で同じ誤りを出す（round 5 の条件、断る record が batch の最後、batch が入力とともに終わる、前に valid な record、は要らない）。断るのは NCBI に従えない batch だけ：他の形で scope に会う record（`Meets::Other`：NCBI は `FindBestChoice` で選ぶ。review 4 の `oth1` では自分の長さで数えた）、二つの record に会う繰り返し（`Repeat{first: None}`）、BLASTN の前の record より長い繰り返し（NCBI は `CSeqVector_CI: cannot locate segment`）、自分の文字の record に valid な context の無い batch（NCBI は前の record の文字で set-up するが LOSAT はそれを持たない。`X` だけの最初の `q1` では NCBI はその batch を検索せず exit 0）。set-up の誤りは subject の平均長と、database の最初の読み（空の database、開けない配列ファイル。`common::database::sequence_file_read_error`、検索の最初の読みと同じ volume の open。review 4 の M2：`arch_sprot_nopsq`、`arch_tbn_snucl_nonsq` で blastp、blastx、blastn も NCBI の `Database memory map file error`）。BLASTX の scope も `-query_loc` が飛ばす record を読んだ順に持つ（`input::scope_records`。以前は検索する record だけで、飛ばされた `q1` の後の `q1` を自分の文字で検索していた。NCBI は exit 3）。NCBI が分ける batch（BLASTP、BLASTN の chunk）と rpsblast、RPSTBLASTN、PSIBLAST も断る。BLASTX の XML の事前の読み（`blast_xml::scan_queries`、CLI と `run_local` の一つの道）は断りの batch で読みを止め、断りをその batch まで `QueryScopes` に持つ。どれも各 program の CLI の outfmt 6 と同じ |
| 試験 | `api/reader_end_tests.rs`：5 program で、2 番目の batch にある誤りの報告と誤りが CLI と一致すること（そのままと、`-parse_deflines`、`-query_loc 10-200` で。`run_batches` の行数と誤りも）、`run_batches` の終わり、comment 行だけの query。`-parse_deflines` の同じ id（同じ batch と最初の batch）を、誤りなしと誤りの batch の中とで、outfmt 6 と 5 の `run` と `run_batches` が CLI と一致すること。NCBI が失敗させる batch の同じ id（BLASTP、TBLASTN、TBLASTX の文字の無い 2 番目の `q1`、TBLASTX の短い query だけの batch、PSIBLAST の 2 つの query の batch）と、TBLASTX の断りの batch までの検索（subject の平均長の誤りが先）も（review M-b）。前の batch の検索での NCBI の誤りが後の batch の断りより先に出ること（PSIBLAST の `X` だけの query、BLASTP と BLASTX の XML の subject の平均長。NCBI BLAST+ 2.17.0 の出力と、`run`、`run_batches`）と、断りの前の batch の report（PSIBLAST、TBLASTX）も（line WQA D10 round 4）。CLI の行：`db.pd.q1c.*.dup2.b1.5` などの断りの行の stdout は、断りの batch で NCBI の reader が止まる近い入力の NCBI の出力（`ncbi-near:`、`db.pd.q1c.*.dup2stop.*`）、`db.ps.q1c.kastop.subj.6`、`db.pd.q1c.bp.avgstop.subj.6`、`db.pd.q1c.bx.avgstop.subj.5`。断りの batch の一つの形（line WQA D10 round 5）：`the_batch_of_a_repeated_id_stops_at_one_point_in_every_program`（5 program で同じ batch の `q1`、`q2`、`q1` と `-searchsp 1000` に短すぎる subject で、CLI、`run`、`run_batches` が NCBI の誤り。BLASTX の `N` だけの最初の `q1` は断り）、`query_batch` の単体試験（`Meets`、`ScopeRefusal::setup_records`、`refused_batch_error`、`with_refusal`）、CLI と library の行 `db.pd.q1c.*.avgdup.*`、`.avglong.*`、`.kadup.*`、`db.pd.q1c.bp.avgdup2.subj.6`、NCBI の batch の数え方の行 `db.pd.q1c.{bp,tn,bx,tx,bn}.avgearly.subj.6` と `db.pd.q1c.{bp,bn}.avgearly.b500.subj.6`（NCBI の誤り）、`db.pd.q1c.bp.avgmid.subj.6`（断り）、round 6 の行 `db.pd.q1c.{bp,tn,bx,bn,tx}.g2a.subj.6`（NCBI の最初の batch の断り）、`.g2b.subj.6`（NCBI の reader の誤り）、`.avgmid.one.subj.6`（NCBI の set-up の誤り）、`.nosq.{6,11}`（配列ファイルの無い database：NCBI の誤り）、`query_batch` の単体試験 `ncbis_reader_counts_a_repeat_by_its_first_records_letters`、BLASTX の `scope_records` の順、`tests/fixtures/strategy/cases.tsv` の `*.sub.pd.dup.*` と `*.sub.order.xmlmatrix.dupid.b3.f16`（`near:` の行：断りの batch の request を書かず、strategy ファイルと stdout が NCBI の近い入力のもの） |

## 17. 引数の誤りは NCBI の読み手のもの（線 RG の K4i-2b、2026-11-23）

10 の program（blastn、blastp、blastx、tblastn、tblastx、psiblast、rpsblast、rpstblastn、makeblastdb、rpsbproc）の引数を、CLI・library・LOSAT Web（ABI v2）が同じ NCBI の引数の読み手で読む（RG DECISIONS K4i-2、K4i-2b-1、K4i-2b-2。Owner-delegated、常設の指示 2026-09-29、2026-10-07 に再掲）。

| 項目 | 形 |
|---|---|
| 引数の誤り | `Error::Argv`（Python は `ArgumentError`）。`message()` は CLI が標準エラーに書くものそのまま（`cli.stderr == [error.message(), b"\n"]`）：NCBI の短い usage、`=` 72 個の行、空行、`Error: <message>` と `Error:  <message>`（2 つ目は NCBI の `(CArgException::eX) ` を除く。PD-LOSAT-CLI-NONSEARCH-DIFFERENCES 例外 12）。`-logfile` のある呼び出しでは CLI と同じく usage、`Error in command-line arguments. See error logs for more details.`、`=` の行が誤りで、2 つの post は `-logfile` の file に書く。`validate` は file を開かないので、`-logfile` の無い CLI の形（post を含む）を返す（K4i-2b round 2）。CLI の終了状態は 1（clap の時は 2） |
| 断り | LOSAT が走らせない NCBI の option は、NCBI の読み手が命令行を受け取った後で `the NCBI BLAST+ option -NAME is not supported by LOSAT's PROGRAM`（理由があれば ` (why)`）。`Error::Argv` で、文は `Error: ` を除いたもの |
| `describe` | choices は NCBI の引数の表（flag に choices は無い）、既定値は NCBI の XML の `<default>`（`-evalue` は既定なし。NCBI の説明文が `Default = 10` と書く）、`-template_type`・`-template_length` の choices は describe から。help・takes_value・引数の一覧と順も NCBI の引数の表から（K4i-3a、2026-11-24。help は NCBI の説明文、順は `-help` の usage 行の順） |
| Web | ABI v2 の検証の文は CLI の標準エラーの bytes（usage、`=` 72 個の行、post）か断りの文。form は post が挙げる欄に印を付ける。ABI v1（凍結）は自分の parser と文言のまま |

## 18. 次に足す 8 項目（提案文書「LOSAT ライブラリ機能ガイド」の審査、2026-12-24）

保守者が 2026-12-24 に示した提案文書「LOSAT ライブラリ機能ガイド」（リポジトリの外。現行機能の説明と 18 件の提案）を、pylosat 0.2.0 と dev `465cd23b69` で審査した。記録は `losat-baselines/api-guide-review-20261224/`（審査と実測）と `losat-baselines/library-20261031/API/`（項目ごとの作業）。

### 18.1 保守者の決定（2026-12-24）

15:47 の審査の報告の 3 つの問いに 15:54 JST に、15:58 に出して 16:02 の報告で繰り返した 1 つの問いに 16:02 JST に、保守者はどちらも「すべて推奨通り」と答えた。

| 問い | 決定 | 取らなかった案 |
|---|---|---|
| ライブラリに足す範囲（15:54） | 「やる」の 7 件をライブラリ化の作業線（LIB）の次の仕事にし、「測ってから」は測定だけ行う。「測ってから」は `open` セッションと、DB の情報を項目で返すこと | 18 件をそのまま計画にする。今は足さない |
| 解析層（15:54） | 今は作らず、現行機能でできる手順（相互最上位、上位対象、被覆）を manual に載せる | Rust の別 crate で作り、pylosat と Web の両方から呼ぶ。`pylosat.results` にする |
| 文書の行き先（15:54） | 現行の部分は manual（[`docs/manual/src/libraries/python.md`](manual/src/libraries/python.md)）へ、提案の部分はこの計画書へ分ける | 1 文書のまま置く |
| DB の解決（16:02） | 検索が実際に使う DB の構成（論理 DB 名、ボリューム、必要なファイルと不足）を返す機能を「やる」の 8 件目にし、計画書に入れる（§18.2 の項目 5）。15:54 には「DB の情報を項目で返す」として「測ってから」にあったが、測って決まることが無い。返す値は §18.2 の項目 5。保守者の文の「必要なファイルと不足」の一覧は NCBI に対応物が無いので、返すかを保守者に問う（項目 5。2026-12-26 注: 答えは返さない） | 15:54 の決定のまま、今は作らない |

決定の記録は [`OWNER_DECISIONS.d/2324.md`](decisions/OWNER_DECISIONS.d/2324.md)。

これで「やる」は 8 件（§18.2）、「測ってから」は §18.4 の 2 件になる（2 件目は審査の見解から足した測定）。始めないもの：解析層と `pylosat.results`（今は作らない）、ハッシュを持つ実行記録（「やる」に無い）、`open` セッションの API（測定だけ）。（2026-12-25 注: セッションは §19 に移した。測定だけでなく作る）

### 18.2 8 項目（小さい順）と受け入れ条件

どの項目にも次が掛かる。

- engine（`LOSAT/`）に足す物は NCBI の出典を持ち（ルートの `AGENTS.md` 規則 1）、`LOSAT/tests/public_api.txt` を同じ PR で直す（§14.1）。
- binding（`python/`）は `losat::api` の値と報告をそのまま渡す（[`PD-LOSAT-PYTHON-BINDING-BOUNDARY`](product_decisions/PD-LOSAT-PYTHON-BINDING-BOUNDARY.md) の不変条件 3.1〜3.3）。足りない値は `losat::api` に足し、binding では作らない。
- engine を変える項目は、CLI の出力が変わらず、dev にある経路（CLI と、新しい値を求めない library の呼び出し）の時間とメモリが dev を上回らない。新しい値を求めた呼び出しの増分は PR に数字で書く。
- `python/tests` は同じ commit の `losat` の実行と比べる（§12.3）。

NCBI の行番号は固定した tree（NCBI BLAST+ 2.17.0、`598d8ae6`）のもの。

| # | 項目 | 置き場 | NCBI の対応物 | 受け入れ条件 |
|---|---|---|---|---|
| 1 | 対象ごとの値 | engine。`LOSAT/src/report/subject_scores.rs` の `SubjectScores`（Max Score、Total Score、Query Cover、E value、Per. Ident）が既に 1 つの producer で、LOSAT Web は `FormatObserver::subject_scores` から受け取っている。それを `SubjectHits` に載せる | 0 形式の説明表の行（`CAlignFormatUtil::GetSeqAlignSetCalcParams`、`align_format_util.cpp:4247-4316`；`x_GetScoreInfoForTable`、`showdefline.cpp:1518-1560`） | `-sorthits` を付けた 0 形式の説明表の値、LOSAT Web が受け取る値（ABI v2 の stream 15）と一致する。Query Cover は説明表の規則の値（丸めた値が 100 を超えるときは 99）で、`qcovs` と同じ被覆を表す。`qcovs` と違う値になる場合は試験で固定し、API の文書に書く |
| 2 | 例外が、失敗の前に書かれた物を持つ（検索とツール） | binding。engine は呼び出し側の出力先に書くので（`run` の報告と診断、`run_blastdbcmd` などの標準出力と標準エラー）、失敗の前に書いた分は出力先に残る。pylosat はそれを捨て、例外は `message_bytes` だけを持つ。報告つきの `Search.run` が呼ぶ `run_collect` は失敗で `Error` だけを返すので、binding が `run` を使うか engine の返す物を足すかは項目の中で決める | コマンドラインが終了までに標準出力と標準エラーに書く物。`blastdbcmd -entry_batch` は無い ID が 1 件あっても、見つかった記録を書いて終了状態 1 で終わる（2.17.0 で確認）。検索は前の batch の報告を書いてから誤りで終わる（§16） | 例外が持つ診断が、Rust の `run` が書く診断と一致する。例外が持つ出力と診断の byte が、同じ commit の `losat` が終了までに標準出力と標準エラーに書いた byte と一致する（検索とツール）。成功の返り値とは別の属性で、完全な報告としては返さない |
| 3 | 読込済みレコード `search.read` | binding（engine には record の報告の id を足す）。Rust には `read_fasta`、`read_inputs`、`read_input_records` がある（§11.1、§16）。提案の事前検査 `check` はここに入れる：同じ読み手の警告と誤りを、検索の前に record ごとに受け取る | 入力の読み手（`CBlastInput`、`CBlastFastaInputSource`） | 読んだ records を渡した検索の出力が、`Sequences` を渡した検索とバイト一致する。読み手の警告と誤りが、同じ入力の検索のものと同じ。使い回しの規則は Rust の API のまま（`-parse_deflines` の検索は `read_inputs` の 1 組の records だけを受け取る、§11.1）。record の id は報告が書く id（`api::Id`）で、binding では作らない（2027-01-01 注: 使い回しの規則は engine が確かめる。`read_input_records` の records は読んだ時のプログラム、`-parse_deflines`、`-parse_deflines` の時は query の `-strand` を持ち、違う検索は `ArgumentError` になる。別々に読んだ query と subject も渡せる。ただし `-parse_deflines` で query と同じ id の中身の違う subject がある時は、1 回で読んだ 1 組だけが検索でき、別々に読んだ物は `SearchError` になる） |
| 4 | `run_into` | binding。Rust の `run` は報告を呼び出し側の `Write` に書く。提案の `report` は `run_into` に `io.BytesIO` を渡すのと同じなので足さない | コマンドラインの `-out` の stream | 出力先に渡した byte を連結すると、`run` の報告、CLI の `-out` とバイト一致する。出力先の例外は元の例外のまま戻り、出力先がそこまでに受け取った byte 数が分かる（その例外に付ける属性。形は項目の中で決める。項目 2 の属性は失敗までの出力の byte で、出力先に渡した物を二重に持たない）。報告の全体をメモリに持たない（大きな報告のピーク RSS を `run` と比べて PR に書く）。outfmt 13、14 は副ファイルを書くので `run_to_file` のまま（2026-12-31 注: 属性は `bytes_written`（int）で、出力先の例外にも検索の例外（`LosatError`）にも付ける。出力先の例外のクラスがこの属性を受け付けない時は付かない。検索が自分で失敗した後に出力先も失敗した時は、戻るのは出力先の例外で、検索の例外はその `__context__` に入る） |
| 5 | DB の解決（検索が実際に使う DB の構成） | engine。検索が DB を開く経路そのもの（`open_search_database`（`SeqDb::open_search_in`：別名の解決、volume を開く、LMDB の名前の検査）、`restrict_database`（ID リスト、分類の絞り込み、DB のマスク）と、formatter の所で各名前を開き直す `open_names_at_formatter`）を、検索をせずに走らせ、開いた DB の値を返す。program が配列の種類を、option が開く副 file を決めるので `Search` に付ける（ガイド 02 章の `search.resolve` の理由）。返す値は、探す道、論理 DB 名、配列の種類、volume と別名の file、ある file、開く時の警告。volume、別名、file の値は `blastdbcmd` の producer が既に持つ（`SeqDb::search_path`、`volume_and_alias_paths`、`-metadata` の `files`）。不足は検索自身の誤り（同じ文、同じ種類）で返し、別の検査を作らない。保守者が 16:02 に選んだ文は「必要なファイルと不足」も返すとした。NCBI は volume と別名の file の一覧（`FindVolumePaths`）は作るが、必要な file の一覧も不足の一覧も作らず、最初に開けなかった所で誤りにする。LOSAT には、検索が確かめるか開く file の一覧が既にある（`SeqDb::read_paths` と `DbUse`、LOSAT Web の `web_adapter::search_database_read_files`。ある無しにかかわらず）。これは `-logfile` に検索が読む file を指させないためと、LOSAT Web が file を渡すための物で、NCBI に対応物が無い（`LOSAT/src/seqdb/db_use.rs` の冒頭）。一覧には探す道に沿って調べる候補（見つかる前の名前の候補で、無い物を含む。`DbReadPaths::files`、`LOSAT/src/seqdb/mod.rs:2064-2072`）と、無くても誤りにならない分類の名前の DB（`taxdb.bti`、`taxdb.btd`）が入るので、無い file はそのまま「不足」ではない。返すなら「検索が確かめるか開く file と、そのある無し」として返し、不足（誤りになる物）は検索自身の誤りで返す。返すかを保守者に問い（2026-12-24）、答えは「推奨通り」= 返さない（2026-12-26 09:22 JST、[`OWNER_DECISIONS.d/2624.md`](decisions/OWNER_DECISIONS.d/2624.md)）：返すのは NCBI に対応物のある値だけで、DB を開く所で足りない file は検索自身の誤りとして検索の前に分かる（最初の 1 件）。検索の中で初めて開く file（`.nsq`、`.nhr`、ID の索引など）の不足は誤りにならず、「ある file」に無いことでしか分からない（`.nhr` も：formatter を作る所の header の検査 `SeqDb::has_parsed_seqids` は、無い file を通り過ぎる）（2027-01-01 注: Python にも `Search.resolve` として入れた。値と誤りは Rust の `resolve_database` のもの）。 | `CSeqDB::GenerateSearchPath`（`seqdb.hpp:502`）、`GetDBNameList`（`1014`）、`FindVolumePaths`（`1149-1154`、別名の file を含む再帰の一覧）、`GetDBMetaData` の `files`（`1513`、`seqdb.cpp:1610-1702`）。配列の種類は program から（`CSearchDatabase::x_InitializeDb`、`uniform_search.cpp:253-291`）。不足は DB を開く所の例外（`seqdbalias.cpp:312-316`、`921-925`、`seqdb_lmdb.cpp:84-89`） | 探す道、論理 DB 名、volume と別名の file、ある file が、同じ DB の `blastdbcmd -show_blastdb_search_path` と `-metadata`（`dbname`、`dbtype`、`files`、`number-of-volumes`）と一致する。`-info` の `Volumes:` は再帰しない一覧（入れ子の別名は別名の file のまま）なので、比べる相手は `-metadata` にする。不足のある DB では、返す誤りの文と種類が、空でない query を同じ `Search` で検索した時の DB の誤りと一致する（DB が無い、別名が指す volume が無い、`.ndb` が無い、`taxids` の `.ntf` と `.nto`、`negative_seqidlist` の `.nos`、`negative_taxids` の `.not`、accession の表の無い DB に `seqidlist`）。`taxids` に `taxonomy4blast.sqlite3` が無い時の文（NCBI は誤りにせず、書いて検索を続ける）も、検索と同じ文で返す。ガイドの条件のうち `-entry` と番号で取った配列の照合は、取らない `db.get_many`、`outcome.fetch_hits` のもの（§18.5）。`.nto`、`.not`、`.nos` が無い時の CLI の誤りは、項目 1 の前に NCBI と比べる（§18.6）：コードを読む限り LOSAT は `LOSAT database error: Error: File (...) not found.`（終了状態 2）を書き、NCBI は `Error: ` に続けて `CMemoryFile` の例外の報告（`To be memory mapped the file must exist: '<path>'` を含む。終了状態 255、`seqdb_lmdb.cpp:537`、`631`、`714`、`739`）を書く。違えば直す |
| 6 | クエリごとのメッセージ | engine。NCBI は検索のメッセージを query ごとに、深刻度と文で持つ（`TSearchMessages`）。CLI は query ごとの警告を 1 つの post（`<query の id>: <文> <文> `、`GetWarningStrings`、`blast_results.cpp:277-293`）にして標準エラーに書き（`blast_format.cpp:1446-1452`）、5、13〜16 形式の報告はそれに、ヒットの無い query では `No hits found` を足す（`data4xmlformat.cpp:156-168`、`blastxml2_format.cpp:618-624`）。アーカイブ（outfmt 11）の `Blast4-error` は run の診断の post を順に持ち（`blast_aux.cpp:1155-1172`）、query ごとの形ではない。LOSAT の query ごとのメッセージは `report::query_warnings`（並べて重複を除く）が持ち、報告の文は `report::blast_xml::names::xml_message` が作る。提案の「構造化された警告」は NCBI の query ごとの形（深刻度と文）にし、別の分類を作らない | `CSearchMessage`、`TQueryMessages`、`TSearchMessages`（`blast_types.hpp:116`、`212`、`234`） | query ごとのメッセージ（深刻度と文）から NCBI の規則（`GetErrorStrings`、`GetWarningStrings`）で作った文が、診断のその query の post と、5、13〜16 形式の報告がその query に書く文（`No hits found` を除く）と一致する。query に属さない診断の post（読み手、option、DB の警告）はメッセージにしない（`TQueryMessages` に無い）ので、ガイドの条件（メッセージを並べると診断と同じ）は query の post について満たす。検索できなかった query（残基がすべて N など）と、検索してヒットの無い query を、統計（`query_stats` が無い）とメッセージで区別できる。NCBI がメッセージを書かない query（検索されるバッチの中の、残基がすべて N、3 残基未満、または全体が mask された翻訳 query。`-query_loc` の始まりより 2 残基以上手前で終わる query）は、統計が無いことだけで分かる。`diagnostics` は変えない |
| 7 | `columns=`（列の選択と、報告にしか無い列を 1 つの引数に） | engine と binding。報告の 50 列のうち型付きの表に無い 27 列の値を、engine が報告のその列を書く producer から返す（列の定義は `LOSAT/src/report/tabular.rs`）。binding は選ばれた列だけを表に持つ。行と record を識別する 6 列（`index`、`q_idx`、`s_idx`、`rank`、`round`、`occurrence`）は選ばなくても残す。outfmt の列の無い 3 列（`query_strand`、`sum_n`、`comp_adjust_method`）の扱いは項目の中で決める | 表形式の列（`-outfmt 6`、`7`、`10` の語。`CBlastTabularInfo`） | 足した列の値が、報告の同じ名前の列と一致する。選んだ列の値が、全列を受け取った場合と一致し、`queries()`、`subjects()`、`spans` の結果も変わらない。`columns=` の無い呼び出しは今と同じ表を返す。（2026-12-31 注: Rust の側はできた。`Batches::with_columns` と `Batches::take_columns` が、record に無い 26 列の値を、その batch の検索が書く表形式の報告から切り出して返す。`ppos` は `HspRecord::percent_positives`。報告を書く呼び出し（`run`、`run_collect`）は変えない。選んだ値が他の列の選び方で変わらないように、報告には常に `std` の 12 列を（検索が、列を頼まない batch と同じものを受け付け、断り、数えるように）、`sscinames` か `scomnames` があれば `staxids` も足す。Python は別の PR。2027-01-01 注: Python にも `columns=` として入れた。26 列の値は Rust の `take_columns` のものをそのまま表に入れる。outfmt の列の無い 3 列は名前で選び、頼まなければ表に無い） |
| 8 | バッチ内の中断 | engine。NCBI の中断の callback に当たるものを入れる。NCBI が callback を確かめるのは予備検索の subject、frame、subject の chunk の単位（`blast_engine.c:571`、`851`、`1177`、`1580`）と traceback（`blast_traceback.c:1149`、`1541`）で、ゲノム 1 本対 1 本（1 query、1 subject）には粗い。LOSAT は subject の中にも確かめる位置を置く（保守者が 15:54 に選んだ案の表の文「LOSAT 独自の確認位置が要る」） | `TInterruptFnPtr`（`blast_def.h:354`）、`SetInterruptCallback`（`local_blast.hpp:100`、`prelim_stage.hpp:88`） | 1 クエリのゲノム比較を途中で止められる。止めない検索の出力は変わらず、時間とメモリは dev を上回らない。止める要求から呼び出しが戻るまでの時間を program ごとに測り、最大値を PR に書く。止めた検索は途中の結果を完了した結果として返さず、スレッドとメモリを放し、同じ `Search` で次の検索ができる |

実測（pylosat 0.2.0、4 スレッド、大腸菌 MG1655 4.7 Mb 対 Sakai 5.6 Mb、2026-12-24）：

- 項目 7：型付きの表はピーク RSS の 4〜20 %（megablast 137 MB のうち 11.6 MB、`-task blastn` 140 MB のうち 27.5 MB、tblastx 2,006 MB のうち 86.1 MB。`-task blastn` のピークは表なしの 109 MB から 31 MB 増えた）。うち `qseq` と `sseq` は 10.0 MB、16.0 MB、31.3 MB。列を選ぶことのメモリの効果は小さく、主な価値は 27 列にある。
- 項目 8：tblastx のゲノム 1 組は 216 秒かかった。1 query は 1 batch なので、その間 Ctrl-C は効かない（§12.1。止める操作は試していない）。止まるまでの時間の目安は 1 秒以内とする（この計画の目安。保守者が選んだ案の文は『受け入れ条件に「止まるまでの時間」と「時間・メモリが dev 以下」を足す』まで）。届かない program は数字と理由を保守者に示す。

### 18.3 Rust、Python、npm・Web の側

| # | Rust（`losat::api`） | Python（`pylosat`） | npm の `losat` と LOSAT Web |
|---|---|---|---|
| 1 | `SubjectHits` が値を持つ。NCBI の表に行の無い subject（`SubjectScores::row` が `None`）は値なし（2026-12-26 注: Rust は結果側の `Outcome::subject_row`、`Batch::subject_row` で引く。`SubjectHits` は dev のまま。#2338） | `SubjectHits` に同じ値を、丸めずに | 既にある（ABI v2 の stream 15、[`docs/web/abi_v2.md`](web/abi_v2.md) §8）。変えない |
| 2 | ツールと `run` は変えない。`run_collect` は項目の中で決める | `SearchError`、`InputError` が、失敗までの出力（ツールは標準出力、検索は書きかけの報告）と診断の byte を属性で持つ。`message_bytes` はそのまま | 失敗した run の診断（stream 3）と、`-logfile` と `-export_search_strategy` の file（stream 8）を host は既に保つ（ABI v2 §5）。変えない |
| 3 | ある。record の報告の id（`api::Id`）を足す（受け入れ条件により binding では作らない。`FastaRecord::local_id` は `Query_N`） | `Search.read`。records（番号、id、題、長さ、読み手の警告）を返し、`run`、`batches`、`run_to_file` に `Sequences` の代わりに渡せる（2027-01-01 注: `read(query=None, subject=None)` は片方だけでもよく、返り値は `InputRecords`（`query`、`subject`、`query_error`）。`run_into` と `Session` の呼び出しにも渡せる。読み手が query の record で止まった時の誤りは、検索がその record で上げるのと同じ例外を `query_error` に入れる。subject の誤りと開けないファイルは `read` が上げる） | LOSAT Web には record の一覧がある（`register` の `records`：番号、題の最初の語、長さ。ABI v2 §4、§9）。id は報告の id ではなく、読み手の警告は run の stream 3。変えない |
| 4 | ある（`run`） | `Search.run_into(query, subject, outfmt=, output=)`。出力先を閉じるのは呼び出し側で、返り値は診断を持つ。書き込みのたびに中断の要求を確かめる案は項目の中で確かめる（2026-12-31 注: 検索は自分のスレッドで走り、報告を最大 1 MiB の塊で渡す。`write` と `flush` を呼ぶのは呼び出し側のスレッドだけで、出力先の中から pylosat を呼べる。返り値は `FileOutcome`。`Session.run_into` も同じで、出力先の中からその session は使えない。書き込みで中断の要求を確かめる案は、binding の決定の第 4 項を改めるので、項目 8 に移した） | 既にある（`EngineGateway.run` は出力を `RunOutputSink` に 1 MiB ずつ送る）。変えない |
| 5 | `resolve_database(&Search, Inputs, diagnostics) -> ResolvedDatabase`（`search_path`、`name`、`molecule`、`volumes`、`alias_files`、`files`）。`Inputs` を取るので検索 strategy の DB も解決する。開く時の警告は `diagnostics` に書き、不足は検索と同じ `Error` | `Search.resolve(db)`。値を属性で返す。不足は検索と同じ例外（DB が無い時は `SearchError`）と `message_bytes`（2027-01-01 注: 入れた。`Search.resolve(db: Database) -> ResolvedDatabase`。値は Rust と同じ 6 つに、診断の `diagnostics_bytes` と `diagnostics` を足した frozen dataclass。path は `str`（UTF-8 でない byte は `os.fsdecode` と同じ surrogate）。`Database` だけを取り、検索 strategy の DB は Python では解決しない。`Session` には付けない） | 変えない。LOSAT Web の `DatabaseSnapshot`（`web/app/src/domain/run.ts`）は host が自分で調べた値を持つ。engine の値に替えるかは Web の線が決め、この項目の完了条件には入れない |
| 6 | `Outcome`、`Batch` からメッセージ（query の番号、round、深刻度、文）を読める（`query_messages`、`messages_of`）。`diagnostics` はそのまま | 同じ値を渡す。項目 2 の例外は失敗までのメッセージも持つ | ABI v2 に載せるには stream を足して版を上げる（`docs/web/abi_v2.md` §10）。画面で使うかは Web の線が決め、この項目の完了条件には入れない |
| 7 | 27 列の値を返す入口（形は項目の中で決める）（2026-12-31 注: `Columns`、`Batches::with_columns`、`Batches::take_columns`、`ColumnValues`、`HspRecord::percent_positives`。`run_batches` だけ） | `run(..., columns=[...])`、`batches(..., columns=[...])`（2027-01-01 注: 入れた。`Session` の `run` と `batches` も同じ。名前は `-outfmt 6` の 50 語、`std`、表の 3 列で、順は頼んだとおり、最後に識別の 6 列（名前を挙げてもよく、何も変わらない）。ほかの名前は入力を読む前の `ArgumentError`。`outfmt` のある呼び出しは型付きの列と `ppos` だけを取り、26 列は `ArgumentError` で断る。頼まなかった列の `Hsp` の属性は `AttributeError`。1 行の値は `hsp["stitle"]` でも読める） | HSP record（stream 1、ABI v2 §8）は変えない。報告にしか無い列は今も報告の stream で受け取れる |
| 8 | 止める合図を検索に渡す入口（形は項目の中で決める）。止められた検索は、NCBI の `BLASTERR_INTERRUPTED`（`blast_message.h:159`、`blast_message.c:178-181`）に当たる誤りで戻る | Ctrl-C（`KeyboardInterrupt`）と時間制限が batch の途中でも、報告つきの `run` でも効く。binding の決定（`PD-LOSAT-PYTHON-BINDING-BOUNDARY`）の第 4 項（Stopping）を同じ PR の fragment で改める（保守者の merge で有効） | `EngineGateway.cancel` は今も、runtime（Engine worker）を終えて run を止める。変えない |

### 18.4 測るだけの 2 件

API は決まっていない。測った数字を保守者に示し、足すかどうかはその後に決める。（2026-12-25 注: `open` セッションの行は §19 になった（作る。測定は §19.4）。2 行目は §19.4 の (c) として測る）

| 測るもの | 測り方 | 今ある数字 |
|---|---|---|
| `open` セッション（DB を開いたままにする検索）が省く固定費 | ID リスト、分類の絞り込み、多数の volume の DB で、検索 1 回ごとに DB を開く時間を測り、短い query の検索 1 回の時間に対する割合で示す | ガイドの数字：約 2 万配列の合成タンパク質 DB で上限 約 12 ms。40 回の検索 3.1 秒のうち最大 15 %。同じ 40 query を 1 回にまとめる検索（現行）は 1.3 秒 |
| 多数の組のゲノム比較（ANIb（`losat::api` でゲノム間の平均塩基一致度を求める公開のツール）のような総当たり）で、query の準備が占める割合 | N 本のゲノムの総当たりでは、同じ query（1 本のゲノム、または ANIb の断片）を N−1 個の subject に対して検索し直す。検索 1 回の時間のうち query の準備（読み込み、マスク、lookup table の構築）が占める時間を program ごとに測り、総当たり全体で省ける割合として示す | なし |

測った数字はどれも保守者に示す。省ける時間で全体が ×1.2 以上速くなる時は API の案も添える（速さの線を開く保守者の基準「改善の余地が 1.2倍以上なら再開」（2026-11-17）を借りる。この計画の判断）。測定は共有の計測機 ws で、wsq の予約を通して行う。2 行目は、保守者が 15:56 に示した 2 つ目の文書（第三者の API の調査。「組み込み性能」の Persistent Database、Prepared Query、Session）への審査の見解から足した（保守者に委ねられた判断。API を先に設計する案は取らない）。Session は 2 つの測定の包装で、それ自体の価値を持たない。15:54 の「DB の情報を項目で返す」のうち DB の構成は、16:02 の決定で項目 5 になった。残りの概要（題、件数、総長、日付）は §18.5 の `db.info()`。

### 18.5 ほかの提案の扱い

| 提案 | 理由 |
|---|---|
| 解析層の 4 件（保存表の読込 `results.read` と `scan`、比較、対象側と全対象の被覆、PAF への変換） | 新しい製品になる。binding の決定の不変条件 3.3 は `python/` で被覆を計算することを禁じ、NCBI という正解が無く、Python で書けば Web に 2 つ目の実装が要る。今の LOSAT の出力は、6 形式と 7 形式を Biopython 1.89、10 形式を polars が読めた（40/40 行）。現行機能でできる手順は manual に載せる（§18.1） |
| 実行記録（ハッシュ、`verify`）、DB の内容のハッシュと 3 段階の照合 | LOSAT Web の `RunSnapshot` と `RunRecord`、gbdraw の記録に続く 3 つ目の実装になり、NCBI に対応物の無い物を engine に置くことになる。核になる query ごとの状態は項目 6 で得られる。番号で取った配列は、行の ID と全長（`saccver`、`slen`）と突き合わせる 1 つの規則で足りる |
| 入力の事前検査 `check` | 項目 3 に入れる（同じ読み手）。`-parse_deflines` の無い入力の ID の重複を調べる検査は、NCBI に対応物が無い |
| `report` | `run_into` に `io.BytesIO` を渡すのと同じ（項目 4） |
| `db.get_many` | 取らない（この計画の判断）。主な目的（無い ID が 1 件あっても、見つかった配列を受け取る）は項目 2 で満たす |
| `search.resolve` | 取る。項目 5（16:02 の決定） |
| `db.info()`（配列の種類、件数、総長などの概要を項目で） | 決めていない（この計画の判断）。配列の種類は項目 5 で返す。題、件数、総長、日付は、項目 5 の保守者の文（DB の構成：論理 DB 名、ボリューム、必要なファイルと不足）に入らない。`Database` 単体に付ける形は、「どの DB を開くかは program と option で変わる」というガイド自身の説明（`search.resolve` の理由）と合わない。要る利用者が出たら、形を添えて保守者に問う |
| `outcome.fetch_hits` | 取らない（この計画の判断）。検索時の DB と今の DB の照合（上の 3 段階）を前提にするが、その照合を取らない。ヒットの配列は今の機能で取れる：行の `saccver` を `blastdbcmd -entry` に渡し、`slen` と突き合わせる（区間と鎖は `-range`、`-strand`） |
| 区間の型、コマンドラインの分解 | 入口が増えるだけで、得る物が小さい |
| 「試験的な API」という段 | 0.x の版は壊す変更を minor の更新で出せる（Cargo の semver の扱い。§14.1 の semver の検査）ので、別の段は足さない |

### 18.6 進め方

- 1 項目を 1 セッション、1 つの PR（`dev` へ）で、§18.2 の順に行う。項目 4 は `python/` だけ。項目 2 は `python/` で、engine の `run_collect` に失敗までの物を足すかは項目の中で決める。項目 3 は engine に record の報告の id（`api::Id`。`FastaRecord::local_id` は `Query_N`）を足す。項目 1、5、6、8 は engine と binding、項目 7 は両方を大きく変える。項目 4 は項目 2 の例外の属性に合わせるので項目 2 の後、項目 5 は保守者の答え（§18.2 の項目 5）の後、項目 8 は最後。
- 最初に、`.nto`、`.not`、`.nos` が無い時の CLI の誤りを NCBI と比べ、違えば 1 つの PR で直す（項目 5 の受け入れ条件がこの答えを使う）。
- engine を変える PR は、dev との時間とメモリの比較の表を本文に載せる。
- ガイドの現行機能の部分のうち manual に無い手順（相互最上位、上位対象、`qcovs` による被覆、アーカイブの再整形、バイト比較、座標と長さの単位の表、「ヒットなし」と「検索していない」の区別、Biopython の `SeqRecord` からの入力、Biopython 1.86 で消えた `Bio.Blast.Applications` からの移行）は、事実確認の訂正を入れてから `docs/manual/src/libraries/python.md` に足す。

### 18.7 コマンドラインにあって API に無いプログラム（2026-12-29）

保守者は 2026-12-29 に、`rpsblast`、`rpstblastn`、`deltablast`、`rpsbproc`、`makeprofiledb`、`blastdb_aliastool`、`blastdbcheck` を API に足すと決めた（`Q-API-GAPS=A`、`Q-API-DBTOOLS=A`）。2026-12-31 に、これを v0.3.0 の条件にした。§18.2 の先頭の規則が、ここの項目にも掛かる。これらを求める外部の利用者は見つかっていない。

| 項目 | Rust（`losat::api`） | Python（`pylosat`） | NCBI の対応物 | 受け入れ条件 |
|---|---|---|---|---|
| DB の道具 3 つ | `run_makeprofiledb`、`run_blastdb_aliastool`、`run_blastdbcheck`。形は `run_makembindex` と同じ（引数の語、標準入力の代わりの reader、標準出力と標準エラーの代わりの writer） | `makeprofiledb`、`blastdb_aliastool`、`blastdbcheck` | `makeprofiledb.cpp:1920-1923`、`blastdb_aliastool.cpp:704-707`、`blastdbcheck.cpp:1555-1559` の `main` | 作る file、標準出力、標準エラー、失敗の文が、同じ commit のコマンドラインと一致する。`blastdbcheck` の無作為抽出は呼び出しごとに変わるので、抽出の無い検査で比べる |
| `rpsbproc` | `run_rpsbproc`。形は `run_blast_formatter` と同じ。ドメインのデータファイルはディスクから読む | `rpsbproc` | `rpsbproc_main.cpp:1870`（RpsbProc 0.5.1）の `main` | 標準出力、標準エラー、`-o` の file、失敗の文が、同じ commit のコマンドラインと一致する |
| `rpsblast` | `Program::Rpsblast`。検索の入口（`run`、`run_collect`、`run_batches`、`run_to_file`、セッション、`describe`、`validate`）は他のプログラムと同じ。`Program::ALL` は配列をやめてスライスにする | `Search("rpsblast")` | `rpsblast_app.cpp:324` の `main` | 各 `-outfmt` の出力、標準エラー、失敗の文が、同じ commit のコマンドラインと一致する。HSP の値は表の列と一致する |
| `rpstblastn` | `Program::Rpstblastn`。検索の入口は `rpsblast` と同じ。クエリーは塩基配列で、6 つの読み枠を検索する | `Search("rpstblastn")` | `rpstblastn_app.cpp:319` の `main` | `rpsblast` と同じ |
| `deltablast` | `Program::Deltablast`。検索の入口は `psiblast` と同じ。ドメインの DB（`-rpsdb`）は 1 回の呼び出しで 1 度だけ開き、セッションでは開いたままにする。ドメイン検索のヒットは出力だけにあり、HSP の値には入らない | `Search("deltablast")` | `deltablast_app.cpp:599` の `main` | `rpsblast` と同じ |

LOSAT Web には足さない。

## 19. 検索セッション（DB とスレッドを開いたままの検索、2026-12-25 の開発方針）

### 19.1 保守者の決定

2026-12-25 に保守者は、「LOSATはどこを狙うべきか　開発方針案　2026年12月25日」（リポジトリの外の文書）を示した VS Code のセッションで、次のように述べた。

- 20:2x JST、この文書について：「これやろうよ。どこまで入ってる？」。承認の対象は文書の本文。
- 20:47 JST、繰り返し検索は未実装だという報告の後：「未実装のそれを実装しろって話なんじゃないかな。」
- 20:49 JST：「コードの説明書きにそう書いてあるから実装しない、んじゃなくて、現状から変えた方がパフォーマンスや利便性が高まるなら変えた方がいいんじゃないの？」

決まったこと：

1. DB とスレッドプールを呼び出しをまたいで開いたままにする検索セッションを、Rust（`losat::api`）と Python（`pylosat`）に作る（測定だけではない。PR は他の LOSAT の PR と同じく `dev` に入る：決まった運用）。これはセッションに限って §18.1 と §18.4 の「測定だけ」（2026-12-24）を置き換える。§18 の残りは変えない（解析層は作らない：§18.1 の 2 行目（2026-12-24）。ライブラリ化の作業線の 8 項目）。（前の 2 文はこの計画の読み）
2. 今の挙動を、説明のコメントがそう書いているというだけで残さず、変えた方がパフォーマンスや利便性が高まるなら変える（20:49 の保守者の言葉の要旨）。既にある入口も、DB を開くのとプールを作るのを 1 度で済む所では 1 度にする：`run_batches`、pylosat の `Search.batches` と `outfmt` なしの `Search.run`（1 回の呼び出しで DB を 1 度開き、プールを 1 つ）、`run`・`run_collect`・`run_to_file`（format の組ごとではなく呼び出しごとに 1 度）、Web の adapter（1 回の実行で 1 度）、tblastn の CLI の予備の経路（プールを batch ごとに作らない）。呼び出し側はコードを変えずに得をする（この 2 文はこの計画の読み）。呼び出し側に見える物が変わる所（例：今は分類の DB のメッセージが batch ごとに出る）は、PR と manual に書く（この計画の読み）。報告は CLI とバイト一致のままにする（LOSAT の規則）。（2026-12-27 注: `run_batches`、`Search.batches`、`outfmt` なしの `Search.run` の全 batch に 1 つのプールは、測って取りやめた。tblastn の CLI の予備の経路も dev のまま。DB は呼び出しで 1 度だけ開き、プールは dev と同じく batch ごとに作る。§19.6）

### 19.2 形

文書の節「2　同じDBを繰り返し検索する処理を軽くする」の文：

> RustとPythonで、DBとスレッドプールを保持する検索セッションを試作する。現行APIは呼び出しごとに設定を読み直す。セッションは明示的に選択し、DBと初期設定を固定する。検索結果は呼び出しごとに分離し、DBの更新時には開き直す。
>
> orffinderのような逐次処理で、要求ごとに結果と診断を返し、失敗後も次の検索を実行できるか確かめる。DBを開いておいても、新しいクエリによるDB走査は必要になり得る。C ABIはこの利用方法を検証してから設計する。

同じ文書の「API案（未実装）」の文：

> search.open_session(db)でDBとスレッドプールを確保し、候補が決まるたびにsession.run(queries)で結果を受け取る。繰り返しの最後に解放する。既知の答えを再利用するキャッシュは、引き続きアプリ側で管理する。

最終的な名前と、開く時に固定する物（B で決めた。2026-12-30、委任による判断）：

- Rust：`losat::api::open_session(&Search, database, diagnostics)` が `Session` を返す。`Session` の `run`、`run_collect`、`run_to_file`、`batches`（と、失敗の前に書いた物も返す `run_collect_written`、`batches_written`）は、同じ名前の関数と同じ結果を返す。query は `Queries`（`new`、`packed`、`pssm`、`msa`、または `InputRecords::queries`）で渡すので、呼び出しが別の DB を名指すことはできない。`Session` を落とすと DB を閉じる。
- Python：`Search.open_session(Database(...))` が `Session` を返す。`run`、`run_to_file`、`run_into`、`batches` は `Search` の同じ名前の method から subject を除いた引数を取る。`close` か `with` で閉じる。1 つのセッションの呼び出しは 1 つずつ走り、別の thread の呼び出しは待つ。終わっていない `Batches` がある間の呼び出しは `RuntimeError`。
- 開く時に固定する物：`Search`（program と全部の option）、DB の名前、設定ファイル、`BLASTDB` と作業 directory。検索が必要な時に読む環境変数（`BATCH_SIZE` など）は、これまでどおり呼び出しごとに読む。
- 開く時の検査は、どの呼び出しも拒む物だけを拒む。query や format で決まる検査は呼び出しがする。
- 設定ファイルについてのメッセージは、開く時に 1 度だけ出る。option と DB についてのメッセージは、`run` と同じく呼び出しごとに出る。
- DB の更新：呼び出しの始めに、読んだファイルと探した場所を 1 つずつ見直す（装置、inode、大きさ、変更時刻）。違いがあれば DB を開き直す。検索の途中の書き換えと、これらが全部同じままの書き換えは分からない。NCBI の process は DB を見直さないので、対応物は無い。
- 失敗：検索の失敗は次の呼び出しに影響しない。panic の後と、DB のファイルが開けないか読めなかった後は、次の呼び出しが DB を開き直す。

### 19.3 受け入れ条件

文書の表「次のリリースとAPI公開の判断基準」の行（文書の言葉のまま）：

| 評価項目 | 試験方法の提案 | 次に進む条件 |
| --- | --- | --- |
| 出力互換性 | 同一のDB・入力・検索条件でBLAST+と比較する。ヒットなし、同点、複数HSP、エラーも含める。 | 除外項目を試験前に明示し、新たな未説明の差がない。下流の集計値も一致する。 |
| 必要メモリ | Linuxのcgroupでswapを無効化し、例として2、4、8 GiBで比較する。RSSと匿名メモリ（RssAnon）のピークも別々に記録する。 | BLAST+が完走した条件でLOSATも完走する。クエリ数を増やしても処理済みの結果がメモリに蓄積しない。 |
| 速度と応答 | 現行版と候補版で同じ処理を反復する。単発、一括、セッションを比べ、初回と2回目以降を分ける。 | 全体の処理時間に継続的な悪化がなく、反復時の待ち時間の中央値と95パーセンタイルが改善する。 |

その上に LOSAT の規則を置く：

- どの呼び出しの報告も、同じ commit の `run` と CLI の報告とバイト一致する。
- 経路は 1 つにする。`run` と `run_batches` は、セッションのコードを開く、走らせる、閉じる、の順に使う形にし、2 つ目の経路を作らない。（2026-12-27 注: `run_batches` がセッションと共有するのは DB を保つ部分だけで、プールは batch ごとに作る。§19.6）
- CLI の時間とメモリは dev を上回らない（PR に dev との時間とメモリの比較の表を載せる）。
- engine に足す物は NCBI の出典を持つ（ルートの `AGENTS.md` 規則 1）。NCBI の対応物は、1 回の実行の全 query batch に使う 1 つの `CLocalDbAdapter`（固定した tree の `c++/src/app/blast/blastp_app.cpp:193-277`）。スレッドプールを batch と呼び出しをまたいで保つこと（NCBI は batch ごとに予備検索のスレッドを作って join する：`c++/src/algo/blast/api/prelim_stage.cpp:142-188`）と、DB の更新時に開き直すこと（NCBI の process は DB を見直さない）には NCBI の対応物が無い。どちらも承認された文書の文（「DBとスレッドプールを保持する検索セッション」「DBの更新時には開き直す」）による。
- 公開面を変える PR（B）で `LOSAT/tests/public_api.txt` を直す。
- A（§19.6）は既にある入口の出力がバイト単位で変わらないこと、DB を開く回数とプールを作る回数、CLI の時間とメモリ（dev との比較の表）を示す。（2026-12-27 注: `run_batches` がプールを作る回数は dev と同じ。§19.6）B はセッションの呼び出しごとの出力と、上の表の 3 つの条件を示す。

### 19.4 測定

1,000 件の検索を比較するノートブックを 1 つ作る（文書の「公開する二つの導入例」の第二）。DB とスレッド数を固定して、次を比べる。

- BLAST+：query ごとに 1 process と、一括の 1 回。
- LOSAT CLI：query ごと。
- pylosat：query ごとの `Search.run` と、一括の 1 回。
- セッション。

文書の「何を競争力にするか」が挙げた、DB を 1 度開いて使い回す他のライブラリとの比較は行わない。比べる相手は、その作者が開発を打ち切ったと告げて使わないよう求め、配布物を取り下げている（2026-12-25 に確かめた。この計画の判断）。

場面は、(a) 独立した短い query 1,000 件、(b) 次の query が直前の結果で決まる逐次の処理（一括は参考値）、(c) ゲノムの総当たり比較（ANIb の形：メモリ上の query と subject の record を組ごとに `run_collect` で検索し、1 回の呼び出しは 1 スレッドで、worker thread から同時に呼ぶ）の 3 つ。(c) では、1 組の時間のうち、開始（設定の読み込みと argv の解析）、record の読み込み、query の準備が占める割合を測る（§18.4 の 2 行目はここに移す）。(c) は blastn を ANIb の形で測る。ほかの program は §18.4 の 2 行目のとおり、program ごとに query の準備の割合を測る。この数字は保守者に示す（§18.4）。全体が ×1.2 以上速くなる時は、subject の record を保つセッションや、準備した query と subject を使い回す形の案を添え、別の PR にするかは保守者が数字を見てから決める。要求ごとに待ち時間を測り、初回と 2 回目以降を分ける（中央値と 95 パーセンタイル）。全体の時間と、ピークの RSS と RssAnon も記録する。測定は ws で wsq を通して行う。§18.4 の 1 行目（DB を開く固定費）も同じ作業線が測る。

### 19.5 後に回すものと対象外

- 小さな C のインターフェイス（DB の開閉、検索、結果の取得と解放、エラー通知）は、セッションの使い方を確かめてから設計し、その後に R で試作する（文書の順）。
- 文書は「**GPU専用実装、独自の常駐サーバー、全言語への同時対応は当面見送る。**」とする。
- この作業線では扱わないもの：順位の境界の同点をすべて保持すること（NCBI と同じでない mode で、保守者の製品判断）、メモリの上限を指定する機能（文書の節 1 は「実際の制限下で挙動を確かめてから公開する」とする。dev に無い。この作業線では作らない。作るかは保守者に問う）、解析層。

### 19.6 進め方

作業線は LIB-SESSION。順は S1（今のコードの事実）→ S4（設計）→ S5（実装。PR は下の A と B）で、測定は並行して行う。実装の PR は `dev` への 2 本：A（branch `lib-session-proto`：1 回の呼び出しの中で DB を 1 度だけ開き、スレッドプールを 1 度だけ作り、既にある入口をその上に置く）、その後に B（branch `lib-session-open`：公開のセッション（Rust と pylosat））。

2026-12-27 注: A は、`run_batches` の batch をまたいでプールを保つ形を取りやめた（委任による判断、`docs/decisions/OWNER_DECISIONS.d/2431.md`）。DB とプールの両方を保つ版を ws の 8 スレッドで dev（6eced5f69d）と比べると、blastp の query 1 件の呼び出しが 15.4 → 19.6 ms、`-seqidlist`（1,000 配列）で query 1 件ずつの 40 batch が 1062 → 1342 ms と遅くなった。はっきり速くなった 1 行（core_nt にリストを使う blastn）は、プールの無い 1 スレッドでも速い。1 件の分は検索を別のスレッドへ移す費用とみられる（dev も新しいスレッドから呼ぶと 19.0 ms）。40 batch の分の原因は分かっていない。A に残るのは、呼び出しの中で DB を 1 度だけ開くこと。セッション（B）が DB とスレッドプールを保つことは変わらず、保つプールの速さは B で測る。

2026-12-30 注: B の `Session` は DB と設定を保つ。スレッドプールは、`run` と同じく呼び出しごとに作る。保つプールは A の測定で遅くなる場合があったので、呼び出しごとの待ち時間を 1、2、8 スレッドで測った（c129727c78、blastp、query 1 件ずつ 1,000 回、ws）。検索そのものがほとんど無い DB（80 文字の配列 1 本）でも、8 スレッドの呼び出しは 1 スレッドより 0.71 ms 長いだけで、保つプールで減らせるのは多くてもこの分になる（10 MB の DB の 5.5 ms の呼び出しの 13 %、2 スレッドでは 2 %）。A で試した形は、検索を別のスレッドへ移すだけで 1 件に約 4 ms を足した。そこで B はプールを保たない。文書の文「DBとスレッドプールを保持する」のうちプールの分は、保守者がこの数字を見て、保たずに今の形で完成とすると決めた（2026-12-31、`docs/decisions/OWNER_DECISIONS.d/2561.md`）。
