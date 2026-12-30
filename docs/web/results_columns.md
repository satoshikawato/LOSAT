# LOSAT Web 結果画面の列定義表

設計書 §11.2 の対応表のうち、結果画面（W4、Session S13）の列とフィルターを定める。計画 §4.4・§5.7 と `PD-LOSAT-WEB-APP-BOUNDARY` の不変条件 2.3 に従い、表に出す BLAST の値は outfmt 6 の該当行（HSP レコードの `out6` の範囲）か、outfmt 0 の原文か、エンジンが渡す subject ごとの値（ABI v2 の stream 15 の `text`）から取り、並べ替えにはエンジンの原値（HSP レコードと stream 15 の数値）を使う。E value と bit score のフィルターは、HSP 一覧に出した値（outfmt 6 の行の文字列が表す数）で比べる（下の「表示用のフィルター」）。`web/` で BLAST の値を計算・整形しない。

- 作成：2026-10-06（S13）。状態の「採用」は画面に出しているもの。
- 保守者が 2026-10-10 に承認した（計画 DW-27 の (4)。S13 は推奨の案で進めた。[W4 のゲート記録](../evidence/losat_web_w4/README.md)の判断 1）。
- 単位の nt / aa は、その役割のレコードの種類（`src/domain/programs.ts` の `query` / `subject`）。outfmt 6 の座標は、TBLASTN の subject、TBLASTX の両方、BLASTX の query で核酸の座標である（レコードの長さと同じ単位）。

## Subject 一覧（選んだ query の subject ごとに 1 行）

列と並びは NCBI Web BLAST の説明表のもの（「#」と「Subject ID」のほか）：#、Description、Max Score、Total Score、Query Cover、E value、Per. Ident、Length、Subject ID。値の文字はエンジンが書いた `text` のまま示す。`text` が null の subject（NCBI の表に行が無いもの）は空の欄で、どちら向きの並べ替えでも最後に置く。長さ 0 の query の subject（psiblast の PHI-BLAST で、文字の無い query 記録の下に出る結果）は Query Cover だけ数が無く（null）、`text` の `N/A`（`-query_loc` が無いときに NCBI の tabular が `qcovs` に書くもの）を示し、Query Cover の並べ替えではどちら向きでも数のある subject の後に、エンジンの順のまま置く。HSP の数の列は無い（保守者 2026-12-22）。数は Alignments の「Number of Matches」にあり、`-max_hsps` の数に達した subject にはそこに「max」の印が付く。

| 列 | 単位 | program | 値の出どころ | 集約の単位 | 並べ替え | 状態 |
|---|---|---|---|---|---|---|
| # | — | 全部 | エンジンの順（その subject の最初の HSP の `index`） | subject | `index` | 採用 |
| Subject ID | — | 全部 | outfmt 6 の `sseqid`（2 列目）：その subject の最初の HSP の行 | subject の最初の HSP | — | 採用 |
| Description | — | 全部 | outfmt 0 の subject の見出し（`out0_subject` の範囲。`> ` から `Length=` の前まで、NCBI の折り返しのまま）。Run の outfmt 0 にアラインメントの無い subject（`out0_subject` が null）は、Run の archive から `blast_formatter` が書いた outfmt 0（Run の書式の option、`-num_descriptions 0`、`-num_alignments` は 1 query の最大の hit list、5 未満なら 5）の見出しの題。それを作る間は空の欄で busy、示せない subject（archive が読めない、`blast_formatter` が断った・失敗した、その節が Run の HSP の座標と合わない、`-negative_seqidlist` などの negative list の Run、または negative list を含みうる search strategy（`-import_search_strategy`）の Run で定義行が複数。定義行の数は同じ archive から `blast_formatter -outfmt "6 sseqid sallseqid"` が言い、それを読めたときは、題が折り返して複数行になった 1 定義行の見出しは示す）は空の欄で、欄の title が理由を言う | subject | — | 採用 |
| Length | nt / aa | 全部 | Run の subject のレコードの長さ（エンジンの `register` が読んだもの、RunSnapshot） | subject | 原値 | 採用 |
| Max Score | bits | 全部 | NCBI `CAlignFormatUtil::GetSeqAlignSetCalcParams`（`align_format_util.cpp:4247-4316`）の `highest_bits` を `GetScoreString` で書いたもの | subject の全 HSP | 原値 | 採用 |
| Total Score | bits | 全部 | 同 `total_bits`（全 HSP の bit score の和）の `total_bit_score_buf`（`showdefline.cpp:1518-1560` の `x_GetScoreInfoForTable`） | subject の全 HSP | 原値 | 採用 |
| Query Cover | % | 全部 | 同 `percent_coverage`（`GetSeqAlignCoverageParams` の query 側の被覆長 ÷ query 長、四捨五入、100 を超えれば 99。query 長が 0 なら無し（`N/A`、`-query_loc` が無いときの NCBI の tabular の `qcovs` と同じ。`blastfmtutil.cpp:596-610`）） | subject の全 HSP | 原値 | 採用 |
| Per. Ident | % | 全部 | 同 `percent_identity`（bit score が最も高い HSP の identity、WB-1175）。小数 2 桁（`99.90%`、NCBI Web の表と同じ）。`-sorthits` の文字は同じ数を整数に丸めたもの。TBLASTX は BLAST+ と同じく核酸の長さで割るので、同一の配列でも `33.33%` になる | bit score が最も高い HSP | 原値 | 採用 |
| E value | — | 全部 | 同 `lowest_evalue`（bit score が最も高い HSP の E 値） | bit score が最も高い HSP | 原値 | 採用 |
| Scientific name、Common name、Taxid、Accession | — | — | NCBI Web の BLAST DB の taxonomy と accession。ローカルの FASTA には無い | — | — | 不採用（情報が無い。設計書 §11.2「存在しない情報を推測して列を埋めない」） |

BLAST+ は、`-sorthits` を与えたときだけ outfmt 0 の説明表に Total Score・Query Coverage・Percent Ident を出す（`blast_format.cpp:518-522` が `eShowTotalScore`・`eShowQueryCoverage`・`eShowPercentIdent` を立てる）。NCBI Web BLAST の説明表も同じ `x_GetScoreInfoForTable` の値である。したがってこれらは NCBI のソースに定義があり、BLAST+ の CLI を比較の oracle にできる（outfmt 6 の `qcovs` も同じ被覆）。エンジンは subject ごとの値を ABI v2 の stream 15（版 21、[abi_v2.md](abi_v2.md) §8「Values of a subject」）で、並べ替え用の数値と NCBI の文字列（`text`）の両方で渡す。TS では計算しない。NCBI の `blastn -task rmblastn` は説明表を書かないので、その値には比べる NCBI の出力が無い（同じ関数の値を渡す）。

## HSP 一覧（選んだ subject の HSP ごとに 1 行）

| 列 | 単位 | program | 値の出どころ | 並べ替え | 状態 |
|---|---|---|---|---|---|
| # | — | 全部 | その query の中の順（`rank` + 1） | `rank` | 採用 |
| Bit score | bits | 全部 | outfmt 6 の `bitscore` | `bit_score` | 採用 |
| E value | — | 全部 | outfmt 6 の `evalue` | `e_value` | 採用 |
| Identity | % | 全部 | outfmt 6 の `pident` | — | 採用 |
| Length | 列 | 全部 | outfmt 6 の `length`（アラインメントの長さ） | — | 採用 |
| Mismatches | 個 | 全部 | outfmt 6 の `mismatch` | — | 採用 |
| Gap opens | 個 | 全部 | outfmt 6 の `gapopen` | — | 採用 |
| Query start / end | nt / aa | 全部 | outfmt 6 の `qstart` / `qend` | `q_start` | 採用 |
| Subject start / end | nt / aa | 全部 | outfmt 6 の `sstart` / `send` | `s_start` | 採用 |
| Frames | — | TBLASTN・TBLASTX（BLASTX は SX） | HSP レコードの `query_frame` / `subject_frame`（整数、符号付きで示す） | — | 採用 |
| Orientation | — | 全部 | HSP レコードの座標（start > end が逆向き、ABI v2 §8）と frame の符号。BLASTN の 1 文字の HSP（start = end）は座標から分からないので「not in the HSP record」とし、詳細の outfmt 0 の節（`Strand=` の行）を見るよう示す | — | 採用。BLASTN の 1 文字の HSP の鎖は S13+ が HSP レコードに足す（判断 2） |

## Query の一覧

| 列 | 単位 | 値の出どころ | 状態 |
|---|---|---|---|
| # | — | レコードの番号（`q_idx` + 1） | 採用 |
| Query | — | Run の query のレコードの ID（エンジンの `register`、RunSnapshot） | 採用 |
| Length | nt / aa | 同じレコードの長さ | 採用 |
| Subjects / HSPs | 個 | その query の subject と HSP レコードの数（アプリの数え上げ） | 採用 |

## 表示用のフィルター（ViewState）

ViewState は表示だけを変え、検索をやり直さない（設計書 §11.2）。互換出力（outfmt 0/6/7）の書き出しには反映しない（計画 §5.8）。

フィルターは行を隠すだけで、行の値を変えない。Subject 一覧の行は、フィルターの前のその subject の全 HSP の値（stream 15）を示し、並べ替えも同じ値を使う（S13 の判断 12。フィルターが一部の HSP を隠した subject でも、行と並びが食い違わない）。

| フィルター | 比べる値 | 状態 |
|---|---|---|
| E value ≤ x | HSP ごとに、outfmt 6 の `evalue` の文字列が表す数（HSP 一覧に出した値）。outfmt 6 の行が無い HSP は HSP レコードの `e_value`。HSP が 1 つも残らない subject は Subject 一覧でも隠れる。Subject 一覧の E value（NCBI の説明表の文字）とは比べない（下の段落） | 採用 |
| Bit score ≥ x | HSP ごとに、outfmt 6 の `bitscore` の文字列が表す数（HSP 一覧に出した値）。outfmt 6 の行が無い HSP は HSP レコードの `bit_score` | 採用 |
| Subject ID を含む | Run の subject のレコードの ID と、outfmt 6 の `sseqid`（原文） | 採用 |
| Query ID を含む、Queries with hits only | Run の query のレコードの ID、その query の HSP レコードの有無 | 採用 |
| Identity ≥ x | outfmt 6 の `pident` は丸めた文字列で、レコードに原値が無い | 不採用（原値が無い） |

E value と bit score のフィルターが HSP 一覧に出した値で比べるのは、HSP 一覧の値とフィルターの結果を食い違わせないためである（WA-RS-01、2026-11-04）。NCBI は E 値が 1e-180 未満なら 0.0 と書き、bit score は 99.9 を超えると小数を切り捨てて書く（例 122.6 を 122。99999 を超えると `1.235e+05` の形）。原値で比べると、0.0 と表示した行が「E value ≤ 0」で隠れ、122 と表示した行が「Bit score ≥ 122.5」で残った。NCBI の丸めを TS に写すことはしない（不変条件 2.3）。エンジンが書いた文字列を数として読むだけである（`src/domain/outfmt6.ts` の `shownScores`、run ごとに 1 回）。並べ替えは原値のまま。丸めは単調なので、原値の順は表示した値の順と食い違わない（表示が同じ行は原値の順）。

Subject 一覧の E value は NCBI の説明表の文字（stream 15 の `text`）で、E 値が 1e-180 以上 0.0009 未満なら小数を書かない（1e-180 未満は outfmt 6 と同じ 0.0）。outfmt 6 の `8.24e-18` を表は `8e-18` と、`8.60e-18` を `9e-18` と書く。フィルターは各 HSP の outfmt 6 の文字列で比べるので、二つの間の上限は HSP 一覧の値で決まる。「E value ≤ 8e-18」は `8.24e-18` の HSP を隠し、HSP が 1 つだけの subject なら、Subject 一覧に `8e-18` と示した行も隠れる。逆に「E value ≤ 8.8e-18」は `8.60e-18` の HSP を残し、Subject 一覧に `9e-18` と示した行も残る。

## 状態の区別（設計書 §11.2）

| 状態 | 条件 | 表示 |
|---|---|---|
| 表示 0 件 | HSP はあるが、フィルターがすべてを隠した | 「No HSPs of this query match the view filters」と、隠した数、フィルターを外す操作 |
| ヒット無し | Run は完了し、その query の HSP レコードが無い | 「No significant similarity found for this query.」（NCBI の結果画面の帯の言葉。outfmt 0 の「No hits found」と同じ事実。値は作らない。W4b でタブは残す。Dot Plot は Hits の節で、HSP が無いとき（表示 0 件・空の query・`-num_alignments 0` でも）は節ごと出さず、代わりの文も出さない（`ncbi_ui_mapping.md` の履歴 2026-12-04 (2)。以前の Dot Plot のタブは図の代わりにこの文を出した、WA-RS-04）） |
| 未完了・取消・失敗 | Run の状態 | 結果を出さず、状態と失敗の文言（RunRecord の `error`） |
| 結果数の上限に達した可能性 | その query の subject の数が hit list の上限（argv の `-max_target_seqs`、無ければ `describe` の help の「default: N」）と同じ。または subject の HSP の数が `-max_hsps` と同じ | 上限に達したことと、より大きい `-max_target_seqs` で検索すれば示されることだけを示す。取れなかったヒットがあるとは言わない |
| outfmt 0 にアラインメントが無い | `out0` が null（outfmt 0 は query ごとに先頭の `num_alignments` 個の subject だけアラインメントを示す。既定は 250（`format_flags.cpp:221`）、`-max_target_seqs` を与えるとその値（`blast_args.cpp:2909-2928`）。`-num_descriptions` / `-num_alignments` を与えた run で outfmt 0 の hit list の大きさが outfmt 6 / 7 と違うときは検索を 2 回行い、outfmt 0 が同じ HSP を示した (query, subject) の組だけ `out0` を持つ（`docs/web/abi_v2.md` §7、§8）。`-sorthits` を与えた run では、outfmt 0 が示すのはその鍵の順で先頭の subject で、エンジンの順（「#」）の先頭ではない） | Run の archive から `blast_formatter` が書いた outfmt 0 の見出しと節を示し、通知（`outfmt0-partial`）がその subject の範囲を言う（作った後は「Subjects 251 to 260 are shown from the run's archive, formatted by blast_formatter.」、作る前は「The descriptions and alignments of subjects 251 to 260 are made from the run's archive by blast_formatter when they come into view.」、作る job が順番を待つ間は「Waiting for run 3 before making …」）。その job がエンジンを持つ間は、順番を待つほかの run の状態の行、run の archive から作る出力、Make database、ほかの run の見出しと節が「Waiting for the alignments of run 3」と出す（`ui/run-phase.ts` の `waitingFor`）。示せない subject は通知と Alignments が理由を言い、詳細に outfmt 6 の行を示す |
