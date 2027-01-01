# E2e（S08+）：BLASTP・TBLASTN・TBLASTX の既定以外のオプション — NCBI の経路

NCBI のソースは固定 commit `598d8ae6`（`/mnt/c/Users/genom/GitHub/ncbi-blast/c++`。作業では LF に揃えた複製 `~/.cache/losat-web-gui-target/s08p/ncbi/c++` を読んだ）、振る舞いの確認は NCBI BLAST+ 2.17.0（`/home/kawato/micromamba/bin`）で行った。LOSAT の移植箇所には、それぞれの直上に NCBI のファイル・行と断片を書いてある（`s08p/verify_refs.py` で断片が NCBI の行にあることを確かめた）。経路の関数の棚卸しは `INVENTORY.tsv`（13 の範囲、1063 行。範囲ごとの記録は `inventory/`）。この文書は、どの NCBI の経路が LOSAT のどこに当たるかと、S08+ で直したものと拒否するものの対応表である。

範囲の記号：PA・NA・XA（BLASTP・TBLASTN・TBLASTX の app と CLI）、PV・NV（オプションの検査）、PS・NS（得点と統計）、LK（lookup と word finder）、IP・IN（蛋白・核酸の入力）、RP・RN（報告）、XC（TBLASTX の culling）。

## A. app の流れ（3 つの program に共通）

| NCBI | 振る舞い | LOSAT |
|---|---|---|
| `blast_args.cpp:3624-3627,2745-2748,2801-2851` | `-outfmt` は引数の組の処理より前に `ParseFormattingString` で読む。前後の C の空白を除き、最初の空白までを `NStr::StringToInt` で読む。読めなければ `BLAST query/options error: '<値>' is not a valid output format`（終了コード 1）、0〜21 の外は `Error: Formatting choice is out of range`（終了コード 255）。`delim=` の字句、tabular・CSV・SAM 以外では custom の指定を捨てる | `blastinput/app.rs` の `parse_formatting_string`（`FormatChoice{number, spec, delimiter}`、`normalized()`）、`report_format`（LOSAT が書かない形式は「not supported by LOSAT's <PROGRAM>」） |
| `blast_args.cpp:2553-2562` | `CBlastDatabaseArgs` が subject を読む。`-subject` が無ければ `Either a BLAST database or subject sequence(s) must be specified`、レコードが無ければ `BLAST engine error: Empty CBlastQueryVector`（終了コード 3） | `app.rs` の `missing_subject_error`・`empty_subjects_error`。BLASTP は `blastn/input.rs` の部品で蛋白を読み、TBLASTN と TBLASTX は `read_nucleotide_subjects`（S08+ で TBLASTX から共有に出した） |
| `blast_args.cpp:3456-3481` | `CStdCmdLineArgs` が query、`-out` の順に開く。`-` は標準入力・標準出力、`-query` の既定値は `-` | 3 つの program の `run`。`ncbi_input_path`・`ncbi_output_path`（256 バイト未満） |
| `blast_args.cpp:3631-3639` | 引数の組の処理（program ごとの順、§D）の後に `Validate`（§E）。失敗は `CInputException` | `BlastpArgs::check_options`、`TblastnArgs::check_options`、TBLASTX の `check_ncbi_options` |
| `blastp_app.cpp:211-214`、`tblastn_app.cpp:213-216`、`tblastx_app.cpp:132-135`、`blast_app_util.cpp:856-860` | 空の query は `Warning: [<program>] Query is Empty!` で終了コード 0。位置の無い stream（パイプ）は空とみなさない | 3 つの `search_cli`。パイプの空の query は明示的な拒否（D10、BLASTN と同じ） |
| `blast_app_util.cpp:888-899` | outfmt 13・14 を標準出力に出すと `Please provide a file name for outfmt 13.` | `app.rs` の `xinclude_check` |
| `blast_app_util.hpp:172-263` | 誤りの種類ごとの文言と終了コード（query/options 1、engine 3、書き込みの失敗 6、`std::exception` 255） | `cli.rs` の `NativeError`、`main.rs` の `exit_on_native_error`（3 つの program で呼ぶ） |
| `ncbiapp.cpp:1031-1044` ほか | app の層が環境と registry を読む | `main.rs` が 3 つの program で `check_ncbi_application_settings` を呼ぶ（S08+ の前は BLASTN だけ） |

## B. 引数の読み方

| NCBI | 振る舞い | LOSAT |
|---|---|---|
| `ncbiargs.cpp:118-129` | 整数は 10 進数、読めなければ `0x` の 16 進数 | `value_parsers.rs` の `ncbi_integer` を 3 つの program の全整数に使う（`blastn_count`、`nonnegative_ncbi_integer`、`protein_word_size` ほか）。制約のある引数は `ncbi_integer_at_least` |
| `ncbiargs.cpp:464`、`ncbistr.cpp:1312-1339` | 実数は `NStr::StringToDouble`：最初の文字が数字・小数点・符号でなければ誤り、それ以外は `strtod`（`+inf`・`+nan`・`1e400` を読む） | `ncbi_string_to_double`・`ncbi_double`（`blastp_real`・`tblastn_real`・`tblastx_real`）。16 進数の実数と `1e` の形は明示的な拒否（D6、BLASTN と同じ） |
| `blast_args.cpp:578-583` | `-threshold` は 0 以上の実数（NaN は制約で落ちる） | `ncbi_threshold`（`blastp_threshold`・`tblastn_threshold_value`・`tblastx_threshold`） |
| `ncbiargs.cpp:489-497` | 真偽値は `NStr::StringToBool`（`true/t/yes/y/on/1` と否定、大文字小文字を区別しない） | `ncbi_boolean`（TBLASTN の `-soft_masking`・`-sum_stats`） |
| `blast_args.cpp:387-408` | `-seg` は filtering の handler が読む。`no`・`yes` 以外は 1 つの空白で 3 つに分け、数でなければ `Invalid input for filtering parameters`、3 つでなければ `Invalid number of arguments to filtering option`（終了コード 1） | `app.rs` の `parse_seg_option`（3 つの program が共有。TBLASTN・TBLASTX の既定値は `12 2.2 2.5`） |
| `blast_args.cpp:834-892` | `-comp_based_stats` は最初の文字だけで決める（`0Ff` 0、`1` 1、`2DdTt` 2、`3` 3、それ以外は 0）。blastp だけ 2 文字目の `u`・`U` で unified P。`-ungapped` と 0 以外の組は `Composition-adjusted searched are not supported with an ungapped search…` | `app.rs` の `parse_comp_based_stats` |
| `blast_args.cpp:105` | `-task` は大文字小文字を区別する集合（blastp・blastp-fast・blastp-short、tblastn・tblastn-fast） | clap の `value_parser`（構文の誤りは承認済みの例外 1） |
| `ncbiargs.cpp:2866-2872` | `--` の後は位置の引数（BLAST の program には無い）。最後の `--` は何もせず、後ろに語があれば USAGE の誤り | `cli.rs` の `try_parse_from` が BLASTN・BLASTP・TBLASTN・TBLASTX の最後の `--` を落とす（S08+b、第 2 回の監査 R2c-2）。後ろの語は引数の誤り（承認済みの例外 1）。BLASTX は変えない |
| `tabular.cpp:70-99,1393-1408`、`format_flags.cpp:41-195` | custom の field は 1 つの空白で分け、名前に完全に一致するものだけを足す（`std` は既定の 12、`-<名前>` は消す）。知らない名前は黙って捨て、何も残らなければ既定 | BLASTP の `parse_blastp_tabular_fields`・`blastp_tabular_field`。NCBI が書き LOSAT が書かない field（`qgi`・`sallseqid`・`staxid`・`qcovs` など 20）と `delim=` は明示的な拒否。TBLASTN・TBLASTX は custom の指定を拒否する（S08 から） |

## C. task の既定値

| NCBI | 振る舞い | LOSAT |
|---|---|---|
| `blast_options_handle.cpp:381-402`、`blast_prot_options.cpp:56-82` | blastp：word size 3、threshold 11、window 40、BLOSUM62 11/1、e-value 10、cbs 2。blastp-fast：word size 5、compressed lookup、threshold 20。blastp-short：word size 2、PAM30 9/1、e-value 20000 | `BlastpTaskOptions::create`。blastp-short は word size 2 の lookup table で走る（線 NP の SC3、§K） |
| `blast_options_handle.cpp:436-447`、`tblastn_options.cpp:54-85` | tblastn：threshold 13、sum statistics、cbs 2、genetic code 1。tblastn-fast：word size 5、compressed lookup、threshold 20 | `TblastnArgs::check_options` |
| `blast_options_local_priv.hpp:612-619` | `CBlastOptionsLocal::SetWordSize`：compressed lookup で word size ≤ 4 なら通常の lookup に、通常の lookup で > 4 なら compressed に戻す（tblastn-fast の `-word_size 3`） | BLASTP の `set_word_size`、TBLASTN の `check_options` |
| `blast_args.cpp:288-301` | 蛋白の query で word size > 4 なら compressed lookup と threshold 19.3（> 5 で 21、> 6 で 20.25） | 同上 |
| `blast_args.cpp:586-623`、`blast_options.c:1174-1209` | `-threshold` を省くと、threshold の整数部が program の既定（blastp 11、tblastn 13）のときだけ行列の推奨値（翻訳した subject は +2）に置き換える | `protein_options.rs` の `suggested_threshold`（`SuggestionProgram`） |
| `blast_args.cpp:485-497`、`blast_options.c:1123-1172` | `-window_size` を省くと行列の推奨値 | `suggested_window_size` |
| `blast_args.cpp:251-286` | `-matrix` を与えると、`-gapopen`・`-gapextend` を省いた側は行列の表の `BLAST_MATRIX_BEST` の行の値 | `protein_gap_existence_extend_params`（表の 2 行目から探す） |

## D. 引数の組の処理の順

- BLASTP（`blastp_args.cpp:44-120`）：Task、BlastDatabase、StdCmdLine、GenericSearch（e-value、gap、word size、threshold の変更）、Filtering（`-seg`）、MatrixName、WordThreshold、WindowSize、HspFiltering、QueryOptions、Formatting（他の program の形式、`Examining 5 or more matches is recommended`）、MT、Remote、CompositionBasedStats、Debug。
- TBLASTN（`tblastn_args.cpp:44-125`）：Task、BlastDatabase、StdCmdLine、GenericSearch、GeneticCode（db）、Gapped、LargestIntron、Filtering、MatrixName、WordThreshold、HspFiltering、WindowSize、QueryOptions、Formatting、MT、Remote、CompositionBasedStats、PsiBlast、Debug。
- TBLASTX（`tblastx_args.cpp:44-118`）：BlastDatabase、StdCmdLine、GenericSearch、LargestIntron、Filtering、MatrixName、WordThreshold、HspFiltering、WindowSize、QueryOptions、GeneticCode（query、db）、Formatting、MT、Remote、Debug。

LOSAT は誤りを出す handler だけを同じ順に置いた（filtering、formatting、composition、Validate）。

## E. `BLAST_ValidateOptions`（`blast_options.c:1749-1810`）

| NCBI | 振る舞い | LOSAT |
|---|---|---|
| `blast_options.c:913-943` | gapped の検索で行列と gap の組を表から探す（blastp・tblastn は IDENTITY も可）。行列が無ければ `BLAST_PrintMatrixMessage`（9 の行列の一覧、`snprintf` の 1024 バイト）、組が無ければ `BLAST_PrintAllowedValues`（2048 バイト） | `protein_options.rs` の `karlin_blk_gapped_load_from_tables`・`print_matrix_message`・`print_allowed_values`、表は `protein_tables.rs`（`gen_protein_tables.py` で `blast_stat.c` から生成、`--check` で一致を確かめる） |
| `blast_options.c:1303-1395` | threshold ≤ 0 は `Non-zero threshold required`。blastp・tblastn・blastx は word size > 7 で `Word-size must be less than 8…`、> 5 で compressed でなければ、compressed で 5〜7 でなければ誤り。tblastx は > 4 で `Word-size must be less than 6 for protein comparison` | `validate_protein_options`（BLASTP と TBLASTN が共有）、TBLASTX の `check_ncbi_options` |
| `blast_options.c:1518-1523` | e-value ≤ 0（cutoff の option は無い）は `expect value or cutoff score must be greater than zero` | 同上 |
| `blast_options.c:1783-1795` | IDENTITY で word size > 5 は誤り | 同上 |

## F. lookup の threshold と `(Int4)` の変換

| NCBI | 振る舞い | LOSAT |
|---|---|---|
| `blast_aalookup.c:245` | 通常の lookup の threshold は `(Int4)opt->threshold`。x86-64 の `cvttsd2si` は範囲の外と inf で `INT_MIN`（全ての word が隣接語になる） | BLASTP・TBLASTX の lookup で `core/blast_util.rs` の `ncbi_int4_from_double`（D4） |
| `blast_aalookup.c:1292` | compressed lookup は `(Int4)(kMatrixScale * opt->threshold)`（100 倍） | BLASTP の `try_build_blosum62_compressed_lookup`（BLASTX は従来どおり） |
| `blast_aalookup.c:759-768` | overflow の cell の bank は 1024 個。release build に ASSERT は無く、使い切ると `overflow_banks` の外に書いて heap を壊す | 使い切る表は `overflow_banks_exhausted` にし、BLASTP は明示的な拒否（NCBI の欠陥、D3）。BLASTX は従来の panic のまま |
| `blast_parameters.c:457-466`、`blast_kappa.c:2372-2384` | 予備と最後の gapped の X-drop は `(Int4)` の `MAX(double, double)` | TBLASTN の `local_extension_final_xdrop`・`local_kappa_redo_params`・予備の X-drop（`-xdrop_gap 1e9` の panic と `-xdrop_gap_final 1e9` の差を直した。`-comp_based_stats 0` の差は下の fence の行） |
| `blast_hits.c:1224-1228`、`blast_traceback.c:425-433,1651-1686` | 部分翻訳（HSP の前後 99 塩基）の両端に fence（先頭からの翻訳も左端に）。traceback が fence に触れると subject を全翻訳でやり直し、`stat_length` は最後に翻訳した長さ | TBLASTN の `TargetTranslation::get`（`base` は符号付き、先頭からの窓の fence は位置 −1）。第 1 回の監査 TN-1（`-comp_based_stats 0` の小さい X-drop で e-value が違った） |
| `blast_extend.c:52-57` | 対角の表の長さは query の長さ＋window を超える 2 の冪。和が 2^30 を超えると `Int4` で終わらないか回り込む | BLASTP・TBLASTX・TBLASTN・BLASTX は明示的な拒否（D8・D11、`app.rs` の `check_diag_table_window`。TBLASTN は 2027-01-01 から、前のバッチの報告の後。BLASTX も 2027-01-01 から同じ確認と文） |

## G. hit list の大きさ

| NCBI | 振る舞い | LOSAT |
|---|---|---|
| `blast_hits.c:43-70` | 予備の hit list の大きさは `int` で計算して折り返す（cbs ありで 500 以下は 1050、それ以外は 2h+50。cbs 無しは MIN(MAX(2h,10), h+50)） | TBLASTN は BLASTN の `get_prelim_hitlist_size` を使う。線 O1c から大きさは 64 bit で計算し、NCBI の `int` を超える大きさ（NCBI は回り込むか落ちる）も全 hit を残す（PD-LOSAT-NCBI-DEFECTS の例外 19。拒否はなくなった） |
| `blast_args.cpp:2894-2978` | `-max_target_seqs` は hit list と outfmt 0 の説明・alignment の数を決める | 3 つの program |

## H. 報告

| NCBI | 振る舞い | LOSAT |
|---|---|---|
| `blast_format.cpp:2266-2285` | epilog の `Matrix:` は入力どおりの名前、threshold は double を C++ の stream の既定（`%g`、`inf`） | BLASTP・TBLASTN の `matrix_name`、`BlastpPairwiseReport.word_threshold: f64`・TBLASTX の `TblastxPairwiseReport.word_threshold: f64`、`cpp_default_double`（inf・nan を足した） |
| `blast_seqalign.cpp:672-674,1484-1490` | 得点 0 の HSP は Seq-align にならず、どの報告にも出ない。HSP が全て得点 0 の subject は報告に出ない | BLASTP（最終の hit list から除く）、TBLASTN（`drop_zero_score_hsps`） |
| `blast_format.cpp:1547-1581`、`blast_aux.cpp:936-951`、`showalign.cpp:2518-2521,4305-4318` | outfmt 0 は SEG で mask した query の列を小文字にする（query 全体を覆う mask は出さない。中線は大文字で比べる） | BLASTP の `masked_query_rows`、`write_alignment_with_sequences` の中線 |
| `blast_kappa.c:331-342`、`showalign.cpp:3599-3604` | `Method:` は HSP ごとの行列の調整の規則 | BLASTP（S08+ の最初のコミット `68469680b`） |
| `blast_format.cpp`（`PrintProlog`） | prolog は最初の query の batch を読む前に書く | BLASTP・TBLASTN の `write_*_pairwise_prolog`（`BATCH_SIZE=0` の経路） |

## I. 環境

| NCBI | 振る舞い | LOSAT |
|---|---|---|
| `blast_app_util.cpp:204-210,732-737` | `BL2SEQ_LEGACY`（subject ごとの検索と bl2seq の報告）、`PRE_FETCH_SEQS_LIMIT`（`int` でなければ例外） | `app.rs` の `check_unsupported_environment`（TBLASTX から共有に出し、BLASTP・TBLASTN でも呼ぶ。明示的な拒否） |
| `blast_stat.c:922-923` | `OLD_FSC` があると Gumbel の block（有限の長さの補正）を作らない | `check_old_fsc`（BLASTP・TBLASTN。明示的な拒否） |
| `blast_input_aux.cpp:85-135` | `BATCH_SIZE`（blastp 10000、tblastn 20000、tblastx 10002）。0 は最初の batch が空で、prolog の後に `Empty CBlastQueryVector`（終了コード 3）。`int` でなければ例外 | `query_batch_size`。0 は NCBI と同じ（BLASTP・TBLASTN・TBLASTX）、`int` でない値は明示的な拒否 |
| `split_query_cxx.cpp:55-61`、`local_blast.cpp:98-103` | `CHUNK_SIZE`・`OVERLAP_CHUNK_SIZE`（翻訳する query は 3 の倍数） | `check_query_split_environment(program, translated_query)` |
| `blast_hits.c:43-70`、`blast_hspstream.c:816-864` | `ADAPTIVE_CBS` | BLASTP は予備の大きさを移植済み、TBLASTN は明示的な拒否 |

## J. 入力

| NCBI | 振る舞い | LOSAT |
|---|---|---|
| `fasta.cpp:967-979` | 蛋白の残基でない文字は警告して落とす | `blastn/input.rs` の `check_protein_input_of`・`check_protein_residues_of`（明示的な拒否。BLASTP の query・subject、TBLASTN の query） |
| `fasta.cpp:375-384` ほか | 核酸の subject：最初の定義行の前の空行と注釈、IUPAC でない残基、中身の無いレコード、`U`、題の警告 | `read_nucleotide_subjects`（TBLASTN は S08+ で TBLASTX と同じ読み方になった。最初の作業 2） |

## K. LOSAT が対応する値と拒否する値（S12 の検索画面の入力）

明示的な拒否の文言は全て「… is not supported by LOSAT's <PROGRAM>」（LOSAT Web の adapter が自分で拒否する option は「… is not supported by LOSAT Web: …」。`-out`・`-outfmt`・`-num_descriptions`・`-num_alignments`）。

**BLASTP**：対応する値は、`-task blastp`・`blastp-fast`・`blastp-short`（PAM30 9/1、word size 2、threshold 16、window 15、e-value 20000。線 NP の SC3）、IDENTITY 以外の NCBI の 8 行列（BLOSUM45・BLOSUM50・BLOSUM62・BLOSUM80・BLOSUM90・PAM30・PAM70・PAM250）と各行列の NCBI の表の全 gap 組（BLOSUM62 は 11/1 のほか 11/2・10/2・9/2・8/2・7/2・6/2・13/1・12/1・10/1・9/1、どの行列も表の 0 行目の 32767/32767。Karlin と Gumbel は表の行、線 NP の SC2a・SC2b）、word size 2・3（2 は線 NP の SC3）と compressed の 5（`-task blastp-fast` か `-word_size 5`）、threshold は任意の正の実数（`+inf` を含む。compressed で overflow の bank を使い切る値は拒否）、`-window_size` は 0 以上の整数（0 は one-hit。query の batch の長さとの和が 2^30 を超える値は拒否、D11）、`-comp_based_stats` は mode 2（`2`・`D`・`d`・`T`・`t` と、それで始まる任意の文字列）と mode 0（`0`・`F`・`f` と、`1`・`2`・`3`・`D`・`d`・`T`・`t` 以外で始まる任意の文字列と空。NCBI の通常の traceback `Blast_TracebackFromHSPList`、線 NP の SC4a）、`-seg`（`no`・`yes`・3 つの値）、`-evalue`（正の実数と NaN。無限大（`+inf`・`1e999`）とちょうど DBL_MAX は composition の redo のある mode 1〜3 で拒否し mode 0 では実行、D12。無限大と NaN は 2026-11-28 の線 RG の項目 X-evalue-nan から）、`-max_target_seqs`（予備の hit list の大きさが NCBI の `int` を超える値も、線 O1c から全 hit を残す。NCBI は 2147483624 以上で 2〜48 に回り込み、その下では落ちる。PD-LOSAT-NCBI-DEFECTS の例外 19）・`-max_hsps`（1 以上）、`-outfmt` の 0・6・7（NCBI の書き方。6・7 は LOSAT が書く field の custom の指定）。拒否する値は、行列 IDENTITY、word size 4・6・7、`-comp_based_stats` の 1・3 と unified P（`u`）、`-ungapped`、`-use_sw_tback`、§B の field と `delim=`、NCBI の blastp の option のうち LOSAT に無いもの（`cli.rs` の `is_unported_blastp_arg`：`-db` の一族、`-culling_limit`、`-best_hit_*`、`-subject_besthit`、`-lcase_masking`、`-soft_masking`、`-xdrop_*`、`-searchsp`、`-dbsize`、`-qcov_hsp_perc`、`-query_loc`、`-subject_loc` ほか、`-h`、`-version`）、`-num_descriptions`・`-num_alignments`（O1b：LOSAT Web の 1 回の search は `-outfmt` 0・6・7 を書き、NCBI はこの 3 つに別の hit list の大きさを導くので、adapter の `parse` が早く拒否する。CLI は受け付ける）、NCBI C++ Toolkit の option（`-help-full`・`-xmlhelp`・`-logfile`・`-conffile`・`-version-full*`。4 つの program）。

**TBLASTN**：対応する値は、`-task tblastn`、NCBI の表の 9 つの行列（BLOSUM45・50・62・80・90、PAM30・70・250、IDENTITY。大文字小文字を区別しない）と表の全 gap 組（`-gapopen`・`-gapextend` の既定は行列の BEST の組）、word size 2〜4 と compressed の 5〜7（`-task tblastn-fast` を含む。IDENTITY を除く、系列 SC の SC11）、threshold は任意（既定は行列の推奨値 + 2。compressed では word size の 19.3・21・20.25、tblastn-fast の 20）、window は 1 以上（既定は行列の推奨値。query の batch の長さとの和が 2^30 を超えるものは明示的な拒否、D8・D11）、cbs 0 と 2（IDENTITY は NCBI と同じく mode 0 にし、最初の query の batch の query ごとに警告を出す。NCBI の reset は後の batch の option に残る。系列 SC の SC1）、`-db_gencode`（承認済みの例外。32 を含む）、`-seg`、`-soft_masking`・`-sum_stats`（NCBI の真偽値）、`-lcase_masking`、`-xdrop_gap`・`-xdrop_gap_final`（任意の実数。巨大な値も NCBI が触れる DP の cell だけを書く、S08+a の TN-4）、`-evalue`（正の実数と NaN。無限大とちょうど DBL_MAX は composition の redo のある mode 1〜3 で拒否し mode 0 と `-ungapped` では実行、D12。無限大は 2026-11-28 の線 RG の項目 X-evalue-nan から）、`-max_target_seqs`（予備の大きさが NCBI の `int` を超える値も、線 O1c から全 hit を残す。PD-LOSAT-NCBI-DEFECTS の例外 19）、`-outfmt` の 0・6・7（custom の指定は拒否）。拒否する値は、IDENTITY での compressed の lookup（NCBI が SIGSEGV で落ちる）、`-window_size 0`（one-hit）、IDENTITY 以外の行列での `-comp_based_stats` の 1・3、`-ungapped`、`-max_intron_length` の 0 以外、NCBI の tblastn の option のうち LOSAT に無いもの（`is_unported_tblastn_arg`：`-db`・`-in_pssm`・`-remote`・`-subject_loc`・`-use_sw_tback`・`-xdrop_ungap`・`-max_hsps`・`-culling_limit` ほか）、`-num_descriptions`・`-num_alignments`（O1b：LOSAT Web の 1 回の search は `-outfmt` 0・6・7 を書き、NCBI はこの 3 つに別の hit list の大きさを導くので、adapter の `parse` が早く拒否する。CLI は受け付ける）。

**TBLASTX**：対応する値は、word size 2〜4（NCBI と同じ。2 と 4 は線 NP 系列 SC の SC10）、threshold は任意の正の実数（`+inf` を含む）、`-window_size` の 1 以上（query の batch の翻訳の長さとの和が 2^30 を超える値は拒否、D8・D11）、`-seg`、`-query_gencode`・`-db_gencode`（承認済みの例外）、`-culling_limit`（0 以上。S08+ で移植）、`-matrix`（NCBI の 9 つの matrix。大文字小文字を区別せず、名前は入力のまま epilog と XML に出る。`-threshold`・`-window_size` の既定は matrix の推奨値（threshold は推奨値 + 2）。XML 系（5・13〜16）は小文字の名前を rc 3 の `unsupported score matrix` で止め、未知の名前は rc 3 の `Unknown error code -1`。`IDENTITY` で始まるそれ以外の名前は NCBI が abort するので LOSAT は rc 1 で拒否する。SCT の SC7。`LOSAT/tests/tblastx_matrix.rs`、`option_sweep.py --sets matrix`）、`-evalue`、`-max_target_seqs`、`-outfmt` の 0・6・7（custom の指定は拒否）。拒否する値は、`-window_size 0`、NCBI の tblastx の option のうち LOSAT に無いもの（`is_unported_tblastx_arg`：`-max_hsps`・`-sum_stats`・`-lcase_masking`・`-soft_masking`・`-strand`・`-max_intron_length`・`-xdrop_ungap`・`-best_hit_*`・`-subject_besthit` ほか）、`-num_descriptions`・`-num_alignments`（O1b：LOSAT Web の 1 回の search は `-outfmt` 0・6・7 を書き、NCBI はこの 3 つに別の hit list の大きさを導くので、adapter の `parse` が早く拒否する。CLI は受け付ける）。

## L. TBLASTX の culling（範囲 XC）

`hspfilter_culling.c` を移植した（`algorithm/tblastx/hsp_culling.rs`、`08396413b`）：予備の段の writer は merit を N+3（N > 1。`Int4` で折り返す）にして全 subject の HSP を context ごとの 1 つの木に入れ、hit list の切り詰めは traceback の段で行い、pipe の段は merit N で e-value の順（`report.rs` の `culled_hit_order`）。NCBI の fixture 98 件のうち 81 件が一致、残りは LOSAT に無い option（`-max_hsps`・`-best_hit_*`・`-subject_besthit`）と引数の誤り（例外 1）。

## M. 承認済みの例外と判断

- D1：TBLASTX の `-culling_limit` を移植（NCBI は決定的）。D3：NCBI が落ちる組（IDENTITY の word size 5・6、`-use_sw_tback -ungapped -cbs 0`、compressed の lookup の bank の使い切り、予備の hit list の大きさが正でない値）は明示的な拒否。D4：`double` から `Int4` への未定義の変換は x86-64 の `cvttsd2si`（`INT_MIN`）を再現。D5：unified P は 2026-11-20 の線 RG の X5 から受ける（それまでは NCBI の結果が実行ごとに変わるので拒否）。次の query がある query は NCBI の値、batch の最後の query は自身の値（PD-LOSAT-NCBI-DEFECTS の例外 16、Owner の承認 2026-11-20「Q1=A」= 問い Q-X5 の A）。拒否が残るのは、探索空間の無い query が次に来る batch（`-searchsp` が無いか 0）だけ。D6：実数は NCBI の `CArg_Double` の書き方、16 進数の実数は拒否。D7：未知の行列と `-ungapped` は NCBI の engine error（2026-11-21 に線 O4c で TBLASTN の `-ungapped` とともに実装。IDENTITY で始まり表の無い名前と、NCBI が見つける行列の file は NCBI が abort するので拒否）。D8：query の長さ＋window が (2^30, 2^31−1] で NCBI が止まらない組は拒否（第 1 回の監査の後に実装、`check_diag_table_window`）。D9：`-remote`・`-db` の一族・検索の戦略・`-html`・`-parse_deflines`・隠れた toolkit の option・`-version` は拒否、`-h`・`-help` は LOSAT の help（例外 1）。D10：パイプの空の query は拒否。D11（第 1 回の監査 TX-1）：query の長さ＋window が 2^31 − 1 を超えると NCBI の `Int4` が回り込み、対角の表が 1 つの cell になり、後の offset も回り込んで hit が無い（決まった結果）。実用が無く再現の費用が高いので、DW-16 の扱いで明示的な拒否（D8 と合わせて和が 2^30 を超える値。BLASTP・TBLASTX）。D12（第 1 回の監査 BP-4・TN-6）：無限大の `-evalue`（`+inf`、`1e999`）で NCBI の blastp と tblastn は入力によって SIGSEGV（300 の subject、compressed の lookup）。LOSAT はいつ落ちるかを事前に知れないので、明示的な拒否（D3 の扱い。有限の `1e308` は実行し NCBI と一致）。S08+b の第 2 回の監査（R2b-1）で、有限の DBL_MAX（`1.7976931348623157e308`）でも同じく落ちることが分かった（全ての HSP が落ちた list の最良の e-value は DBL_MAX のままで、blast_kappa.c:409・3687 の `best_evalue <= expect_value` が真になり、空の list を hit list に入れて blast_hits.c:3266 で最初の HSP を読む）ので、拒否を DBL_MAX 以上の値に広げた（`141e49567`。1 つ下の `1.7976931348623156e308` は実行し NCBI と一致）。推奨の別案は、近い有限の値の NCBI の出力と一致を確かめた LOSAT の結果を承認済みの例外にすること（DW-15）。D11・D12 は保守者が 2026-10-05 に記録どおり承認した（計画 DW-19。D12 は拒否のまま）。2026-11-21 の見直し（線 O4c の review の D1。ad-O4c-1 の Owner-delegated の決定）：落ちる原因は composition の redo（blast_kappa.c:409・3687）なので、ちょうど DBL_MAX の拒否は redo のある mode 1〜3（IDENTITY の reset の後）に限り、redo の無い検索（`-comp_based_stats 0`、`-matrix IDENTITY`、TBLASTN の `-ungapped`）は実行する。NCBI BLAST+ 2.17.0 はそこで空の list を hit list に入れず、`1.7976931348623156e308` と同じ行を出す（`e2e_many_subject` で blastp・psiblast・tblastn の gapped と ungapped、manifest の行 `*.emax.*`。同じ入力の mode 2 は rc 139）。無限大は全ての mode で拒否のまま（blast_stat.c:4059-4061 で e-value の score の cutoff が 0 の対数の `Int4` への範囲外の変換になる）。判定は 1 か所（`blastinput/protein_options_check.rs` の `check_evalue_limit`。BLASTP・PSIBLAST・TBLASTN。RPSBLAST は 2026-11-28 から対象外）。TBLASTX は無限大の `-evalue` で NCBI も一致するので受け付ける。2026-11-28 の見直し（線 RG の項目 X-evalue-nan、ad-RG-XT-9 の Owner-delegated の決定）：無限大の拒否も redo のある mode 1〜3 に限り、redo の無い検索は実行する（NCBI の cutoff は、どの得点も届かない e-value のもの：`BLAST_Cutoffs` は 1、Spouge の探索は 0。HSP は落とされない）。BLASTX も同じ判定（`check_evalue_limit`。DBL_MAX も redo のある mode で拒否する。それまで BLASTX は DBL_MAX を redo とともに実行していたが、NCBI の blastx も `-sum_stats false` で落ちる：`e2e_protein_query.faa` の 2 番目の蛋白質を逆翻訳した query で `e2e_many_subject.faa` の 300 の subject、DBL_MAX と `+inf` で rc 139、1 つ下の値は実行）。RPSBLAST と RPSTBLASTN は redo があっても無限大と DBL_MAX を実行する（RPS の traceback は redo に sequence source を渡さず、HSP の無い list を hit list の前に捨てるので NCBI は落ちない、blast_traceback.c:1238-1275。`composition_redo_reads_empty_lists`）。NaN は全ての program で NCBI と同じく実行する（RPS の redo は有意でない list を正規化せずに返す：得点は 32 倍のまま、bit score 0、Seq-align の num_ident 0。PD-LOSAT-NCBI-DEFECTS 1.140、行 `db.evnan.*`）。
- D13（S08+a、RP-4 の query の分割）：BLASTP と TBLASTN は、NCBI が分ける query の batch を NCBI と同じ chunk で検索する（`s08pa/NOTES.md`）。NCBI が落ちる分割の設定（chunk をもう一度分けるほど重なりが大きい `CHUNK_SIZE`・`OVERLAP_CHUNK_SIZE`：NCBI は null の参照の CCoreException。batch を分ける負の `CHUNK_SIZE`）は、BLASTP と TBLASTN で明示的な拒否（D3 の扱い）。BLASTN は前者を承認済みの例外 1（`PD-LOSAT-NCBI-DEFECTS`）で一度だけ検索している。推奨：このまま（例外を BLASTP・TBLASTN に広げない）。保守者が 2026-10-05 に承認した（DW-19）。
- D14（S08+a、BP-8 の残り）：NCBI の argv の前処理（ncbiapp.cpp:926-1001）は `--` までの全ての語を調べ、option の値の位置の `-version`・`-version-full*` でも version を出して終了 0、`-dryrun` を取り除き、`-logfile`・`-conffile` は次の語を値に取る。LOSAT は D9 の範囲として、値の位置のこれらの語も option の位置と同じ文言で明示的に拒否する（`cli.rs` の `ncbi_preparsed_toolkit_word`、4 program とアダプタの `validate`）。推奨：このまま。保守者が 2026-10-05 に承認した（DW-19、`PD-LOSAT-CLI-NONSEARCH-DIFFERENCES` 版 1.4）。
- D15（S08+b、第 2 回の監査 R2A2-2）：BLASTP の one-hit（`-window_size 0`）と低い `-threshold`（1〜3）の一部の検索で、NCBI は負の長さの `BlastGetStartForGappedAlignment`（blast_gapalign.c:3393-3416）が 11 文字の窓を配列の外まで読み、その値で行列を引いて SIGSEGV で落ちる（無作為の 5,000 の組のうち 21）。LOSAT は配列の外を NULLB として読み（`blastp_get_start_for_gapped_alignment_int4_length`）、NCBI を `valgrind -q` の下で走らせた出力と 21 件ともバイト一致する。NCBI の不具合の方針（確かめられる妥当な結果は承認済みの例外）に当たるので、LOSAT の結果を出したままにした。推奨：承認済みの例外（`PD-LOSAT-NCBI-DEFECTS`）。別案は明示的な拒否（窓が配列の外を読む検索）。保守者が 2026-10-05 に承認済みの例外にした（DW-19、`PD-LOSAT-NCBI-DEFECTS` 版 1.3 の例外 3、AGENTS.md）。
- TBLASTN の `-db_gencode` の承認済みの例外（`AGENTS.md`）：sweep の oracle（NCBI の `-db` の検索）は、NCBI の `-db` と `-subject` の結果が既定の遺伝暗号でも e-value・cbs によって違う（予備の cutoff と連結の違い）ため、厳密な oracle でない。TLOSAN Stage E/G の比較専用の C++ API の oracle（subject の検索の経路で、選んだ遺伝暗号を sequence source に与える。`docs/evidence/tlosan_stage_e/tblastn_stage_e_local_oracle.cpp`、[`gates/build_api_oracle.sh`](gates/build_api_oracle.sh) で Stage G の実行ファイルとバイト一致に作り直した）で確かめた：遺伝暗号 1 で CLI と一致（較正）、sweep の 27 の綴りの outfmt 0/6/7 の 81 件で LOSAT と一致（[`gencode_api/check.tsv`](gencode_api/check.tsv)、[`gencode_api_check.py`](gencode_api_check.py)）。

## N. 残り（S08+b の後）

第 1 回の監査の残り（TN-2・TN-4・TN-5・RP-4・`-out -version`）は S08+a が直し（§M の D13・D14、[`s08pa/NOTES.md`](s08pa/NOTES.md)）、第 2 回の監査の指摘は S08+b が直すか記録した（[`audit/ROUND2.md`](audit/ROUND2.md)）。出力に関わる残りは無い。次は資源・性能・文言と、保守者の確認。

- R2c-1（資源だけ）：TBLASTX の `-threshold` が `INT_MIN` になる値（`+inf` など、完全な近傍）で、LOSAT の記憶が NCBI の最大 2.3 倍（30 kb の query で NCBI 3.8 GB、LOSAT 8.7 GB。出力は同じ）。NCBI は tblastx の長い query を 10002 塩基の chunk（重なり 297）に分け、chunk ごとに lookup を作る（split_query_aux_priv.cpp の `SplitQuery_ShouldSplit`）。LOSAT の TBLASTX は分けない。NCBI の出力は chunk の大きさで変わらなかった（`s08pb/txsplit/`）ので、移すなら記憶のため。BLASTX も同じ分割（SX の指示書）。
- R2b-2（性能、実験用の環境変数だけ）：小さい `CHUNK_SIZE`（1、7）で LOSAT の TBLASTN は chunk ごとに NCBI の約 10 倍遅い（chunk ごとの `query_set_setup`）。既定では chunk は数個。
- 性能（前から）：TBLASTN の 300 の subject（`e2e_many_subject.fna`）で LOSAT は約 2〜4 秒、NCBI は 0.2〜0.4 秒（SD の成果物から同じ。V-PERF は変更前との比較なので退行ではない）。BLASTP の分割される batch（約 9,800 残基を超える query）は、全体の検索でも一度検索する（結果は捨てる）。
- R2c-3（文言）：TX-3 の拒否の文言が、標準入力が普通のファイルでも「such as a pipe」と言う。
- BLASTX と共有の箇所（SX）：`core/composition_adjustment/redo_alignment.rs` の `sort_unstable_by`（NCBI の安定な `qsort` に当たる）、compressed の lookup の走査の修正（R2A-1）と gapped DP の確保（TN-4）が BLASTX にも及ぶこと、最後の `--` は BLASTX に当てていない（[SX の指示書](../../losat_web_gui_sessions/session_sx_blastx_integration.md)）。
- 保守者の確認：D11〜D15 は 2026-10-05 に推奨の案で決まった（計画 DW-19）。残りは無い。
