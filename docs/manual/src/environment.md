# Environment variables

LOSAT reads environment variables and NCBI configuration files (`.ncbirc`, `<program>.ini`) like NCBI BLAST+ 2.17.0 except where noted. Listed settings match NCBI BLAST+ or stop the run. Most runs only need `BLASTDB`.

## When LOSAT refuses a setting

Refused settings exit with status 1, naming the variable or file and entry:

- **Program start (before output):** toolkit variables, `NCBI_CONFIG_*`, configuration files (`-version` answers first; `-h`/`-help` answer unless configuration load hits a refused file like UTF-16).
- **Opening `-db` (before empty-query exit):** `SEQ_ID_PREFER_ACCESSION_OVER_GI`, `SEQ_ID_AVOID_GI`, unreadable `[BLAST] BLASTDB` (also stops `-subject` reports looking up `taxdb.bti`: `sscinames`, `scomnames`, `sblastnames`, `sskingdoms`, `-outfmt 18`; singular `ssciname` and peers skip taxid-free `-subject` records).
- **Before searching (after options/inputs):** other search variables (`Query is Empty!`, exit status 0, runs first).
- **At a query batch:** query-splitting variables in `blastx` (each batch) and `tblastx`, and refused splitting values elsewhere (earlier batches or opening lines may already be written).

## Finding a database

| Variable or file | Values, default and effect |
| :--- | :--- |
| `BLASTDB` | `-db` search folders separated by `:` (`;` on Windows; default: unset). Order: current folder, `BLASTDB`, `[BLAST] BLASTDB` ([BLAST databases](databases.md#where-losat-looks-for-a-database); `losat blastdbcmd -show_blastdb_search_path`). Also locates `taxdb.bti` (with `taxdb.btd`), `taxonomy4blast.sqlite3`, `-gilist`, `-negative_gilist`, `-ipglist`, `-negative_ipglist`, `-seqidlist`, `-negative_seqidlist`, `-taxidlist` and `-negative_taxidlist`. |
| `.ncbirc`, `<program>.ini` | Configuration files (e.g. `blastn.ini`; `ncbi.ini` on Windows). Reads `[BLAST] BLASTDB` and `[BLAST] DATA_LOADERS` from the first matching file per name on the path, `<program>.ini` before `.ncbirc`. Unreadable files count as absent and stop searching later folders for that name. |
| `NCBI_CONFIG__BLAST__BLASTDB` | Environment override for `[BLAST] BLASTDB` before files (default: unset). |
| `[BLAST] DATA_LOADERS`, `NCBI_CONFIG__BLAST__DATA_LOADERS` | Active data loaders (default: unset; empty file value = unset). With none active (`none`, neither `blastdb` nor `genbank` case-insensitively anywhere, or empty `NCBI_CONFIG__BLAST__DATA_LOADERS`), bare Seq-id lines in `-query`/`-subject` read as FASTA text instead of failing. |
| `NCBI_CONFIG_PATH`, `NCBI`, `HOME`, `NCBI_DONT_USE_LOCAL_CONFIG` | Configuration search path: `NCBI_CONFIG_PATH` when set (empty element = default path; empty value = none), else current folder, home, `NCBI`, `/etc` (Windows folder on Windows), program folders. `NCBI_DONT_USE_LOCAL_CONFIG` omits current and home folders. |
| `NCBI_DONT_USE_NCBIRC`, `NCBI_CONFIG__NCBI__DONT_USE_NCBIRC` | Skip `.ncbirc` when set (default: unset). |

Home directory: `HOME` (empty = none) or account home (stops without `HOME` or an account entry); on Windows, `APPDATA` else `USERPROFILE`. Program directories: invoked executable's folder (via current directory or `PATH` if bare, e.g. a `blastn` symlink's folder), then `losat`'s folder if different (Windows: `losat`'s folder only).

## What a configuration file may hold

Any entry or `NCBI_CONFIG__<SECTION>__<NAME>` variable outside these stops the run:

- **Read:** `[BLAST] BLASTDB`, `[BLAST] DATA_LOADERS`, `[NCBI] DONT_USE_NCBIRC` (in `<program>.ini`, skips `.ncbirc`), `[WINDOW_MASKER] WINDOW_MASKER_PATH`.
- **Refused when active:** `[BLAST] MAX_SEQID_LENGTH` in `makeblastdb -parse_seqids` (non-zero or non-UTF-8; [below](#variables-that-losat-refuses)).
- **No-ops:** `[BLAST] BLASTMAT`, `BLASTDB_NUCL_DATA_LOADER`, `BLASTDB_PROT_DATA_LOADER`, `IGDATA`, `BLAST_USAGE_REPORT` (any value), `[NCBI] DATA`.

Syntax matches NCBI BLAST+ 2.17.0: comments, sections, pre-section entries ignored, backslash continuations, outer quotes, backslash escapes; `BLASTDB` and `WINDOW_MASKER_PATH` keep raw bytes.

### Malformed files and their messages

- **`.ncbirc`:** read once at configuration load (after `<program>.ini` and `-version`, before options including `-h`), matching `BLAST_USAGE_REPORT=false`. Malformed `.ncbirc` prints `Critical:` once and keeps entries above the error line.
- **`<program>.ini`:** malformed files exit with status 2 before options, printing the report twice. UTF-16 files and non-UTF-8 malformed lines are refused.
- **`-logfile FILE`:** receives configuration messages (`-logfile /dev/null` and `-logfile ""` discard them), except `blastn`, `blastp`, `blastx`, `tblastn` and `psiblast` send failed `<program>.ini` replays to stderr. Run messages go to `-logfile` in `tblastx`, `rpsblast` and `rpstblastn`, else stderr.
- **`-conffile FILE`:** replaces `<program>.ini` (bare names use the configuration path; directory paths open directly); non-files exit with status 255 before `-h`.
- **`-dryrun`:** loads configuration, enforces refusals (e.g. `[DEBUG]`), and stops after options.
- **`rpsbproc`:** sends log messages to `-logfile` and info, progress and dry-run status to stderr; malformed `.ncbirc` reports once at load like NCBI's 2025-05-13 Linux x64 build and continues.
- **Library calls:** every search and tool call checks `.ncbirc`, `<program>.ini` and `NCBI_*` at start, returning fatal startup errors.

## WindowMasker files of `blastn -window_masker_taxid`

`blastn -window_masker_taxid <taxid>` reads `<directory>/<taxid>/wmasker.obinary` (taxid `0` uses no WindowMasker and reads no file). First set wins (even empty); unset/empty means current folder:

1. `NCBI_CONFIG__WINDOW_MASKER__WINDOW_MASKER_PATH` (default: unset).
2. `WINDOW_MASKER_PATH` (default: unset).
3. `[WINDOW_MASKER] WINDOW_MASKER_PATH` in the first `.ncbirc` on the search path (read even when `<program>.ini` sets `[NCBI] DONT_USE_NCBIRC`; skipped by `NCBI_DONT_USE_NCBIRC` or `NCBI_CONFIG__NCBI__DONT_USE_NCBIRC`; `<program>.ini` ignored).

Any of `windowmasker`'s four counts formats (optimized binary, binary, optimized ascii, ascii) works. Missing/unreadable files stop at the first unmasked batch (exit status 3). `.ncbirc` re-reads per masked batch and split chunk, repeating malformed-file `[blastn]` warnings and keeping entries above the error line. Refused before output: ascii unit size 17–251; optimized ascii with an incomplete/non-numeric third (hash parameters) line; `.ncbirc` `[NCBI] .Inherits`; unreadable current folder.

## Variables that change a search or a report

`BATCH_SIZE`, `CHUNK_SIZE`, `OVERLAP_CHUNK_SIZE` and `PRE_FETCH_SEQS_LIMIT` take 32-bit signed integers (optional `+`/`-` and digits, no spaces); invalid values (`abc`, `1.5`, ` 5`, `5 `, `2147483648`) exit with status 255 naming the value (writing NCBI's error archive in `-outfmt 11`).

| Variable | Values, default and effect |
| :--- | :--- |
| `BATCH_SIZE` | Query letters per batch (default: NCBI's built-in size; ignored by `psiblast`). Non-numeric/empty stops before output (`blastn` after starting `-outfmt 0`). |
| `CHUNK_SIZE`, `OVERLAP_CHUNK_SIZE` | Long-query split size and overlap (default: unset; empty = unset). Non-numeric values stop at batch 1 after `-outfmt 0` headers and batch warnings (`blastn` checks `CHUNK_SIZE` before batch 1); `OVERLAP_CHUNK_SIZE` is ignored by `rpsblast`, `rpstblastn` (unsplit) and multi-query `blastx` batches. Non-multiple-of-3 `CHUNK_SIZE` in `blastx`/`tblastx` (not `rpstblastn`) exits with status 3 (`Split query chunk size must be divisible by 3`). Refused splits: negative chunk above negative overlap; overlap re-splitting a chunk (except `blastn`, [Differences](differences.md#query-chunks-that-ncbi-would-split-again)); non-multiple-of-3 `blastx` overlap with searchable subjects; queryless chunks (wrapped negative pairs, and any negative pair in `blastx`); and negative pairs leaving gaps (at the first searchable piece, in `blastn` after piece setup; normal report without searchable subjects/pieces; all-`N`/all-`X` batches unsplit). Earlier batches and batch-1 prologs flush before stopping, ahead of database/`-searchsp` errors. |
| `ARCHIVE_FORMAT` | `-outfmt 11` encoding: unset/empty (default) = text ASN.1; `bin*` (any case) = binary ASN.1; `xml` (any case) = XML; other values write no archive. |
| `ADAPTIVE_CBS` | Any value (including empty; default: unset) with composition-based statistics in `blastp`, `psiblast`, `rpsblast`, `blastx`, `tblastn`: preliminary hitlist grows to 1,500 (or `2 * hitlist + 50` from 1,000) and, for `-max_target_seqs` < 1,000, filters by E-value before final alignments except in `psiblast`. |
| `CTOOLKIT_COMPATIBLE` | Any value (default: unset): `-outfmt 0` prints `(bits)` instead of `(Bits)`. |
| `OLD_FSC` | Any value (including empty; default: unset): disables finite-size correction in `blastp`, `blastx`, `tblastn`, `psiblast` (every round), `rpsblast` (any `-searchsp`); no effect in `blastn`, `tblastx` or ungapped `blastx`. |
| `PRE_FETCH_SEQS_LIMIT` | With `-db`, max batch alignments prefetched (`0` = never; default: NCBI's built-in limit). Non-numeric/empty stops after batch 1 search before formatting (after `-outfmt 0` headers), unless `-outfmt 11` is the sole format outside `psiblast`. `blast_formatter` checks after archive results (non-numeric: exit 255; `2147483647` refused for `-outfmt` `0`–`5`, `8`, `9`, `12`, `13`–`16`; [blast_formatter](programs/blast_formatter.md#what-losat-refuses)). |

## makeblastdb

| `makeblastdb` variable | Values, default and effect |
| :--- | :--- |
| `TZ`, `TZDIR` | Time zone for database dates and logs. Unix/WASI ([below](#webassembly)) use `/etc/localtime` when `TZ` is unset. Windows ignores `TZDIR`, parsing `TZ` as `tzn[+\|-]hh[:mm[:ss]][dzn]` (hours west of UTC; `dzn` = US daylight rules) or using Windows settings. |
| `BLASTDB_LMDB_MAP_SIZE` | Version 5 LMDB map size (default: NCBI's built-in map size). |
| `MAX_LMDB_TXN_ENTRY`, `LMDB_MIN_SPLIT_SIZE`, `LMDB_SPLIT_CHUNK_SIZE` | Version 5 LMDB write-splitting thresholds (default: NCBI's built-in values). |
| `NCBI_MAKEBLASTDB_SKIP_UNVERIFIED_BIOSEQS` | Non-empty (default: unset) with `-input_type asn1_txt` or `asn1_bin`: skips `Unverified` `Bioseq` records and `nuc-prot` sets. |
| `NCBI_MAKEBLASTDB_DONT_SCAN_BIOSEQ_FOR_CFASTAREADER_USER_OBJECTS` | Non-empty (default: unset) with `-input_type asn1_txt` or `asn1_bin`: ignores `CFastaReader` `DefLine` user objects in favor of `Bioseq` descriptors (refused with `-input_type fasta`). |

## Temporary files

- **`TMPDIR`** (`TEMP`/`TMP` on Windows; default: system temp folder): fallback when inflating `.gz`, `.bz2` or `.zst` `-query`/`-subject` files cannot create an unnamed file beside the input ([Differences](differences.md#compressed--query--subject-and--in)). WASI has no `TMPDIR` and errors if the input folder is read-only.
- **Two-pass queries (`blastx`, `rpstblastn` with `-outfmt 5`, `13`, `14`, `15`, `16`):** read queries twice (checking titles, and `-parse_deflines` query scopes). Non-regular inputs (`-query -` or `-query /dev/stdin` on a pipe, FIFOs, `<(...)`, `/dev/null`; regular files including `-query - < file` read in place) copy to `TMPDIR` (`TEMP`/`TMP`), or the working directory on WASI; failure stops before searching with `unsupported BLASTX query input for -outfmt N: use a regular file` (`RPSTBLASTN` for `rpstblastn`).

## Variables that LOSAT refuses

| Variable | Scope | Effect in NCBI BLAST+ (refused by LOSAT) |
| :--- | :--- | :--- |
| `BL2SEQ_LEGACY` | `-subject` searches | Legacy per-subject bl2seq report. |
| `SEQ_ID_PREFER_ACCESSION_OVER_GI`, `SEQ_ID_AVOID_GI` | Searches on `-parse_seqids` `-db` | Changes displayed sequence ID. |
| `NCBI_MAKEBLASTDB_DONT_SCAN_BIOSEQ_FOR_CFASTAREADER_USER_OBJECTS` (non-empty) | `makeblastdb -input_type fasta` | Alters FASTA titles with tabs, Ctrl-A or trailing spaces. |
| `NCBI_CONFIG__BLAST__MAX_SEQID_LENGTH`, `[BLAST] MAX_SEQID_LENGTH` (non-zero convertible) | `makeblastdb -parse_seqids` | Caps parsed Seq-id length. |
| `OBJECTS_PACK_TEXTID`, `OBJECTS_PACK_GENERAL` (any value) | Every program (stops at startup) | Alters Seq-id and `-mask_data` matching. |
| `OBJECTS_SEQ_DESCR_ALLOW_EMPTY` (any value, archive input) | `rpsbproc` | Alters object-stream reading. |
| Other `NCBI_CONFIG_*` / `NCBI_CONFIG__*` | Every program (stops at startup) | Unsupported NCBI configuration entries. |

**Matrix files:** non-built-in `-matrix` names (ungapped `tblastx`, and `blastx`/`blastp`/`tblastn` `-ungapped -comp_based_stats 0`) are checked in upper case under `NCBI_DATA_PATH`, `[NCBI] Data`, `BLASTMAT`, `BLASTMAT/nt` and `./data`: readable files are refused before searching; missing/unreadable files fail with `Unknown error code -1`.

## Variables that LOSAT does not read

- `BLAST_USAGE_REPORT`, `NCBI_CONFIG__BLAST__BLAST_USAGE_REPORT`, `[BLAST] BLAST_USAGE_REPORT` (no telemetry or pre-startup `.ncbirc` read).
- `DIAG_*`, `ABORT_ON_THROW`, `DEBUG_STACK_TRACE_LEVEL`, `EXCEPTION_STACK_TRACE_LEVEL`, `NCBI_ABORT_ON_COBJECT_THROW`, `NCBI_ABORT_ON_NULL`, `LOG_TRUNCATE`, `LOG_NOCREATE`, `LOG_PERFLOGGING`, `THREAD_STACK_SIZE` (`[DEBUG] DIAG_POST_LEVEL` and `NCBI_CONFIG__DEBUG__DIAG_POST_LEVEL` remain refused).
- `GETURL_DEBUG` (`-html` `REGISTRY: <path>`), `OBJMGR_*` (default cache sizes assumed), `IGDATA` (`igblastn`/`igblastp`), `BLAST_MT_QUERY_BATCH_SIZE` (`-mt_mode 1`; LOSAT writes `-num_threads 1` output), `SERIAL_VERIFY_DATA_READ`, `SERIAL_VERIFY_DATA_GET`, `SERIAL_VERIFY_DATA_WRITE` (default checks always run).

## WebAssembly

- **WASI (`losat.wasm`):** enters `PWD` at startup (default `/`, for relative paths and `makeblastdb`'s `New DB name:`) and reads `TZ`, `TZDIR`, `/etc/localtime` and `/usr/share/zoneinfo` from the host (default UTC; [Platforms and WebAssembly](platforms.md)).
- **LOSAT Web:** sets only the `-window_masker_taxid` folder; other variables here do not apply. Registered `.ncbirc`, `<program>.ini` and `-conffile` files act as working-folder files. `-logfile` and `-export_search_strategy` resolve against run files and emit downloadable files (normalized CLI names like `s.asn` for `./s.asn`; `/dev/null` emits none; `..` climbs out of host paths like `-logfile /etc/passwd/../../tmp/x` succeed, while missing run subfolders like `out/s.asn` or folder names fail). `-export_search_strategy` refuses stdout (`-`, `/dev/stdout`, `/dev/fd/1`), stderr, system devices/files, and any read/checked file (`-query`, `-subject`, `-in_pssm`, `-in_msa`, `-window_masker_db`, `-db`, `-filtering_db`, filter lists, `.ncbirc`, `-conffile`, even if missing); sharing a name with `-logfile`, `-out_pssm` or `-out_ascii_pssm` leaves the single CLI file (`-logfile L -export_search_strategy L` emits strategy `L`).

## Development variables (unsupported)

Every `LOSAT_*` variable (`LOSAT_X_*`, `LOSAT_TIMING`, `LOSAT_X_STATS`, `LOSAT_X_REACH`, `LOSAT_DEBUG_*`, `LOSAT_TRACE_*`), `BLEMIR_DEBUG`, `BLEMIR_DEBUG_WINDOW`, and Cargo features `diagnostics`, `xstats`, `blastx-worker-probe`, `tblastx-wasm-scalar` are unsupported development knobs outside release testing (leave unset in production): `LOSAT_X_*` switches default on (`0` = off); others default off (any value, even `0`, turns on, writing stderr or disabling fast paths like `tblastx` pipelining under `LOSAT_DEBUG_*`); diagnostic variables without `diagnostics` warn on stderr and are ignored ([docs/agents/diagnostics.md](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/agents/diagnostics.md)).
