<!-- description: Configure LOSAT with environment variables and .ncbirc or .ini files, including BLASTDB, BATCH_SIZE, CHUNK_SIZE, ARCHIVE_FORMAT, TMPDIR, and refused keys. -->

# Environment variables

LOSAT reads environment variables and NCBI configuration files (`.ncbirc`, `<program>.ini`) like NCBI BLAST+ 2.17.0 except where noted. Listed settings match NCBI BLAST+ or stop the run. Most runs only need `BLASTDB`.

## When LOSAT refuses a setting

Refused settings exit with status 1, naming the variable or file and entry:

- **Program start (before output):** toolkit variables, `NCBI_CONFIG_*`, configuration files (`-version` answers first; `-h`/`-help` answer unless configuration load hits a refused file like UTF-16).
- **Opening `-db` (before empty-query exit):** unreadable `[BLAST] BLASTDB` (also stops `-subject` reports looking up `taxdb.bti`: `sscinames`, `scomnames`, `sblastnames`, `sskingdoms`, `-outfmt 18`; the singular names (`ssciname`, ...) look nothing up for `-subject` records, which have no taxid, and do not read it).
- **Before output (after the empty-query exit and NCBI's error for `-outfmt 13` or `14` without a file `-out`):** `SEQ_ID_PREFER_ACCESSION_OVER_GI`, `SEQ_ID_AVOID_GI` on a database with parsed ids.
- **Before searching (after options/inputs):** other search variables; an empty query file ends the run first (`Query is Empty!`, exit status 0).
- **At a query batch:** query-splitting variables in `blastx` (each batch) and `tblastx`, and refused splitting values elsewhere (earlier batches or opening lines may already be written).

## Finding a database

| Variable or file | Values, default and effect |
| :--- | :--- |
| `BLASTDB` | Folders searched for `-db` names and the other files listed in [BLAST databases](databases.md#where-losat-looks-for-a-database), separated by `:` (`;` on Windows; default: unset); `losat blastdbcmd -show_blastdb_search_path` prints these folders. |
| `.ncbirc`, `<program>.ini` | Configuration files (e.g. `blastn.ini`; on Windows `ncbi.ini` in place of `.ncbirc`). Reads `[BLAST] BLASTDB` and `[BLAST] DATA_LOADERS` from the first matching file per name on the path, `<program>.ini` before `.ncbirc`. Unreadable files count as absent and stop searching later folders for that name. |
| `NCBI_CONFIG__BLAST__BLASTDB` | Environment override for `[BLAST] BLASTDB` before files (default: unset). |
| `[BLAST] DATA_LOADERS`, `NCBI_CONFIG__BLAST__DATA_LOADERS` | Active data loaders (default: unset; empty file value = unset). With none active (`none`, neither `blastdb` nor `genbank` case-insensitively anywhere, or empty `NCBI_CONFIG__BLAST__DATA_LOADERS`), bare Seq-id lines in `-query`/`-subject` read as FASTA text instead of failing. |
| `NCBI_CONFIG_PATH`, `NCBI`, `HOME`, `NCBI_DONT_USE_LOCAL_CONFIG` | Configuration search path: `NCBI_CONFIG_PATH` when set (empty element = default path; empty value = none), else current folder, home, `NCBI`, `/etc` (Windows folder on Windows), program folders. `NCBI_DONT_USE_LOCAL_CONFIG` omits current and home folders. |
| `NCBI_DONT_USE_NCBIRC`, `NCBI_CONFIG__NCBI__DONT_USE_NCBIRC` | Skip `.ncbirc` when set (default: unset). |

Home directory: `HOME` (empty = none), or without `HOME` the account's home directory; on Windows `APPDATA`, else `USERPROFILE`. Without `HOME` and without an account entry for the user, LOSAT stops, where NCBI BLAST+ looks the account up by the login name. Program directories: invoked executable's folder (via current directory or `PATH` if bare, e.g. a `blastn` symlink's folder), then `losat`'s folder if different (Windows: `losat`'s folder only).

## What a configuration file may hold

Any entry or `NCBI_CONFIG__<SECTION>__<NAME>` variable outside these stops the run:

- **Read:** `[BLAST] BLASTDB`, `[BLAST] DATA_LOADERS`, `[NCBI] DONT_USE_NCBIRC` (in `<program>.ini`, skips `.ncbirc`), `[WINDOW_MASKER] WINDOW_MASKER_PATH`.
- **Refused when active:** `[BLAST] MAX_SEQID_LENGTH` in `makeblastdb -parse_seqids` (a non-zero value that NCBI converts, or a non-UTF-8 value; [below](#variables-that-losat-refuses)).
- **No-ops:** `[BLAST] BLASTMAT`, `BLASTDB_NUCL_DATA_LOADER`, `BLASTDB_PROT_DATA_LOADER`, `IGDATA`, `BLAST_USAGE_REPORT` (any value), `[NCBI] DATA`.

Syntax matches NCBI BLAST+ 2.17.0: comments, sections, pre-section entries ignored, backslash continuations, outer quotes, backslash escapes; `BLASTDB` and `WINDOW_MASKER_PATH` keep raw bytes.

### Malformed files and their messages

- A file that NCBI BLAST+ reports as malformed gets NCBI BLAST+'s messages where NCBI BLAST+ writes them.
- **`.ncbirc`:** read once at configuration load (after `<program>.ini` and `-version`, before options including `-h`), matching `BLAST_USAGE_REPORT=false`. Malformed `.ncbirc` prints `Critical:` once and keeps entries above the error line.
- **`<program>.ini`:** malformed files exit with status 2 before options, printing the report twice (once in `segmasker`, `convert2blastmask` and `blastdbcheck`).
- **Either file:** LOSAT stops instead of writing NCBI BLAST+'s messages for a file in UTF-16 or a malformed line that is not UTF-8.
- **`-logfile FILE`:** receives configuration messages (`-logfile /dev/null` and `-logfile ""` discard them), except `blastn`, `blastp`, `blastx`, `tblastn`, `psiblast` and `deltablast` send failed `<program>.ini` replays to stderr. Run messages go to `-logfile` in `tblastx`, `rpsblast`, `rpstblastn` and `blastdbcmd`; `blastn`, `blastp`, `blastx`, `tblastn`, `psiblast` and `deltablast` send them to stderr.
- **`-conffile FILE`:** replaces `<program>.ini` (bare names use the configuration path; directory paths open directly); non-files exit with status 255 before `-h`.
- **`-dryrun`:** loads configuration, enforces refusals (e.g. `[DEBUG]`), and stops after options.
- **`rpsbproc`:** sends log messages to `-logfile` and info, progress and dry-run status to stderr; malformed `.ncbirc` is reported once at load as NCBI's `rpsbproc` reports it, naming a source file of its build (Linux x64, NCBI's package of 2025-05-13), and the run goes on; its `-dryrun` writes its start, then its status line.
- **Library calls:** every search and tool call checks `.ncbirc`, `<program>.ini` and `NCBI_*` at start, returning fatal startup errors; their messages go where the command line writes them.

## WindowMasker files of `blastn -window_masker_taxid`

`blastn -window_masker_taxid <taxid>` reads `<directory>/<taxid>/wmasker.obinary` (taxid `0` uses no WindowMasker and reads no file). First set wins (even empty); unset/empty means current folder:

1. `NCBI_CONFIG__WINDOW_MASKER__WINDOW_MASKER_PATH` (default: unset).
2. `WINDOW_MASKER_PATH` (default: unset).
3. `[WINDOW_MASKER] WINDOW_MASKER_PATH` in the first `.ncbirc` on the search path (read even when `<program>.ini` sets `[NCBI] DONT_USE_NCBIRC`; skipped by `NCBI_DONT_USE_NCBIRC` or `NCBI_CONFIG__NCBI__DONT_USE_NCBIRC`; `<program>.ini` ignored).

Any of `windowmasker`'s four counts formats (optimized binary, binary, optimized ascii, ascii) works. Missing/unreadable files stop at the first unmasked batch (exit status 3). `.ncbirc` re-reads per masked batch and split chunk, repeating malformed-file `[blastn]` warnings and keeping entries above the error line. Refused before output: ascii unit size 17–251; optimized ascii with an incomplete/non-numeric third (hash parameters) line; `.ncbirc` `[NCBI] .Inherits`; unreadable current folder.

## Variables that change a search or a report

`BATCH_SIZE`, `CHUNK_SIZE`, `OVERLAP_CHUNK_SIZE` and `PRE_FETCH_SEQS_LIMIT` take 32-bit signed integers (optional `+`/`-` and digits, no spaces); where a program reads one of them, a value that is not such a number (`abc`, `1.5`, ` 5`, `5 `, `2147483648`) exits with status 255 naming the value (writing NCBI's error archive in `-outfmt 11`).

| Variable | Values, default and effect |
| :--- | :--- |
| `BATCH_SIZE` | Query letters per batch (default: NCBI's built-in size; ignored by `psiblast`). Non-numeric/empty stops before output (`blastn` after starting `-outfmt 0`). |
| `CHUNK_SIZE`, `OVERLAP_CHUNK_SIZE` | Length of the pieces a long query is split into, and their overlap (default: unset; empty = unset). A non-number stops at the first query batch, after the start of the `-outfmt 0` report and the warnings about the batch's query records (`blastn` reads `CHUNK_SIZE` before the first batch). `rpsblast` and `rpstblastn` never split a query and ignore `OVERLAP_CHUNK_SIZE` (they still read `CHUNK_SIZE`), as does `blastx` with several queries in a batch. In `blastx` and `tblastx` (not `rpstblastn`) a chunk size that is not a multiple of 3 is NCBI's error `Split query chunk size must be divisible by 3` (exit status 3). Refused: a negative chunk size above a negative overlap; an overlap so close to the chunk size that NCBI splits a chunk again (except in `blastn`, [Differences](differences.md#query-chunks-that-ncbi-would-split-again)); in `blastx`, an overlap that is not a multiple of 3 (after the earlier batches' results, where the batch has subjects to search whose sequences can be read; otherwise the batch is reported, or fails, as in NCBI BLAST+). Where NCBI BLAST+ stops at such a chunk (one it would split again in `blastp`, `blastx`, `psiblast` and `tblastn`, or one left without a query, also by a negative pair whose wrapped range covers or passes the batch's end, and in `blastx` by every negative pair), `blastn`, `blastp`, `blastx`, `psiblast` and `tblastn` write the earlier batches' results (with the first batch's prologs) and stop with NCBI's error, before the database and `-searchsp`/average subject length errors NCBI would meet later (also when the database is left without a subject: a seqid list that keeps none, an alias over volumes without sequences); a batch whose queries are all unsearchable (all `N` or all `X`) is not split. A negative pair whose pieces leave gaps stops the same way, at the first piece with searchable query letters (in `blastn` after that piece's setup, where the database's errors come first); with no subject to search, or no such piece, the batch is reported as in NCBI BLAST+. |
| `ARCHIVE_FORMAT` | `-outfmt 11` encoding: unset/empty (default) = text ASN.1; `bin*` (any case) = binary ASN.1; `xml` (any case) = XML; other values write no archive. |
| `ADAPTIVE_CBS` | Any value (including empty; default: unset) with composition-based statistics in `blastp`, `psiblast`, `rpsblast`, `blastx`, `tblastn`: preliminary hitlist grows to 1,500 (or `2 * hitlist + 50` from 1,000) and, for `-max_target_seqs` < 1,000, filters by E-value before final alignments except in `psiblast`. Reported hits can grow or shrink. |
| `CTOOLKIT_COMPATIBLE` | Any value (default: unset): `-outfmt 0` prints `(bits)` instead of `(Bits)`. |
| `OLD_FSC` | Any value (including empty; default: unset): `blastp`, `blastx`, `tblastn`, `psiblast` (every round) and `rpsblast` compute E-values and cutoffs without the finite-size correction, as NCBI BLAST+ does for any `-searchsp`; no effect in `blastn`, `tblastx` or ungapped `blastx`. |
| `PRE_FETCH_SEQS_LIMIT` | In searches and in `blast_formatter` (`-db` or `-subject`), max alignments of a query batch (in `blast_formatter`, of an archive object) prefetched (`0` = never; default: unset, no limit). A non-numeric or empty value stops after batch 1 search before formatting (after `-outfmt 0` headers; in `deltablast -show_domain_hits` with `-num_iterations` other than 1, after batch 1's domain reports, in `-outfmt` `13`–`16` without the last query's, or those of queries right before it with the same whole ID, which share its report). It does not stop when `-outfmt 11` is the sole format, except in `psiblast` and in `deltablast` with `-num_iterations` other than 1. `blast_formatter` checks after archive results (non-numeric: exit 255; `2147483647` refused for `-outfmt` `0`–`5`, `8`, `9`, `12`, `13`–`16`; [blast_formatter](programs/blast_formatter.md#what-losat-refuses)). |

## makeblastdb

| `makeblastdb` variable | Values, default and effect |
| :--- | :--- |
| `TZ`, `TZDIR` | Time zone for database dates and logs. Unix/WASI ([below](#webassembly)) use `/etc/localtime` when `TZ` is unset. Windows ignores `TZDIR`, parsing `TZ` as `tzn[+\|-]hh[:mm[:ss]][dzn]` (hours west of UTC; `dzn` = US daylight rules) or using Windows settings. |
| `BLASTDB_LMDB_MAP_SIZE` | Version 5 LMDB map size (default: NCBI's built-in map size). |
| `MAX_LMDB_TXN_ENTRY`, `LMDB_MIN_SPLIT_SIZE`, `LMDB_SPLIT_CHUNK_SIZE` | Version 5 LMDB write-splitting thresholds (default: NCBI's built-in values). |
| `NCBI_MAKEBLASTDB_SKIP_UNVERIFIED_BIOSEQS` | Non-empty (default: unset) with `-input_type asn1_txt` or `asn1_bin`: skips `Bioseq` records marked `Unverified`, or inside an `Unverified` `nuc-prot` set. |
| `NCBI_MAKEBLASTDB_DONT_SCAN_BIOSEQ_FOR_CFASTAREADER_USER_OBJECTS` | Non-empty (default: unset) with `-input_type asn1_txt` or `asn1_bin`: ignores `CFastaReader` `DefLine` user objects in favor of `Bioseq` descriptors (refused with `-input_type fasta`). |

## Temporary files

- **`TMPDIR`** (`TEMP`/`TMP` on Windows; default: system temp folder): where a search program inflates a `.gz`, `.bz2` or `.zst` `-query`/`-subject` when the input's own folder refuses the file or has no room ([Differences](differences.md#compressed--query--subject-and--in)). WASI has no temporary folder: it inflates beside the input or stops with an error.
- **Two-pass queries (`blastx`, `rpstblastn` with `-outfmt 5`, `13`, `14`, `15`, `16`):** read queries twice (checking titles, and `-parse_deflines` query scopes). Non-regular inputs (`-query -` or `-query /dev/stdin` on a pipe, FIFOs, `<(...)`, `/dev/null`; regular files including `-query - < file` read in place) copy to `TMPDIR` (`TEMP`/`TMP`), or the working directory on WASI; failure stops before searching with `unsupported BLASTX query input for -outfmt N: use a regular file` (`RPSTBLASTN` for `rpstblastn`).

## Variables that LOSAT refuses

| Variable | Scope | Effect in NCBI BLAST+ (refused by LOSAT) |
| :--- | :--- | :--- |
| `BL2SEQ_LEGACY` | `-subject` searches | Legacy per-subject bl2seq report. |
| `SEQ_ID_PREFER_ACCESSION_OVER_GI`, `SEQ_ID_AVOID_GI` | Searches on `-parse_seqids` `-db` | Changes displayed sequence ID. |
| `NCBI_MAKEBLASTDB_DONT_SCAN_BIOSEQ_FOR_CFASTAREADER_USER_OBJECTS` (non-empty) | `makeblastdb -input_type fasta` | Alters the titles of some FASTA definition lines (with a tab, a Ctrl-A, or white space at their ends). |
| `NCBI_CONFIG__BLAST__MAX_SEQID_LENGTH`, `[BLAST] MAX_SEQID_LENGTH` (non-zero convertible) | `makeblastdb -parse_seqids` | Caps parsed Seq-id length. |
| `OBJECTS_PACK_TEXTID`, `OBJECTS_PACK_GENERAL` (any value) | Every program (stops at startup) | Alters Seq-id and `-mask_data` matching. |
| `OBJECTS_SEQ_DESCR_ALLOW_EMPTY` (any value, archive input) | `rpsbproc` | Alters object-stream reading. |
| `NCBI_CONFIG_*` other than `NCBI_CONFIG_PATH` and the entries above | Every program (stops at startup) | Unsupported NCBI configuration entries. |

**Matrix files:** non-built-in `-matrix` names (ungapped `tblastx`, and `blastx`/`blastp`/`tblastn` `-ungapped -comp_based_stats 0`) are checked in upper case under `NCBI_DATA_PATH`, `[NCBI] Data`, `BLASTMAT`, `BLASTMAT/nt` and `./data`. A found file is read as NCBI reads it: a well-formed matrix is refused (exit status 1) for a query batch with a query that can be scored (after earlier batch reports), and in `blastp`, `blastx` and `tblastn` at word sizes `5`–`7` (default `5` in `-task blastp-fast`, `blastx-fast`, `tblastn-fast`) for every query batch, also one in which no query can be scored (NCBI BLAST+ 2.17.0 crashes in both cases). Otherwise, a batch in which no query can be scored gives NCBI's result: no hits and NCBI's warning (not written with `-outfmt` `8`, `9`, `11` and `12`), exit status 0; `-outfmt` `5` and `13`–`16`: `unsupported score matrix`, exit status 3. A file that is not a well-formed matrix gives NCBI's `Unknown error code 2` (exit status 3); missing/unreadable files fail with `Unknown error code -1` (exit status 3).

## Variables that LOSAT does not read

- `BLAST_USAGE_REPORT`, `NCBI_CONFIG__BLAST__BLAST_USAGE_REPORT`, `[BLAST] BLAST_USAGE_REPORT` (any value; no telemetry or pre-startup `.ncbirc` read).
- `DIAG_*`, `ABORT_ON_THROW`, `DEBUG_STACK_TRACE_LEVEL`, `EXCEPTION_STACK_TRACE_LEVEL`, `NCBI_ABORT_ON_COBJECT_THROW`, `NCBI_ABORT_ON_NULL`, `LOG_TRUNCATE`, `LOG_NOCREATE`, `LOG_PERFLOGGING`, `THREAD_STACK_SIZE` (unsupported registry entries such as `[DEBUG] DIAG_POST_LEVEL` or `NCBI_CONFIG__DEBUG__DIAG_POST_LEVEL` remain refused).
- `GETURL_DEBUG` (`-html` `REGISTRY: <path>`), `OBJMGR_*` (default cache sizes assumed), `IGDATA` (`igblastn`/`igblastp`), `BLAST_MT_QUERY_BATCH_SIZE` (`-mt_mode 1`, or NCBI's choice at `-num_threads` 2 or more; LOSAT writes `-num_threads 1` output), `SERIAL_VERIFY_DATA_READ`, `SERIAL_VERIFY_DATA_GET`, `SERIAL_VERIFY_DATA_WRITE` (default checks always run).

## WebAssembly

- **WASI (`losat.wasm`):** enters `PWD` at startup (default `/`), so relative names are read from it and `makeblastdb`'s `New DB name:` is the absolute path in it; reads `TZ`, `TZDIR`, `/etc/localtime` and `/usr/share/zoneinfo` from the host (default UTC; [Platforms and WebAssembly](platforms.md)).
- **LOSAT Web:** the engine's environment has only the `-window_masker_taxid` folder; the other variables of this page do not apply. A `.ncbirc`, `<program>.ini` or `-conffile` file given to the page is read as a file of the working folder. `-logfile` is read as on Linux, but against the run's files: a name that climbs with `..` out of a file or out of a missing name in the system's folders (`-logfile /etc/passwd/../../tmp/x`) gives a file among the run's files, where the command line refuses the path and writes the messages to stderr. `-export_search_strategy` gives its file among the run's files under the command line's name (`s.asn` for `./s.asn`) with the command line's bytes; a name in a folder that the run's files lack (`out/s.asn`) or naming one of their folders is NCBI's error, as on the command line. It refuses stdout (`-`, `/dev/stdout`, `/dev/fd/1`), stderr, the system's devices and files, the file of `-query`, `-subject`, `-in_pssm`, `-in_msa` or `-window_masker_db`, a file that the search reads or checks, even when missing (the files of the `-db` or `-filtering_db` database, the list of `-gilist`, `-negative_gilist`, `-ipglist`, `-negative_ipglist`, `-seqidlist`, `-negative_seqidlist`, `-taxidlist` or `-negative_taxidlist`), and any other file of the run (such as `.ncbirc` or the `-conffile` file); `/dev/null` gives no file. A name also given to `-logfile`, `-out_pssm` or `-out_ascii_pssm` is the one file the command line makes (`-logfile L -export_search_strategy L` gives the strategy file `L`).

## Development variables (unsupported)

Every `LOSAT_*` variable (`LOSAT_X_*`, `LOSAT_TIMING`, `LOSAT_X_STATS`, `LOSAT_X_REACH`, `LOSAT_DEBUG_*`, `LOSAT_TRACE_*`), `BLEMIR_DEBUG`, `BLEMIR_DEBUG_WINDOW`, and Cargo features `diagnostics`, `xstats`, `blastx-worker-probe`, `tblastx-wasm-scalar` are unsupported development knobs outside release testing (leave unset in production). They may change or disappear without notice. A performance switch (`LOSAT_X_<NAME>`, choosing between ways of computing the same output) is on unless it is `0`; most other development variables, `LOSAT_X_STATS` and `LOSAT_TIMING` among them, are on when set to any value, even `0`. Debug and trace variables write to stderr, and some turn off a faster path (any `LOSAT_DEBUG_*` turns off `tblastx`'s pipelined batches); diagnostic variables without `diagnostics` warn on stderr and are ignored ([docs/agents/diagnostics.md](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/agents/diagnostics.md)).
