# LOSAT Web ABI v1 (`losat_web_*`)

Status: **version 1, frozen** (plan TD-1), apart from fail-fast defect fixes, the
program `tblastn`, which the Owner had added on 2026-11-04 for gbdraw's serial module
(§7), the reading of the FASTA inputs, which follows the CLI since 2026-11-05 (plan
DW-48, §7), and the options `-searchsp` and `-dbsize` of `blastn`, `tblastx` and `blastp`,
which gbdraw asked for on 2026-11-10 (§7). On 2026-12-31 the Owner had the parts removed that gbdraw
does not call: the FASTA handles, `losat_web_has_direct_api` and the program `blastx` (§6). The exports are in `LOSAT/src/web_api.rs`, which `LOSAT/src/lib.rs` builds for
`wasm32` only, and not for the WASI command line (`--bin losat`), which LOSAT builds with the
Cargo feature `no-web-abi-v1` (`LOSAT/build.rs` sets the cfg `losat_web_abi_v1` for every other
wasm32 build; line RG item K4i-3d, 2026-11-25: the command exports no `losat_web_*` function and
links no clap). A library build without that feature has ABI v1 as before: LOSAT's reactors, the Web's
modules (web/adapter) and gbdraw's serial module, LOSAT's serial reactor. The library crate is an rlib,
so `cargo build --lib` makes no module: `python3 LOSAT/tests/build_wasi_artifacts.py --kind serial-reactor
--target-dir <dir> --output-dir <modules>` writes `losat-serial-reactor.wasm` (`threaded-reactor` for the
threaded one). The program modules are `LOSAT/src/web_api/v1_blastn.rs`,
`v1_blastp.rs`, `v1_tblastx.rs` and `v1_input.rs`; TBLASTN has its own
`LOSAT/src/algorithm/tblastn/web.rs`.
gbdraw calls this ABI. The adapter
(`web/adapter/`) links it in unchanged next to ABI v2 ([`abi_v2.md`](abi_v2.md)), and
the two ABIs share no state. The v1 exports are in both the serial and the threaded
module.

This file describes what the code does. It does not add a rule.

## 1. Purpose

A host gives two FASTA inputs, a program name, an output format and extra options to
the module. The module runs one search and keeps the report text, or an error message.
The host then reads the text or the message from linear memory.

- One search compares one query input with one subject input. There is no database
  search.
- The result is the report text of the search. It is not JSON.
- The module keeps one result buffer and one error buffer for the whole instance
  (`LAST_RESULT` and `LAST_ERROR` in `LOSAT/src/web_api.rs`).

## 2. Exports

Every export is `extern "C"`. Wasm sees `usize` and pointers as `i32` (wasm32).

| Export | Parameters | Returns |
|---|---|---|
| `losat_web_alloc` | `len: i32` | pointer `i32` to `len` bytes of uninitialised memory (§4). It has no failure value; a failed allocation is a trap (§9) |
| `losat_web_dealloc` | `ptr: i32`, `len: i32` | nothing. A null `ptr` does nothing (§4) |
| `losat_web_run_pair` | `program`, `query`, `subject`, `outfmt`, `extra_args`, each a `ptr, len` pair (10 × `i32`) | `0` on success, with the report in the result buffer; `-1` on failure, with the message in the error buffer |
| `losat_web_result_ptr` | — | pointer `i32` to the result buffer (§3) |
| `losat_web_result_len` | — | length `i32` of the result buffer in bytes |
| `losat_web_error_ptr` | — | pointer `i32` to the error buffer (§3) |
| `losat_web_error_len` | — | length `i32` of the error buffer in bytes |
| `losat_web_clear` | — | nothing. Empties the result and the error buffer (§3) |

All of them are in `LOSAT/src/web_api.rs`.

There is no version export. The version is not a value that a host can read.

The only status values are those of `losat_web_run_pair`: `0` and `-1`. `-1` carries no reason: the
reason is the error buffer (§3). A host reads the status before it reads either buffer.

## 3. Result and error buffers

`set_result` and `set_error` (`LOSAT/src/web_api.rs`) are the only writers.

| Event | Result buffer | Error buffer |
|---|---|---|
| `run_pair` returns `0` | replaced by the report | emptied |
| `run_pair` returns `-1` | emptied | replaced by the message |
| `losat_web_clear` | emptied | emptied |
| `alloc`, `dealloc`, the `*_ptr` / `*_len` exports | unchanged | unchanged |

So a failed run also empties the last result. A host that needs a result later copies it out first.

- After `run_pair` returns `0`, `losat_web_result_ptr()` and
  `losat_web_result_len()` describe the report. After `-1`, `losat_web_error_ptr()` and
  `losat_web_error_len()` describe the message, and the result length is `0`.
- The report is the bytes the program's report layer wrote: text in the format given
  by `outfmt` (§7). The module adds no header and no terminator. An empty report has
  length `0`.
- The error message is UTF-8 text. Engine errors are the error and its causes joined by
  `: ` (`engine_error`, `LOSAT/src/web_api.rs`). Its words are the engine's, as on
  the CLI: since v0.2.0 LOSAT's words (`PD-LOSAT-CLI-NONSEARCH-DIFFERENCES` exception 12,
  `LOSAT/src/wording.rs`), and an unknown option ends `use -help to list the options`.
  The texts of an argument error are frozen with the ABI: since line RG item K4i-2b the command
  line and ABI v2 read the arguments with NCBI's argument reader and write NCBI's usage and posts
  ([`abi_v2.md`](abi_v2.md)), but ABI v1 keeps the texts it had, which the argument reader of its
  TBLASTN (a copy of the one the command line had before, `LOSAT/src/web_v1_argv.rs`;
  since line RG item K4i-3c, 2026-11-24, with its own frozen copy of TBLASTN's clap command, as its
  derive built it, while the command line reads its options without clap)
  and the parsers of its other three programs write (`PD-LOSAT-CLI-NONSEARCH-DIFFERENCES`
  exception 1).
- A pointer is valid until the next call into the module that writes the same buffer
  (the table above). A host's view of the memory (`memory.buffer` in JavaScript) is
  replaced when the memory grows, and any call that allocates (`losat_web_alloc`
  included) can grow it. So the host takes a new view after such a call before it reads,
  or copies the bytes out first.
- For an empty buffer the pointer is still a valid non-null address (a Rust `Vec`
  that holds no bytes); it must not be read.
- `losat_web_clear` empties the two buffers. It sets their length to `0`. It does not
  free their capacity.
- Diagnostics (warnings that the CLI writes to standard error) go to the module's
  standard error, which is WASI file descriptor 2. They are not in either buffer.

## 4. Memory ownership

- `losat_web_alloc(len)` makes a `Vec<u8>` of capacity `len`, forgets it, and returns
  its pointer. The caller owns the block. The block has
  alignment 1 and its bytes are not initialised.
- `losat_web_dealloc(ptr, len)` rebuilds the `Vec` with capacity `len` and drops it.
  `len` must be the value given to `losat_web_alloc`
  for that pointer. A pointer from anywhere else, or a second `dealloc` of the same
  pointer, is undefined behaviour. A null pointer does nothing.
- `losat_web_alloc(0)` returns a non-null dangling pointer; `losat_web_dealloc` of it
  with `0` frees nothing.
- If the allocation fails, Rust aborts, and the export ends in a trap (§9).
- The module never keeps a host pointer after a call returns: `run_pair` copies what it needs.
- The module owns the memory of the result and the error. The host never frees it.
  The host frees only what it allocated with `losat_web_alloc`, normally after the
  call that used it returns.
- Pointers and lengths are unsigned 32-bit values. A JavaScript host converts a pointer
  that it receives as a signed `i32` with `ptr >>> 0` (as for ABI v2, `abi_v2.md` §6).

## 5. Input reading (`read_str`)

All `ptr, len` inputs go through one helper (`read_str`, `LOSAT/src/web_api.rs`). `name` is
the label in the error message.

| Case | `read_str` |
|---|---|
| `ptr` null, `len` 0 | `""` |
| `ptr` null, `len` > 0 | error `<name> pointer is null` |
| `ptr` not null, `len` 0 | `""` |
| bytes are not UTF-8 | error `<name> is not valid UTF-8: <detail>` |
| otherwise | the text |

- There is no upper limit on `len` and no check that `ptr + len` lies inside the
  memory. The host must pass a block it allocated with `losat_web_alloc` and written.
  A range outside the memory ends in a trap (§9).
- `run_pair` needs UTF-8 FASTA.
- Names in messages: `program`, `query FASTA`, `subject FASTA`, `outfmt`, `extra args`.
- `run_pair` reads its inputs in the order of the parameters and stops at the first error.

## 6. What was removed on 2026-12-31

ABI v1 was frozen as a whole (plan TD-1). The Owner's answer Q5=A of 2026-12-31 takes out the parts
that gbdraw, the only host of ABI v1, does not call; everything else stays as it was
([`OWNER_DECISIONS.d/2627.md`](../decisions/OWNER_DECISIONS.d/2627.md)). A module built from an
older source (LOSAT v0.2.0 among them) still has them.

| Removed | What it did | Now |
|---|---|---|
| `losat_web_store_fasta`, `losat_web_release_fasta`, `losat_web_clear_fasta_store` | kept FASTA inputs in the module under handles | not exported; the host gives the text to `losat_web_run_pair` |
| `losat_web_run_pair_handles` | `losat_web_run_pair` over two handles, for `blastp`, `blastx` and `tblastn` | not exported |
| `losat_web_has_direct_api` | returned `1` | not exported; a host asks the module's export list for `losat_web_run_pair` |
| the program `blastx` | BLASTX, outfmt 0, 6 and 7 | `losat_web_run_pair` fails with `unsupported LOSAT program: blastx`; ABI v2 runs BLASTX ([`abi_v2.md`](abi_v2.md)) |

## 7. Request: program, `outfmt`, extra arguments

`run_pair` (`LOSAT/src/web_api.rs`) builds the request.

- `program` is one of `blastp`, `blastn`, `tblastx`, `tblastn`, in lower case.
  Anything else fails with `unsupported LOSAT program: <name>`.
- `extra_args` is a list of words separated by NUL (`\0`). Empty words are dropped
  (`parse_extra_args`). A value is the next word
  (`-evalue` `1e-5`) or joined with `=` (`-evalue=1e-5`).
- `outfmt` is a string. If it is empty or white space only, it is `6`
  (`web_outfmt_or_default`). The module then appends `-outfmt` and this value
  after the extra words.
- The report is for one output format only.

| Program | Module | `outfmt` accepted | Extra words accepted |
|---|---|---|---|
| `blastn` | `LOSAT/src/web_api/v1_blastn.rs`; arguments `parse_blastn_args` (`LOSAT/src/web_api.rs`) | `6`, `7`. `0` fails with `unsupported BLASTN output format: 0`; a value with more than one word fails with `unsupported BLASTN custom outfmt specification` | `-task` (`megablast` or `blastn`), `-outfmt`, `-word_size`, `-num_threads`, `-evalue`, `-searchsp`, `-dbsize` |
| `blastp` | `LOSAT/src/web_api/v1_blastp.rs`; arguments `parse_blastp_args` (`LOSAT/src/web_api.rs`) | `0`, `6` and `7`, the number written so (`06` fails with `Unsupported output format: 06. Supported: 0, 6, 7`), with field lists of `V1_TABULAR_FIELDS` and `std` for `6` and `7`; `0` with words fails with `blastp outfmt 0 does not accept custom field lists` (`check_web_v1_request` in `v1_blastp.rs`, and its reader `v1_output_format`) | `-task`, `-outfmt`, `-evalue`, `-threshold`, `-word_size`, `-num_threads`, `-max_target_seqs`, `-max_hsps`, `-window_size`, `-matrix`, `-gapopen`, `-gapextend`, `-comp_based_stats`, `-seg`, `-ungapped`, `-use_sw_tback`, `-searchsp`, `-dbsize` |
| `tblastx` | `LOSAT/src/web_api/v1_tblastx.rs`; arguments `parse_tblastx_args` (`LOSAT/src/web_api.rs`) | `6` only (`tblastx_v1_outfmt` in `LOSAT/src/blastinput/value_parsers.rs`) | `-query_gencode`, `-db_gencode`, `-num_threads`, `-outfmt`, `-evalue`, `-searchsp`, `-dbsize` |
| `tblastn` | `LOSAT/src/algorithm/tblastn/web.rs` | the formats `losat tblastn` writes to standard output, read by the `-outfmt` parser the CLI had before line RG item K4i-2b, with its errors (`13` and `14` fail as without `-out`) | the TBLASTN options of the CLI (read as the CLI read them before line RG item K4i-2b), except `-db`, `-query`, `-subject`, `-out`, `-h`, `-help`, `-help-full`, `-xmlhelp`, `--help`, `-version`, `--version` (`parse_args`) |

- For `blastn`, `blastp` and `tblastx` any other word fails with
  `unsupported <program> argument for web API: <word>`. A flag
  at the end of the list without a value fails with `<flag> requires a value`. A value
  that does not parse fails with `<flag> parse error: <detail>`. An `-outfmt` word in
  the extra words is replaced by the `outfmt` parameter, because the parameter is
  appended last.
- `-searchsp` and `-dbsize` (`blastn`, `tblastx`, `blastp`; `tblastn` reads them with the CLI's
  parser): the effective length of the search space and the effective length of the
  database, as NCBI's options of the same names (a gbdraw comparison gives its genomes' scale to the
  E-values). The value is read by the CLI's own parsers (`nonnegative_ncbi_int8` for `-searchsp`,
  `ncbi_int8` for `-dbsize`: a sign, `0x` hexadecimal, 64 bits; `-searchsp` of at least 0) and goes to the
  same field of the args structure as on the CLI, so the report is the CLI's (and NCBI BLAST+
  2.17.0's) for the same words. Both spellings of ABI v1 work (`-searchsp 1000` and `-searchsp=1000`).
  An invalid value fails with `<flag> parse error: <the parser's detail>`, a flag at the end
  of the list with `<flag> requires a value`. The shared vector
  `LOSAT/tests/fixtures/web_v1_search_space/` (12 cases) holds the CLI's bytes:
  `LOSAT/tests/web_v1_search_space.rs` checks the CLI against it and the `web_api` test checks
  `losat_web_run_pair`.
- `blastn`: `-task` other than `megablast` or `blastn` fails with
  `unsupported blastn task for web API: <task>`. The default task is
  `megablast`. `-word_size 28` is read as no word size, so `-task blastn -word_size 28`
  has the blastn default of 11 (`v1_blastn_word_size`). A `-word_size` below 4
  fails with NCBI's error of the options (`Word-size must be greater than zero` for 0,
  `Word-size must be 4 or greater for nucleotide comparison` for 1 to 3,
  `check_scoring_options`; before 2026-11-08 it ran, with other hits). The `E`-value default
  is 10. The strands are both.
- `tblastx`: a `-query_gencode` or `-db_gencode` without a genetic code of that number fails with
  `<flag> parse error: unsupported genetic code <number>`, as `tblastn` refuses its `-db_gencode`
  (before 2027-01-01 the search trapped, §9). The last one given counts.
- `blastp`: the default task is `blastp` and `-comp_based_stats` is `2`.
- The other options of `blastn`, `blastp` and `tblastx` take the program's defaults on
  the command line (`StrategyArgs::defaults`). These three programs take only
  the words of the table above: no ranges (`-query_loc`, `-subject_loc`) and no database (`-db`).
- `tblastn` runs `losat tblastn -query query -subject subject <extra words> -outfmt
  <outfmt>` over the call's bytes, read as the files with the same bytes (`TblastnArgs::run_in_memory`,
  `LOSAT/src/algorithm/tblastn/tblastn_app.rs`). NCBI's registry is not read (no
  `.ncbirc`, `tblastn.ini` or `NCBI_CONFIG__*` variables: the CLI's run without them);
  the other environment variables that the CLI reads (`BATCH_SIZE`, `OLD_FSC`,
  `BLASTDB` for `taxdb.bti`, LOSAT's switches) are read from the module's environment
  as the CLI reads them; LOSAT Web, which calls ABI v2, gives the module an empty
  environment (`web/packages/losat/src/infra/reactor/wasi.ts`), and a host of v1 gives its own. A run that succeeds returns what the CLI writes to standard
  output. A run that fails returns only the error: for an argument error, v1's frozen text
  (`LOSAT/src/web_v1_argv.rs` `render`, the text that the CLI wrote before line RG item K4i-2b;
  see the frozen texts above), and NCBI's messages as the CLI writes them to standard error
  (`BLAST query/options error: ...`, `BLAST engine error: ...`); for LOSAT's own errors
  the CLI writes `Error: <message>` with a `Caused by:` list, and the module returns the
  message and its causes joined by `: ` (`engine_error`), as for the other programs.
  What the CLI writes to standard output before it fails (the reports of the query
  batches before a failing one, an outfmt 11 error archive) is not returned. The
  diagnostics go to standard error.
  Every CLI option of TBLASTN but those in the table works as on the CLI, ranges and
  masking included. An `-outfmt` word among the extra words fails with the parser's
  `the argument '-outfmt <OUTFMT>' cannot be used multiple times`.
  `-db` fails with `-db (a database search) is not supported in the browser yet`; the
  file, help and version words with `file/help arguments are unsupported for the
  TBLASTN web API`. The shared vector `LOSAT/tests/fixtures/web_v1_tblastn/` (10
  cases: outfmt 0, 6, 7 and 11, blank and comment-only inputs, and errors)
  holds the CLI's bytes, apart from the line end that the CLI writes after LOSAT's own
  parser messages since v0.2.0 (`unknown.err`): `LOSAT/tests/web_v1_tblastn.rs` checks the
  CLI against it, and the `web_api` tests check that `run_pair` returns the vector's bytes.
- `-num_threads` defaults to `1`. The serial module rejects a value above 1
  (`abi_v2.md` §2); `validate_threads` is in `LOSAT/src/utils/threading.rs:104`.
- BLASTN, BLASTP and TBLASTX read their inputs with NCBI's reader
  (`LOSAT/src/web_api/v1_input.rs`, `blastinput::fasta_reader`), the subjects first, as the
  CLI and ABI v2 read them. TBLASTN reads its own with the CLI's readers too. The
  reader's errors are the CLI's (`BLAST query error: ...`), and its warnings go to standard
  error (§3). The search takes what the reader keeps: hyphens and invalid residues are
  removed with a warning, a `;` ends its line, and a record without residues gets the
  CLI's warning or error. A query of white space only has no record and gives an empty
  report; a query of comment lines only fails with `BLAST engine error: Empty
  CBlastQueryVector`. The coordinates of a report are those of the letters read, so a host
  that keeps its own copy of the letters checks them first.

## 8. Order of one call

1. `losat_web_alloc` for every input, write the bytes.
2. `losat_web_run_pair`.
3. `losat_web_dealloc` for every input block.
4. Read the status. On `0`, copy `losat_web_result_len()` bytes from
   `losat_web_result_ptr()`. On `-1`, copy the message from `losat_web_error_ptr()` and
   `losat_web_error_len()`.
5. `losat_web_clear()` when the host no longer needs the buffers.

## 9. After a trap

The release profile sets `panic = "abort"` (`LOSAT/Cargo.toml:154-158`). The adapter has
a copy of it (`web/adapter/Cargo.toml:27-32`, checked by
`web/adapter/tools/check_build_identity.py`), and the adapter builds the shipped
modules. So a Rust panic inside any export does not unwind and does not return an error
code. It ends as a Wasm trap, and the host sees an exception (in JavaScript, a
`WebAssembly.RuntimeError`). The same holds for an allocation failure and for a read
outside the memory (§5).

After a trap:

- Do not call the instance again, not even `losat_web_clear` or `losat_web_dealloc`.
  Its linear memory is in an unknown state.
- The result buffer and the error buffer are lost: the call that trapped has no status and no
  error message to read.
- The host discards the instance and instantiates the module again (including
  `_initialize` for the reactor, `abi_v2.md` §2). It runs the request again only if it wants to.
- In the threaded module (`wasm32-wasip1-threads`) the main instance and the worker
  instances share one memory that the host created (`abi_v2.md` §3). The host
  discards the instance, the shared memory and the workers together, and creates new
  ones. The old shared memory is not reused: its contents are in an unknown state.

A failure that the code reports (a status of `-1`) is not a trap. The instance stays
usable after it.
