#!/usr/bin/env python3
"""Frozen `blastp -db`, `blastn -db`, `tblastn -db`, `blastx -db`, `tblastx -db` and `psiblast -db` fixtures: LOSAT against the bytes NCBI BLAST+ 2.17.0 wrote (comparison only).

LOSAT/tests/db_search_manifest/<program>.tsv (one file per program, and <program>.<family>.tsv for a row family
with its own file, `family_files`; read by `read_manifest`, which returns the rows in the order of `PROGRAMS`, each
program's file before its family files, then the order of each file; README.md there) lists the rows (columns: row_id, program, kind, db, query, extra_args,
outfmt, rc, stdout_sha256, stdout_bytes, stderr_sha256, covers, and for the rows of outfmt 13 and 14 two more:
files, side_sha256; xinclude_fixtures.py says what they mean: the run gets `-out <tmp>/<row_id>.out`, the frozen
master is <row_id>.out, the side files <row_id>.out_<n>.json|xml; a row without them has 12 cells; a psiblast row
whose files column is `pssm` gets `-out_ascii_pssm <tmp>/<row_id>.pssm`, and the files it writes are frozen as
<row_id>.pssm and <row_id>.pssm.<n>, listed in side_sha256, none when the cell is empty; `{pssm_dir}` in its
extra_args is that <tmp>, where any other file the run writes is reported; `pssm-asn` gets `-out_pssm
<tmp>/<row_id>.asn` instead and `pssm-both` both, and in these two kinds only a file of 64 KB or less is frozen,
a larger one being compared by its SHA-256 in side_sha256). Every row runs from LOSAT/ as
`PROGRAM -db DB -query QUERY EXTRA_ARGS -outfmt OUTFMT`, PROGRAM being the row's `program` cell
(a psiblast or tblastn query cell `pssm-gz:PATH` or `pssm:PATH` is a PSSM query: `-in_pssm FILE` in place of
`-query QUERY`, the gzipped file PATH inflated into a temporary directory, or PATH as it is; a psiblast query
cell `msa:PATH` is an alignment query, `-in_msa PATH`;
xinclude_fixtures.py `query_argv`; a query cell `stdin:pipe:PATH`, `stdin:file:PATH` or `stdin:empty` (for psiblast also `stdin-msa:...`, `-in_msa -`) is
`-query -` with the file PATH's bytes through a pipe, the file PATH itself, or an empty pipe as the run's
standard input, `query_stdin`)
(`blastp`, `blastn`, `tblastn`, `blastx`, `tblastx` or `psiblast`; NCBI's own binary of that name, or `LOSAT PROGRAM`) (an empty `db` cell is the literal empty
argument `-db ""`, names separated by spaces are one `-db` argument, and a cell `subject:PATH` runs `-subject PATH`
in place of `-db DB`, in any program: a search of a subject set, such as psiblast's refusal of a subject set whose
sequences all have no letters, which only a subject set reaches; `extra_args` is split like a shell line, its
tokens `NAME=VALUE` of `ENV_NAMES` are not arguments but environment variables of both programs (`BLASTDB=DIR`: the
directory of a `taxdb.bti`, relative to LOSAT/; an RPS row's search path is its inflated
database's directory, then DIR, `rps_env`; `NCBI=DIR`, relative to LOSAT/, the directory of NCBI's `$NCBI/.ncbirc`
and of the formatter's `$NCBI/<name>`; `FMTCFG=NAME`, the name of the formatter's configuration file in the run
directory; `NCBI_DONT_USE_NCBIRC`) and its token `cwd=DIR` (lower case: neither an argument nor a
variable) is the run directory, below; `outfmt` is one argument, so a custom
`7 qseqid sseqid ...` spec stays whole). The databases are under LOSAT/tests/seqdb/db and
LOSAT/tests/db_search (README.md there says how they were built).

A row with the token `cwd=DIR` (DIR relative to LOSAT/: a directory of the row's `.ncbirc` and of the other files
that NCBI reads from its current directory, such as the file that `FMTCFG` names; NCBI reference (598d8ae6):
c++/src/objtools/align_format/align_format_util.cpp:3383-3415, `CAlignFormatUtil::InitConfig`) runs in LOSAT/DIR in
place of LOSAT/, NCBI's runs of `freeze` and LOSAT's of `check` alike (`row_cwd`). Its cells keep every path relative
to LOSAT/, and the programs get them relative to DIR (`rebased`, `os.path.relpath`): each name of the `db` cell, the
PATH of `subject:PATH`, the query, and the values of `BLASTDB=` and `NCBI=`. So the text of the argv is the same on
every machine: NCBI writes the `-db` text into the `[LOCAL_ID] TOOL_URL` link (`db_name`), and an absolute path would
put the checkout's path into the frozen bytes. Not taken: absolute paths (bytes of one machine); paths relative to
DIR in the cells (every path of a row is relative to LOSAT/, and every reader of the cells counts on it); a temporary
directory with copies of the files (absolute paths again); a new column (a new header for every file and every
reader). A `cwd=` row whose query is a PSSM (`pssm:`, `pssm-gz:`) or standard input (`stdin:`), whose `files` column
is set, or whose `extra_args` names a file under `tests/` (an argument that would not be rebased) is refused
(`run_dir`; such rows are not needed, and the mechanism stays small). An `rps-gz:` db cell is taken: its names are
databases of the inflated directory, not paths. `freeze` and `check` refuse to start when LOSAT/.ncbirc exists (NCBI's application and formatter would read it in every row).

- kind `ncbi`: the expectation is NCBI's stdout, stderr and exit status (`rc`) of a run with
  `-num_threads 1`, every byte, nothing normalised. The frozen bytes are
  LOSAT/tests/fixtures/db_search/<row_id>.out and <row_id>.err (only when stderr is not empty).
  Where NCBI's run at `-num_threads N` (N > 1) writes other bytes or ends with another exit status than at 1
  thread (psiblast's rows whose database read fails: NCBI's multi-thread run reports `Database memory map file
  error` where its 1-thread run reports the read's own error), the row also has an N-thread freeze, the files
  fixtures/db_search/n<N>/<row_id>.out, .err (only when stderr is not empty) and .rc (the exit status), with no
  manifest columns (`freeze_threads`); `check` at N threads compares stdout, stderr and the exit status with it
  (side files, PSSM files and the manifest's hashes with the 1-thread freeze, which they must equal). The count
  is the run's thread count, min(N, online CPUs), which NCBI 2.17.0 and LOSAT run (`online_cpus`), so a
  4-thread check on a 4-CPU CI runner and on a larger host compares with the same freeze. A row with N-thread freezes that a check runs at
  another count than 1 or one of them is `threads-skip`. Rows that keep the 1-thread expectation at every count
  have none (`threads_contract`): the rows of rpsblast and rpstblastn, the copy, device, valgrind and near rows,
  `-subject` searches (NCBI runs them on one thread, `IGNORED_THREADS`), and a row whose covers cell has a part
  ` | ncbi-threads: 1`, the record of a row where NCBI's run at `-num_threads N` ends by a signal or its runs
  differ (an NCBI-defect exception, which PD-LOSAT-NCBI-DEFECTS must list; `freeze --threads N` goes on with the other
  rows and ends non-zero, naming each such row, where a row without it has such a run). `check` refuses to start where fixtures/db_search/n<N>/ holds a file that is not an
  N-thread freeze of a row without that contract (`stray_thread_freezes`: a file of no manifest row, of a row
  that keeps the 1-thread expectation, or a freeze without its `.out` or `.rc`).
- a `ncbi` row whose `covers` cell has `ncbi-near: ROW_ID` (up to a ` | ` or the end of the cell): the expectation
  is the frozen bytes, exit status and hash columns of the `ncbi` row ROW_ID, NCBI's run of a near input (the same
  search with the mask one letter shorter, in TBLASTN and TBLASTX the fewest bases after which every reading frame
  keeps a letter after its part; for exception 21 the freed letters stored as `X`, or `N`, so that they stay masked
  in the alignments and the statistics), where NCBI's own run of the row reaches an approved NCBI defect
  (PD-LOSAT-NCBI-DEFECTS exceptions 13 and 21: `-db_hard_mask` with a mask that runs to the end, on which NCBI BLAST+
  2.17.0 crashes, adds rows from the masked letters, drops seeds of the next subject or writes an HSP many times;
  exception 3: a one-hit gapped start whose window reads past the end of a database volume's last memory page, where
  NCBI faults; exception 19: a hit list size whose preliminary size passes NCBI's Int4, with the near size
  1073741798; exception 23: BLASTX `-use_sw_tback`'s heap test in e-value mode past NCBI's
  array of a batch's heaps, with the near input that follows each query batch by queries without a hit, where
  they add no byte: outfmt 6, or a batch that fails and writes nothing; exception 29: `-db_hard_mask` with
  overlapping masks after which NCBI's word hits reach diagonal entries of another subject, with the near database
  that holds a spacer of `X` between the two subjects under an alias with the database's statistics; exception 31:
  a PSSM file's gapped Lambda for which NCBI's search for the hit-saving cutoff never ends, with the near Lambda
  8e-9 whose search stays inside Int4, in outfmt 7, which prints neither Lambda; exception 8: a cutoff quotient
  past the range of a double, with the near `-evalue 1e-200` whose quotient stays finite; exception 37: DELTABLAST
  `-query_loc` with a range whose domain hits NCBI writes past its alignment of conserved domains, where NCBI
  crashes, with the near input the range's letters as a query of their own, in fields that read no query letter;
  exception 39: the organism report (`-outfmt 18`) for a sequence with a definition line without a Seq-id and two or
  more HSPs, where NCBI repeats the lines before it once per HSP, with the near `-max_hsps 1` run;
  exception 42 (Q-BANK, row `db.xs.blastx.qbank.C.6`): the compressed lookup table of a query batch that needs more than 1024
  overflow banks, past which NCBI writes outside its array of bank pointers and crashes (SIGABRT, exit 134), with the
  near row the same file with `BATCH_SIZE=1`, each query's table fitting in NCBI's banks: LOSAT searches to the end and
  writes the bytes NCBI writes with `BATCH_SIZE=1`; the rows `db.xs.*.qbank.S.6`, whose one query needs exactly 1025 banks
  and which NCBI survives, are plain `ncbi` rows; exception #2724: BLASTP unified P-values, where a query takes the
  values of the next one, with the near row the same queries in one query chunk, a copy row).
  The row has no frozen stdout or stderr of its own; `freeze` does not run NCBI for it and copies ROW_ID's columns
  (`near_row`), and for a row with PSSM files (the same `files` kind as ROW_ID's) ROW_ID's `side_sha256` and frozen
  PSSM files under the row's own names (`copy_near_pssm`; none when ROW_ID froze none: of the kinds `pssm-asn` and
  `pssm-both`, a file over 64 KB is its `side_sha256` item alone). ROW_ID is an `ncbi` row of the same outfmt without
  a near row of its own, and an `ncbi` row takes all of its bytes.
- a `ncbi` row whose `covers` cell has a part ` | ncbi-own: SIDE`: two of its sequences have ids that match, and the
  frozen bytes are NCBI's run of the same search with ids that meet nothing, the old ids put back (ncbi_own.py;
  `freeze_own`). `own-proof` runs plain `ncbi` rows this way and compares with their frozen bytes.
- a `ncbi` row whose `covers` cell has a part ` | ncbi-changed: TEXT`: the frozen bytes are NCBI's run of the row after
  the change that TEXT names, for a row that the judge above cannot run; `freeze` keeps them (`changed_input`). A
  `losat-rejection` row can have it beside `ncbi-first: N bytes`: its stdout is the first N bytes of that run.
- a `ncbi` row whose `covers` cell has a part ` | ncbi-pident` (`counted_row`): NCBI's `nident`, the only column of the
  alignment, is a 0 that is no count; stdout is compared with NCBI's run with `pident` as a further, last column,
  <row_id>.pident.out, without that column (`counted_stdout`); <row_id>.out stays NCBI's run of the row. The SHA-256 of
  <row_id>.pident.out is in side_sha256. ` | ncbi-pident but lines N[,N...]`: in those lines NCBI's count stays: one of NCBI's
  two runs counts another record's letters there (Seq-ids that meet).
- a `ncbi` row whose `covers` cell has a part ` | ncbi-valgrind`: the frozen bytes are NCBI's run under valgrind
  memcheck, where NCBI's native run reads past its buffers or uses uninitialised memory; valgrind reports the reads and
  goes on. Where those bytes reach the run, NCBI may crash there or write bytes that the heap's layout decides, which
  the environment moves, so that its output may change from run to run (for example PD-LOSAT-NCBI-DEFECTS exception 3,
  the window of a one-hit gapped start of negative length in `BlastGetStartForGappedAlignment`; with `-db_hard_mask`,
  the traceback's `ALIGN_EX`); where the source shows that they cannot change the output (for example with
  `-db_hard_mask`, `Blast_HSPListsMerge`, `Blast_SemiGappedAlign` and reads past a block in the preliminary search; the
  organism report of `-outfmt 18`), the row is frozen under valgrind all the same; the manifest's comment lines name
  each row's site. A row is `ncbi-valgrind` when memcheck (`valgrind -q`) reports an error in NCBI's run of it and
  valgrind's exit status, stdout, stderr and files are the frozen ones; a row whose memcheck run is clean stays native,
  even where valgrind's stdout differs (valgrind's floating point can change the last digit of a real number). A row
  with a memcheck error whose valgrind exit status, stdout, stderr or files are not the frozen ones (valgrind's run
  crashes there, or its floating point changes the bytes) stays native until its cause is read, and stays native where
  the reading shows that the bytes read cannot change NCBI's output (the rows `db.t5b.*` whose taxonomy database NCBI
  reads past its mapping, PD-LOSAT-NCBI-DEFECTS exception 14, where valgrind's run crashes; rows that valgrind's
  floating point alone changes); it is not frozen under valgrind. `freeze` runs an `ncbi-valgrind` row only with
  `--valgrind CMD` (the command line put before NCBI's, for example `valgrind -q --log-file=/dev/null`, so that NCBI's
  stderr stays its own; a stderr with valgrind's `==PID==` lines stops the freeze) and otherwise leaves its columns and
  files as they are (`under_valgrind`).
- a `ncbi` row whose `covers` cell has `ncbi-stack: unlimited`: `freeze` runs NCBI with no stack limit
  (`RLIMIT_STACK` infinity). NCBI's reader of a PSSM recurses once per nested value on its main thread's stack,
  and with the default 8 MiB a PSSM whose values nest some thousands of levels deep crashes it (SIGSEGV) at a depth
  that the stack limit, the environment and the stack's random start move; its output with a stack large enough
  is the expectation (PD-LOSAT-NCBI-DEFECTS exception 15). `check` runs LOSAT with the caller's limit.
- a `ncbi` row whose `covers` cell has `device: MODE` (Linux only; line RG item T6a): the run's report goes to a
  device that fails, and the expectation is NCBI's exit status and stderr and the bytes that reached the device,
  frozen as <row_id>.out. MODE `stdout-full`: standard output is /dev/full (nothing reaches it); `out-full`:
  `-out /dev/full`; `fsize=N`: `-out` a file of a temporary directory under `RLIMIT_FSIZE` N with SIGXFSZ ignored
  (the write past N bytes fails with EFBIG, as `prlimit --fsize`), whose bytes are frozen; `check` limits LOSAT's
  file to N plus the bytes that LOSAT's words add to those bytes (`device_growth`: LOSAT's version statement,
  `BLASTN (LOSAT 0.2.0)` where NCBI's is `BLASTN 2.17.0+`, moves the same point of the report that far). Standard
  output must be empty in the last two (`run_on_device`). `stdout-fsize=N`: standard output is that limited file
  (no `-out`); `stdout-stderr-fsize=N`: standard output and standard error are that one file (`> file 2>&1`);
  `stderr-full`: standard error is /dev/full (standard output is the report); `out-stdout-merged` (line RG item
  T8a): `-out /dev/stdout`, standard output a pipe and standard error into it (`2>&1`), whose merged bytes are the
  frozen .out (no .err), so the row pins where each message lands in the report; `stdout-closed`, `stderr-closed`: a
  pipe whose reader closed before the start, LOSAT's only (NCBI is ended by SIGPIPE), whose expectation is the
  `ncbi-near` row of the full device (PD-LOSAT-CLI-NONSEARCH-DIFFERENCES exception 5). A device row whose
  `covers` cell has a part ` | losat-write-failure` is one where NCBI's run ends with exit status 0 although the
  write of its report failed (SAM, whose writer drops its write errors; the end of a report held in NCBI's buffer
  until the exit): LOSAT's run ends with exit status 6 and NCBI's stderr followed by "BLAST failed to write
  output\n" (`WRITE_FAILURE`, `cli::NativeError::write_failure`; Owner decision RGCUT-1, 2026-12-04, 「Q-RGCUT=A」:
  a failed write is never a silent difference), and the bytes that reached the device are still NCBI's
  (`losat_write_failure`; a flagged row whose NCBI exit status is not 0 is a problem). A row without a device has
  that part where the object manager cut its run at the failed write of an object's text after it failed the main
  thread's diagnostic stream (`objmgr::annot_index::End::FailedWrite`; the rows of the object manager's cases f33,
  k04, k07, k08, k09, k13, k16, k17 and w1), whose NCBI run ends with exit status 0 and nothing more: LOSAT's run
  ends with exit status 6 and, after NCBI's stderr, the line feed that the failed stream writes of its text
  (`MUTED_WRITE_FAILURE`); its `-outfmt 11` error archive gains that line feed's empty message
  (`with_empty_archive_message`). A row with a part ` | losat-file-write-failure` (no device) is one where NCBI's
  run ends with exit status 0 after its post of a PSSM file that it failed to write (psiblast's `-out_pssm` file
  that cannot be opened, NCBI's serial-stream post `(802.5) ... write fault`): LOSAT's run ends with exit status 6
  (the library's call fails) and "BLAST failed to write output\n" after NCBI's stderr (`WRITE_FAILURE`,
  `losat_file_write_failure`; RGCUT-1). `check --library` skips the device rows (`library-skip`): the library writes
  no standard output or standard error of NCBI's, and the `-out` file of its `run_to_file` (the command line's stream,
  `report::ostream::ReportStream::of_library_file`) is checked against the command line in `tests/library_api.rs`;
  outside Linux they are `device-skip`. That status is also the one of a row that asks for what Windows cannot do,
  on Windows (`windows_cannot`): a directory opened as a file, or `.ncbirc` as the registry of NCBI's application.
  Every other row is compared on Windows with NCBI's bytes in the form that its code writes there (`windows_text`).
- a `ncbi` row whose `covers` cell has `ncbi-copies: PATH [NAME=VALUE ...]` (up to a ` | ` or the end; a "copy row",
  `copies_cell`): the expectation is made from NCBI's run on the oracle query file PATH (relative to LOSAT/) in place
  of the row's query file. In PATH each query is followed by a copy of itself (its residues under an id that starts
  with `COPY`: `>COPY`, `>COPY2`), in the same batch of the oracle run, whose batches without the copies are those of
  LOSAT's run (`query_batches`; `copy_oracle_problems` checks both files). With unified P-values (`blastp
  -comp_based_stats 1u`, `2u`, `3u`) NCBI BLAST+ 2.17.0 adjusts a query's E-values with the values of the next query
  of its batch and, for a batch's last query, with bytes past its array that change from run to run; LOSAT uses the
  query's own (PD-LOSAT-NCBI-DEFECTS). In the oracle run the next query of each original query is its copy, whose
  values are the query's own, so its report is NCBI's with its own values. The `NAME=VALUE` words (BATCH_SIZE, CHUNK_SIZE or OVERLAP_CHUNK_SIZE: `COPY_ENV_NAMES`) are the oracle
  run's environment in place of the row's own words of those names. Each batch of both runs is searched in one
  chunk (`query_chunks`: the copy would move the split of a longer batch, and the split can change the preliminary
  hits). `freeze` runs NCBI
  `-num_threads 1` on PATH, which must exit 0, freezes its stderr as <row_id>.err without the copies'
  warnings (`cut_copies_stderr`: a query without a residue to score; the original queries are counted again), keeps its whole stdout unchanged as <row_id>.copies.out (the evidence) and writes as <row_id>.out
  (with the row's hash and size cells; rc 0) the cut of it by a fixed rule per output format
  (`cut_copies`): outfmt 6, the lines whose first field starts with `COPY`; outfmt 7, each copy's block (its `# BLASTP
  2.17.0+` line up to the next such line or the final line), and the number of the final line `# BLAST processed N
  queries` lowered by the copies; outfmt 0, each copy's report (its `Query=
  COPY` line up to the next `Query= ` line or, for the last query, up to the final `  Database: ` block); outfmt 5, each
  copy's `<Iteration>` element, with the numbers of the iterations kept counted again (`<Iteration_iter-num>`,
  `<Iteration_query-ID>` and `<Iteration_message>`). The report of a copy that ends a batch changes from run to run: a later freeze keeps the frozen whole output when its cut is the new run's cut. A copy row is a BLASTP row of outfmt 0, 5, 6
  or 7 with the default fields; the loader refuses any other. A hit list that fills does not limit a copy row
  (`-max_target_seqs`, `-num_descriptions` and `-num_alignments` are allowed): NCBI's composition-based redo takes the
  matches in the order of their queries and ends the remaining ones early (`BlastCompo_EarlyTermination`) only while
  the list of every query of the batch is full, and the lists of the queries after the one in work are still empty.
  So in the oracle run no match of an original query is ended early (its copy, or another query, follows it); only
  the copy's matches can be, and the copy's report is cut out. LOSAT ends no match early with unified P-values
  (`BlastCompoHeap::without_early_end`), so the cut is its expectation also where a list fills. `freeze` prints the
  number of subjects of each query of the oracle output (`subjects_per_query`). `check` cuts the frozen whole output
  again, fails the row when that differs from <row_id>.out, and compares LOSAT's run of the row's own query file with
  <row_id>.out as for any `ncbi` row.
- a row whose `covers` cell has a part ` | mem: N GiB` (N a whole number; `mem_gib`) is a row whose run takes
  several GiB of memory, about N at most (the larger peak of LOSAT's and NCBI's runs, rounded up): the rows
  `db.xs.*.qbank.*`, whose compressed lookup tables fill 1025 or more overflow banks (5.3 to 7.0 GB, line RG item
  Q-BANK=B). Every runner of the manifests runs such rows after the others and one at a time, so that two of them
  never run at once on a machine of 16 GB (the 4-vCPU runners of ci.yml): `freeze` and `check` run every row one
  after the other, and `check` runs the rows with the part after those without it (`--mem-rows all`, the default);
  `check --mem-rows skip` leaves them out and `--mem-rows only` runs only them, so that a caller that runs several
  checks at once (ci_fast_regressions.py: each program at 1 and 4 threads and through the library, `--jobs` at a
  time) runs them in a phase of their own after the others, one check at a time. N says what such a row takes; the
  runners do not read it further.
- kind `losat-rejection`: LOSAT must exit with `rc`, write nothing to stdout, and its stderr must
  contain the text that follows `expect: ` in the `covers` cell (up to the end of the cell or a
  ` | ` separator). The hash columns stay empty. A rejection row with a PSSM files kind must also
  write no PSSM file. A rejection that LOSAT makes after reports that NCBI writes too (a refusal at a
  later query batch, as tblastn's `db.xs.tblastn.bat.*`) has a non-empty `stdout_bytes` cell: its stdout must be NCBI's of the same command, frozen as
  <row_id>.out by `freeze` (which runs NCBI for such a row and keeps only its stdout) and checked
  against `stdout_sha256`. Its `rc` and stderr are LOSAT's. A rejection row whose `covers` cell has
  `ncbi-near: ROW_ID` takes its stdout from the `ncbi` row ROW_ID of the same outfmt, NCBI's run of a near
  input that writes the bytes LOSAT writes before it refuses, and one with `ncbi-near: ROW_ID first N bytes`
  takes the first N bytes of that run (a row of outfmt 13 or 14 with side files: the first N bytes of its master and
  every side file of the near run, `rejection_side_problems`): an input that fails at the same step where NCBI crashes on the row's
  own (line RG item X4: the failed batch of a Smith-Waterman redo), the query batches before the batch that
  LOSAT refuses and NCBI searches on (X4: the negative CHUNK_SIZE pair whose chunks leave gaps; X5: a copy
  row whose query file holds the batches that LOSAT writes before it refuses, where NCBI's own run of the
  row reads past its array there; line WQA D10: two queries of one ID under `-parse_deflines`, the refused
  one's letters in the near input a line that NCBI's reader refuses), the rounds before the one that LOSAT
  refuses (psiblast with
  `-num_iterations 1`), or a search of the same database and
  output format whose first N bytes are the prolog that LOSAT writes before it refuses the report (line RG
  item T3c: the same search with a description table, which NCBI ends with an exception at an HSP of length
  0, or without a hit; item T4b-f: the refusals after the prolog that BLASTP, PSIBLAST, RPSBLAST and TBLASTN
  write before their first batch, rows `db.pro.*` and `db.id.pro.*` with a query without hits). `freeze` runs nothing for such a row and writes the sha256 and size of those bytes
  into its stdout columns, `check` reads them from ROW_ID's frozen stdout (`frozen_id`, `expected_stdout`),
  and the row keeps its own rc and stderr (LOSAT's). Where NCBI ends a row by a signal (a crash), its stdout
  stops where the crash cuts it, which its heap and the environment move (the same official 2.17.0 binary
  wrote 349 bytes of db.x2g.bx.of.p0127.nd0.1 when it was frozen and 17 in later runs): no expectation.
  `freeze` stops on such a run before it writes a file (`refuse_signal`); the row takes its stdout from a near
  row, or has empty stdout cells where LOSAT writes nothing before it refuses. A rejection row whose `covers`
  cell has a part ` | ncbi-first: N bytes` expects the first N bytes of NCBI's run of its own command, the
  bytes before a value that NCBI's run leaves undetermined (line RG-KB item 18b: the uninitialised `staxid`
  of a query's first row, a different number in each run, which LOSAT refuses after the bytes before it), or
  the prolog that NCBI writes before the batch whose report LOSAT refuses (line RG item X7-1 fix round 2: the
  batch's refusal comes after the reports of the batches before, and the first batch's after the prolog), or
  the reports of the query batches before the batch that LOSAT refuses where NCBI's run goes on (line RG series D,
  D-SO-5: tblastx's reports of a sequence that NCBI writes with other names or whose count NCBI's heap moves);
  `freeze` keeps only those N bytes (`own_cut`), and stops where NCBI wrote fewer. A rejection row whose
  `covers` cell has a part ` | ncbi-stderr` checks its whole stderr too: LOSAT's minus its last line (the
  refusal) must be NCBI's stderr of the row's own command, with LOSAT's one warning of a short taxdb.btd
  for NCBI's posts of it (`losat_wording.without_short_btd`), up to its exception report
  (`Error: NCBI C++ Exception:`, or the application's `BLAST engine error: ` of an engine exception,
  exit 3, `CATCH_ALL` as cited at `cli::NativeError`; line RG item X7-1r: BLASTP's XML of a found
  query), which `freeze` runs and writes as <row_id>.err with `stderr_sha256`
  (`ncbi_stderr`; a run without that report stops it). A rejection row of outfmt 13 or 14 (`files`
  `xinclude`) expects the master and the side files of NCBI's run of its own command, compared as an
  `ncbi` row's (`xinclude.problems`), with its own rc and stderr (LOSAT's): NCBI writes each side file
  whole before it makes the next report, opens a report's file before it makes the report and writes
  the master only in the epilog, so where it crashes making the refused report (the title of line RG
  series D, item xml-stream, remaining-gaps DECISIONS D-SO-8) the files are whole: the side files
  before it, the refused report's file empty, an empty master. `freeze` takes them from that run, a
  crash included (`rejection_files`; the crash cuts only standard output, which is empty).

`freeze --ncbi-bin DIR [--program NAME] [--only PREFIX] [--valgrind CMD]` runs NCBI for the `ncbi` rows, writes the frozen files and
rewrites the rc, hash and size columns of the manifest (rows outside --program and --only keep theirs;
the default is every program), and stops with an error where NCBI ends a run by a signal, before it writes
that row's files or the manifest (`refuse_signal`); it also refreezes the N-thread freezes that the rows it
freezes have, and refuses before any run where one of them has an N above the online CPUs (NCBI would run fewer
threads). `freeze --ncbi-bin DIR --threads N [--program NAME] [--only PREFIX]` (N > 1, at least N online
CPUs) writes or removes only the N-thread freezes of the selected rows (`freeze_threads`: three runs at
`-num_threads N`, which must agree and end by no signal, else the freeze stops, but for a row with
`ncbi-threads: 1`, which it does not run) and leaves the manifest as it is. A freeze writes only the manifest
files whose text it changed (`write_manifest`): freezes of rows of other files in one checkout keep each other's
rows, and where another run wrote such a file after this freeze read it, the freeze stops with an error and
writes no manifest file. It runs NCBI in a cleaned environment (see `check`), because each
variable and file that is cleaned changes NCBI's result: BLASTDB, NCBI*, BLAST*, BATCH_SIZE, CHUNK_SIZE,
ARCHIVE_FORMAT, PRE_FETCH_SEQS_LIMIT, OLD_FSC, BL2SEQ_LEGACY, ADAPTIVE_CBS, CTOOLKIT_COMPATIBLE, FMTCFG, GETURL_DEBUG, and `~/.ncbirc`
(HOME is an empty directory); every NCBI run then gets BLAST_USAGE_REPORT=false (`ncbi_env`: NCBI BLAST+
sends no usage report with the run's parameters to NCBI and reads `.ncbirc` once at configuration load).
LOSAT's runs (`check`) get the same clean environment (LOSAT ignores `BLAST_USAGE_REPORT` and reads `.ncbirc`
once at configuration load under `PD-LOSAT-CLI-NONSEARCH-DIFFERENCES` approved exception 15).

`check --losat BIN [--threads N] [--program NAME] [--only PREFIX] [--outfmts N,...] [--mem-rows all|skip|only] [--out TSV]` runs LOSAT with `-num_threads N`
(default 1) in the environment of `freeze` (`ncbi_env`: BLAST_USAGE_REPORT=false and no other NCBI*, BLAST*, LOSAT_*,
BATCH_SIZE, CHUNK_SIZE, PRE_FETCH_SEQS_LIMIT, OLD_FSC, BL2SEQ_LEGACY, ADAPTIVE_CBS, CTOOLKIT_COMPATIBLE, FMTCFG or GETURL_DEBUG
variable; HOME and USERPROFILE are an empty directory, so that no `~/.ncbirc` names a taxonomy database or a BLASTDB), compares
stdout, stderr and exit status with the frozen files (and checks that each frozen file's sha256 is the
manifest's), prints one line per row (`same`, `rejection`, or `differs` with the first differing
line; `threads-skip` for a row whose NCBI output depends on the thread count and has no freeze at this run's),
writes the same lines to --out, ends with the line `# rows=R differing=D threads=N threads_skipped=K`, and exits 0
only when no row `differs`.
`--outfmts 5,13` keeps only the rows whose output format (the number that starts the `outfmt` cell) is one of
those numbers (`check_wasm_threading.py` runs blastx's XML, XML2 and JSON rows through the WASI commands so).
With `--library` BIN is `examples/library_command_line`, the same search through the library API: a
failure's exit status counts as any other failure's, a rejection row writes there what the command line
writes before its refusal (the library writes to its writers as the command line does, and what was
written before an error stays, `api::run`: nothing for most rows, the prolog for blastx's `db.x2g.*`
rows, the reports of the query batches before for the refusals at a later query batch, as tblastn's
`db.xs.tblastn.bat.*`), a row whose query the reader refuses is
`library-input-error` when the message is the command line's (the library reads the whole query
before it searches, so the reports of the batches before the error do not exist; so is a rejection
row whose query has a reader error after the batch that the command line refuses). psiblast's rounds
(`-num_iterations` other than 1), its PSSM files (the PSSM kinds) and the PSSM queries of psiblast
and tblastn (`-in_pssm`, the library's `Inputs::pssm`) run through the library as on the command line;
the rows of deltablast (the library API has no such program), those of `-help` (a search of the library
has no output for the text: its error holds it), those that give both
`-query` and `-in_pssm` (the library's query is one or the other), those that give `-in_msa` with either of them,
those with `-msa_master_idx` or `-ignore_msa_master` and no `-in_msa` (the library takes the options with the
alignment, `Inputs::msa`), those that write the search strategy file (`-export_search_strategy`, which the
library refuses), those that read one (`-import_search_strategy`, which the library refuses in an argv: its search
strategy is bytes, `Search::read_strategy` and `Inputs::strategy`, checked against the command line in
`tests/library_strategy.rs`; the example takes no such input), those that read the query from
standard input (the library's query is records), and those that set NCBI's settings of the process for its
formatter, a `cwd=` token or a token of `PROCESS_SETTINGS` (FMTCFG, NCBI, NCBI_DONT_USE_NCBIRC;
`process_settings`), are `library-skip`. The library API's contract names what a call reads of its process
(LOSAT/src/api/mod.rs:78-86: the variables of the command line's switches and diagnostics, and for a database search
what finds a database, `BLASTDB` and `.ncbirc`, and the batch and archive variables); the formatter's files and
variables of `-html` (the run directory's `.ncbirc` and FMTCFG file, `$NCBI/<name>`) are not among
them, and the library's host, LOSAT Web, runs `-html` (outfmt 0 to 4 and 18) with an empty environment and a run
directory of the files that the argv names (docs/web/abi_v2.md §3), so no Web run has them.
psiblast's alignment queries
(`-in_msa`, a query cell `msa:PATH`, the library's `Inputs::msa`) and PHI-BLAST patterns (`-phi_pattern`, the
library's `Inputs::phi_pattern`, line PS item PS8b) run through the library as on the command line.
`--ncbi-bin` and `--losat` are taken relative to the caller's directory (made absolute before a run starts in
another directory).
The tool takes no lock on the host's CPUs; whoever runs it next to other NCBI runs holds the caller's own. `freeze`
locks only the manifest directory, while it writes the manifest files.
"""
from __future__ import annotations

import argparse
import contextlib
import functools
import gzip
import hashlib
import multiprocessing
import os
import re
import shlex
import subprocess
import sys
import shutil
import tempfile
from collections.abc import Callable, Iterator
from dataclasses import dataclass
from pathlib import Path

ENGINE = Path(__file__).resolve().parents[1]
TESTS = ENGINE / "tests"
sys.path.insert(0, str(TESTS))
import xinclude_fixtures as xinclude  # noqa: E402  (the rows of outfmt 13 and 14)
import ncbi_own  # noqa: E402  (NCBI's run with ids that meet nothing, `ncbi-own` rows)
import losat_wording  # noqa: E402  (LOSAT's words in NCBI's frozen bytes, AGENTS.md rule 8)

MANIFEST = TESTS / "db_search_manifest"  # the directory: <program>.tsv for each of PROGRAMS, <program>.<family>.tsv
FROZEN = TESTS / "fixtures" / "db_search"
# The directory of a row's N-thread freeze, FROZEN / n<N> (`freeze_threads`).
THREADS_DIR = re.compile(r"n([1-9][0-9]*)")
# NCBI's warning that it runs a `-subject` search on one thread, which LOSAT does not print
# (docs/manual/src/differences.md, "Threads with -subject").
IGNORED_THREADS = b"'num_threads' is currently ignored when 'subject' is specified"
COLUMNS = ["row_id", "program", "kind", "db", "query", "extra_args", "outfmt", "rc", "stdout_sha256", "stdout_bytes",
           "stderr_sha256", "covers"]
PROGRAMS = ("blastp", "blastn", "tblastn", "blastx", "tblastx", "psiblast", "deltablast", "rpsblast", "rpstblastn")
# The caller's variables that `clean_env` drops besides NCBI*, BLAST* and LOSAT_* (each changes NCBI's result).
NCBI_ENV = ("BATCH_SIZE", "CHUNK_SIZE", "OVERLAP_CHUNK_SIZE", "OLD_FSC", "BL2SEQ_LEGACY", "ARCHIVE_FORMAT",
            "PRE_FETCH_SEQS_LIMIT", "ADAPTIVE_CBS", "CTOOLKIT_COMPATIBLE", "FMTCFG", "GETURL_DEBUG",
            "SERIAL_VERIFY_DATA_READ", "SERIAL_VERIFY_DATA_GET", "SERIAL_VERIFY_DATA_WRITE")
TIMEOUT = 600
# The limit of one run under the command of `freeze --valgrind` (memcheck runs NCBI many times slower): the
# longest measured run, db.x4b.tmask.hard.cbs0.6, took about 599 s on a loaded ws (line RL4, 2026-12-17; the
# other tblastn.x4b tmask rows 301-488 s), at TIMEOUT itself, and an hour is six times that, so that a
# re-freeze under valgrind on a busy host ends. Native runs keep TIMEOUT.
VALGRIND_TIMEOUT = 3600
# The `NAME=VALUE` tokens of `extra_args` that are environment variables of both programs: BLASTDB
# (the directory of a `taxdb.bti`), the three that cut a query file into batches and chunks, and
# ARCHIVE_FORMAT (how outfmt 11 writes its archive: unset text, `bin...` binary), PRE_FETCH_SEQS_LIMIT
# (the number of Seq-aligns above which NCBI's formatter reads the reported sequences one by one), and
# BL2SEQ_LEGACY (read for -subject only; a -db search ignores it), OLD_FSC (no Gumbel block, any value),
# ADAPTIVE_CBS (the larger preliminary hit list and its trim with composition-based statistics, any value),
# and those of `PROCESS_SETTINGS`.
# The variables of the `-html` formatter's configuration and of NCBI's registry files: FMTCFG (the name of the
# formatter's configuration file in the run directory, default `.ncbirc`), NCBI (the directory of `$NCBI/<name>`
# when the run directory has no such file, and of `$NCBI/.ncbirc`) and NCBI_DONT_USE_NCBIRC (no `.ncbirc` in
# the application's registry).
# NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:3383-3415
# (InitConfig reads NCBI and FMTCFG from the environment; GETURL_DEBUG is ignored by LOSAT under
# PD-LOSAT-CLI-NONSEARCH-DIFFERENCES approved exception 15.)
PROCESS_SETTINGS = ("FMTCFG", "NCBI", "NCBI_DONT_USE_NCBIRC")
ENV_NAMES = ("BLASTDB", "BATCH_SIZE", "CHUNK_SIZE", "OVERLAP_CHUNK_SIZE", "ARCHIVE_FORMAT", "PRE_FETCH_SEQS_LIMIT",
             "BL2SEQ_LEGACY", "OLD_FSC", "ADAPTIVE_CBS", *PROCESS_SETTINGS)
# The tokens whose value is a path relative to LOSAT/, given to the programs relative to the run directory of a
# `cwd=` row (`rebased`). FMTCFG's value is a name in the run directory, as NCBI reads it, and stays as it is.
PATH_ENV_NAMES = ("BLASTDB", "NCBI")
# The token of a row's run directory (`run_dir`): lower case, so that it is not an environment variable.
CWD_TOKEN = "cwd="
# Whether this is Windows, where `check` compares with the frozen Linux bytes in Windows' form (`windows_text`) and
# leaves out what Windows cannot do (`windows_cannot`).
WINDOWS = sys.platform == "win32"


# The text of each manifest file (by path) as this process's last `read_manifest` read it; `write_manifest` writes
# only the files whose text it changes from this one.
READ_TEXTS: dict[Path, str] = {}


def manifest_file(program: str) -> Path:
    """The file of a program's rows, but those of its row families that have their own file."""
    return MANIFEST / f"{program}.tsv"


def row_family(row_id: str) -> str:
    """The family of a row: the second word of its id (`db.ldo.bp.before.0` is a row of `ldo`)."""
    words = row_id.split(".")
    return words[1] if len(words) > 1 else ""


def family_files(program: str) -> dict[str, Path]:
    """The row families of `program` that have their own file `<program>.<family>.tsv` (a file over
    512 KiB moves a family there, `check_manifest_sizes.py`), by family, in the order of their names."""
    return {path.name[len(program) + 1:-len(".tsv")]: path for path in sorted(MANIFEST.glob(f"{program}.*.tsv"))}


def program_files(program: str) -> list[Path]:
    """The files of `program`'s rows in the order `read_manifest` reads them: its file, then its family files."""
    return [manifest_file(program), *family_files(program).values()]


def row_file(row: dict[str, str], families: dict[str, Path]) -> Path:
    """The one file of `row`: its family's own file where its program has one (`families`, of
    `family_files`), else its program's file. `read_manifest` checks it and `write_manifest` writes there."""
    return families.get(row_family(row["row_id"]), manifest_file(row["program"]))


def read_manifest() -> tuple[dict[str, list[str]], list[dict[str, str]]]:
    """The comment lines of each file (by file name) and all rows: the programs in the order of
    `PROGRAMS`, each program's file first, then its family files (`family_files`), each file's rows
    in its order. A row in the file of another program, or in another file of its program than its
    own (`row_file`), is an error, and so is a comment line after the header line: `write_manifest`
    writes every comment line before the header, so any freeze would move it. The text read of each
    file is kept in `READ_TEXTS`, with which `write_manifest` compares."""
    comments: dict[str, list[str]] = {}
    rows: list[dict[str, str]] = []
    READ_TEXTS.clear()
    for program in PROGRAMS:
        if not manifest_file(program).exists():
            # A missing file would drop its rows from every check without notice.
            raise SystemExit(f"{MANIFEST.name}/{manifest_file(program).name}: missing (every program in PROGRAMS"
                             " has a file)")
        families = family_files(program)
        for path in program_files(program):
            comments[path.name] = []
            header: list[str] = []
            READ_TEXTS[path] = path.read_text(encoding="utf-8")
            for number, line in enumerate(READ_TEXTS[path].split("\n"), 1):
                if line.startswith("#") and header:
                    raise SystemExit(f"{path.name}:{number}: a comment line after the header line (comment lines go "
                                     "before the header, where write_manifest writes them)")
                if line.startswith("#"):
                    comments[path.name].append(line)
                elif line and not header:
                    header = line.split("\t")
                    if header not in (COLUMNS, COLUMNS + xinclude.FILES_COLUMNS):
                        raise SystemExit(f"{path.name}: unexpected header {line!r}")
                elif line:
                    cells = line.split("\t")
                    if not len(COLUMNS) <= len(cells) <= len(header):
                        raise SystemExit(f"{path.name}: {len(cells)} cells in {line[:60]!r}")
                    row = {column: "" for column in header}
                    row.update(zip(header, cells))
                    if row["program"] != program:
                        raise SystemExit(f"{path.name}: the row {row['row_id']} is a {row['program']!r} row")
                    if row_file(row, families) != path:
                        raise SystemExit(f"{path.name}: the row {row['row_id']} belongs in "
                                         f"{row_file(row, families).name}")
                    rows.append(row)
    return comments, rows


def row_cells(row: dict[str, str]) -> list[str]:
    """The cells of a row in the manifest: the `files` columns are left out when they are empty."""
    cells = [row[column] for column in COLUMNS]
    if row.get("files") or row.get("side_sha256"):
        cells += [row.get(column, "") for column in xinclude.FILES_COLUMNS]
    return cells


def header_cells(rows: list[dict[str, str]]) -> list[str]:
    """The header: the `files` columns when some row has them."""
    files = any(row.get("files") or row.get("side_sha256") for row in rows)
    return COLUMNS + xinclude.FILES_COLUMNS if files else COLUMNS


def write_manifest(comments: dict[str, list[str]], rows: list[dict[str, str]]) -> None:
    """Write each file whose text this run changed: its comment lines (`comments`, by file name), the
    header (the `files` columns when some row of any program has them, so the files keep one header)
    and its rows (`row_file`). A file whose text is the one `read_manifest` read (`READ_TEXTS`) is
    left alone, whatever is on disk now, so that freezes of rows of other files in one checkout keep
    each other's rows (until 2026-12-19 a freeze wrote every file whose text on disk was not its own, so
    that the rows of a freeze of another file that ended first went back to the text read). Where
    another run wrote a file that this run changed after `read_manifest` read it, writing it would drop
    that run's rows: the freeze stops with the file's name and writes no file."""
    header = "\t".join(header_cells(rows))
    MANIFEST.mkdir(exist_ok=True)
    changed: list[tuple[Path, str]] = []
    for program in PROGRAMS:
        families = family_files(program)
        for path in program_files(program):
            own = [row for row in rows if row["program"] == program and row_file(row, families) == path]
            if not own and not path.exists():
                continue
            lines = comments.get(path.name, []) + [header] + ["\t".join(row_cells(row)) for row in own]
            text = "\n".join(lines) + "\n"
            if text != READ_TEXTS.get(path):
                changed.append((path, text))
    if not changed:
        return
    import fcntl  # POSIX: NCBI's runs of `freeze` are on Linux
    directory = os.open(MANIFEST, os.O_RDONLY)
    try:
        # Freezes of one checkout write one after another, so that none writes between another's comparison and
        # its write; closing the descriptor releases the lock.
        fcntl.flock(directory, fcntl.LOCK_EX)
        moved = [path for path, _ in changed if (path.read_text(encoding="utf-8") if path.exists() else None) != READ_TEXTS.get(path)]
        if moved:
            raise SystemExit(", ".join(f"{MANIFEST.name}/{path.name}" for path in moved) + ": written after this "
                             "freeze read the manifest (by another freeze of rows of the same file in this checkout, "
                             "or by hand); this freeze wrote no manifest file, only the frozen files of its rows: "
                             "freeze them again when that write is done")
        for path, text in changed:
            path.write_text(text, encoding="utf-8")
    finally:
        os.close(directory)


def extra_tokens(row: dict[str, str]) -> list[str]:
    return shlex.split(row["extra_args"])


def is_env_token(token: str) -> bool:
    """Whether `token` of `extra_args` is `NAME=VALUE` with NAME one of `ENV_NAMES` (an environment variable)."""
    name, equals, _ = token.partition("=")
    return bool(equals) and name in ENV_NAMES


def is_cwd_token(token: str) -> bool:
    """Whether `token` of `extra_args` is the row's run directory `cwd=DIR` (`run_dir`)."""
    return token.startswith(CWD_TOKEN)


def run_dir(row: dict[str, str]) -> str | None:
    """DIR of the row's token `cwd=DIR` (relative to LOSAT/), or None: the row runs in LOSAT/. Refuses a second
    token, an empty or absolute DIR, and the rows the mechanism does not take: a PSSM, alignment, standard-input or `none:` query, a
    `files` column, an argument of `extra_args` that names a file under `tests/` (it would
    reach the program relative to LOSAT/ from DIR). An `rps-gz:` db cell is taken: its names are databases of the
    inflated directory (`rps_env`), not paths."""
    tokens = extra_tokens(row)
    dirs = [token.removeprefix(CWD_TOKEN) for token in tokens if is_cwd_token(token)]
    if not dirs:
        return None
    where = row.get("row_id", "?")
    if len(dirs) > 1 or not dirs[0] or os.path.isabs(dirs[0]):
        raise SystemExit(f"{where}: one token cwd=DIR, DIR relative to LOSAT/ (got {dirs})")
    if row["query"].startswith(("pssm:", "pssm-gz:", "msa:", "none:", *STDIN_PREFIXES)) or row.get("files"):
        raise SystemExit(f"{where}: a cwd= row has a query file, a db or subject: cell and no files column")
    named = [token for token in tokens if token.startswith("tests/")]
    if named:
        raise SystemExit(f"{where}: a cwd= row names no file in extra_args ({named}); paths go in the db, subject: "
                         "or query cell, or BLASTDB= and NCBI=")
    return dirs[0]


def row_cwd(row: dict[str, str]) -> Path:
    """The directory the programs of `row` start in: LOSAT/DIR of its `cwd=DIR` token, else LOSAT/."""
    directory = run_dir(row)
    return ENGINE / directory if directory is not None else ENGINE


def rebased(path: str, row: dict[str, str]) -> str:
    """`path` (relative to LOSAT/, as the row's cells name it) as the programs of `row` get it: relative to DIR of
    its `cwd=DIR` token (`os.path.relpath`, written with `/` on every machine, as NCBI writes the text it is given
    into its reports), or as it is (no token, an empty or an absolute path)."""
    directory = run_dir(row)
    if directory is None or not path or os.path.isabs(path):
        return path
    return os.path.relpath(ENGINE / path, ENGINE / directory).replace(os.sep, "/")


def process_settings(row: dict[str, str]) -> bool:
    """Whether `row` sets NCBI's settings of its process for the formatter: a `cwd=` token (the run directory's
    `.ncbirc` and FMTCFG file) or a token of `PROCESS_SETTINGS`. `check --library` skips such a row."""
    return any(is_cwd_token(token) or (is_env_token(token) and token.partition("=")[0] in PROCESS_SETTINGS)
               for token in extra_tokens(row))


def rps_cell(cell: str) -> tuple[list[str], set[str], dict[str, str], str | None] | None:
    """The profile databases of an rpsblast `db` cell `rps-gz:NAME[+NAME2...][!EXT...][!EXT=FILE...][@ALIAS]`:
    the names (`-db "NAME NAME2"`; `DIR/NAME`: NAME's files inflated into the subdirectory DIR, a copy of a
    volume under its own base name), the extensions left out (`!aux`, `!freq`), the files put in their
    place (`!aux=FILE`: LOSAT/tests/db_search/rps/FILE as each NAME.aux, inflated when FILE ends in .gz;
    `!EXT=/`: an empty directory named NAME.EXT, a path that is not a regular file, which Git cannot hold) and
    the alias file the run searches (`@ALIAS`: LOSAT/tests/db_search/rps/ALIAS.pal beside the inflated files,
    `-db ALIAS`; its DBLIST names them); None for another cell."""
    if not cell.startswith("rps-gz:"):
        return None
    body, at, alias = cell.removeprefix("rps-gz:").partition("@")
    names, *changes = body.split("!")
    dropped = {"." + change for change in changes if "=" not in change}
    replaced = dict(("." + change.split("=")[0], change.split("=")[1]) for change in changes if "=" in change)
    return names.split("+"), dropped, replaced, (alias if at else None)


DB_DIR_LEN_FILE = TESTS / "db_search" / "rps" / "db_dir_len.txt"


def db_dir_len() -> int:
    """The length of a `{db_dir}` directory's path in the rows that keep it (`inflate_rps`); the
    file is read by `wording::tests::archive_messages_are_wrapped_again_as_ncbi_wraps_them` too."""
    return int(DB_DIR_LEN_FILE.read_text())


def temp_dir_of_length(prefix: str, length: int) -> Path:
    """A fresh directory under the temporary directory (links resolved; `/tmp` or `/var/tmp`, on Windows the root of
    its drive, when that path is too long) whose path is exactly `length` characters: the name's prefix is lengthened. The
    wraps of an ASN.1 message that holds the path (NCBI's RPS errors in an archive) depend on its
    length, so a frozen `{db_dir}` stands for one."""
    random_part = 8  # `tempfile.mkdtemp` appends eight random characters.
    parents = [Path(tempfile.gettempdir()).resolve(), Path("/tmp").resolve(), Path("/var/tmp").resolve()]
    if WINDOWS:
        parents.append(Path(parents[0].anchor))
    for parent in parents:
        pad = length - len(os.path.join(parent, prefix)) - random_part
        if pad >= 0 and parent.is_dir():
            target = Path(tempfile.mkdtemp(prefix=prefix + "p" * pad, dir=parent))
            if len(str(target)) != length:
                raise SystemExit(f"{target} has {len(str(target))} characters, not {length}")
            return target
    raise SystemExit(f"no temporary directory of {[str(p) for p in parents]} is short enough for a directory path "
                     f"of {length} characters")


def inflate_rps(cell: str, token: bool = False) -> Path:
    """A fresh directory (its path with links resolved, as NCBI's RPS errors print it) holding the
    files LOSAT/tests/db_search/rps/NAME.*.gz of the cell's databases, inflated, but the extensions it
    leaves out or replaces, and the cell's alias file. With `token` (the row keeps the directory as
    `{db_dir}`, `rps_dir_token`) its path has `db_dir_len()` characters."""
    names, dropped, replaced, alias = rps_cell(cell)
    rps_dir = TESTS / "db_search" / "rps"
    target = temp_dir_of_length("rps_db_", db_dir_len()) if token else Path(tempfile.mkdtemp(prefix="rps_db_")).resolve()
    for name in names:
        sub, _, name = name.rpartition("/")
        into = target / sub
        into.mkdir(parents=True, exist_ok=True)
        sources = sorted(rps_dir.glob(f"{name}.*.gz"))
        if not sources:
            raise SystemExit(f"no files LOSAT/tests/db_search/rps/{name}.*.gz")
        for source in sources:
            inflated = source.name.removesuffix(".gz")
            if inflated[len(name):] in dropped or inflated[len(name):] in replaced:
                continue
            (into / inflated).write_bytes(gzip.decompress(source.read_bytes()))
        for extension, file in replaced.items():
            if file == "/":
                (into / f"{name}{extension}").mkdir()
                continue
            data = (rps_dir / file).read_bytes()
            (into / f"{name}{extension}").write_bytes(gzip.decompress(data) if file.endswith(".gz") else data)
    if alias is not None:
        (target / f"{alias}.pal").write_bytes((rps_dir / f"{alias}.pal").read_bytes())
    return target


def rps_dir_token(row: dict[str, str]) -> bool:
    """Whether the row's outputs name the database's directory, frozen as the token `{db_dir}`."""
    return "path: {db_dir}" in row["covers"]


def cwd_dir_token(row: dict[str, str]) -> bool:
    """Whether the row's outputs name its run directory (`row_cwd`), frozen as the token `{cwd}`."""
    return "path: {cwd}" in row["covers"]


def rps_env(row: dict[str, str], env: dict[str, str], db_dir: Path) -> dict[str, str]:
    """`row_env` of an RPS row whose database is inflated in `db_dir` (`inflate_rps`): BLASTDB is that
    directory, then the row's own `BLASTDB=DIR` (the directory of a `taxdb.bti`) after it in the search
    path."""
    run_env = row_env(row, env)
    own = run_env.get("BLASTDB") if any(token.startswith("BLASTDB=") for token in extra_tokens(row)) else None
    run_env["BLASTDB"] = str(db_dir) if own is None else f"{db_dir}{os.pathsep}{own}"
    return run_env


def subjects_argv(cell: str, rebase: Callable[[str], str] = str) -> list[str]:
    """The arguments of a `db` cell: `-db DB`, `-subject PATH` for a cell `subject:PATH`, or `-db NAME`
    (`-db ALIAS` with `@ALIAS`) for an rpsblast cell `rps-gz:NAME...` (`rps_cell`; the run's BLASTDB is the
    inflated directory). `rebase` gives each path (each name of DB, separated by spaces, and PATH) as the run
    names it (`rebased`; by default as it is)."""
    if cell.startswith("subject:"):
        return ["-subject", rebase(cell.removeprefix("subject:"))]
    if (rps := rps_cell(cell)) is not None:
        return ["-db", rps[3] if rps[3] is not None else " ".join(rps[0])]
    return ["-db", " ".join(rebase(name) for name in cell.split(" "))]


def query_stdin(row: dict[str, str]) -> tuple[str, Path | None] | None:
    """The standard input of a row whose query cell is `stdin:pipe:PATH`, `stdin:file:PATH` or `stdin:empty`
    (`-query -`): ("pipe", the file PATH relative to LOSAT/, whose bytes the run reads through a pipe),
    ("file", PATH, the file itself as the run's standard input) or ("empty", None, an empty pipe). None for
    any other cell (the run keeps the caller's standard input and reads none)."""
    cell = row["query"]
    if not cell.startswith(STDIN_PREFIXES):
        return None
    form = cell.partition(":")[2]
    if form == "empty":
        return "empty", None
    mode, _, path = form.partition(":")
    if mode not in ("pipe", "file") or not path:
        raise SystemExit(f"{row['row_id']}: query cell {cell!r} is not stdin:pipe:PATH, stdin:file:PATH or stdin:empty "
                         "(or the same with stdin-msa:)")
    return mode, ENGINE / path


# A query cell that reads standard input is `stdin:...` (`-query -`) or, for psiblast's alignment,
# `stdin-msa:...` (`-in_msa -`, line PS item PS6); the part after the first colon is the same.
STDIN_PREFIXES = ("stdin:", "stdin-msa:")


def stdin_query_argv(row: dict[str, str]) -> list[str]:
    """The query arguments of a row that reads standard input: `-query -`, or `-in_msa -`."""
    return ["-in_msa", "-"] if row["query"].startswith("stdin-msa:") else ["-query", "-"]


def run_search(command: list[str], row: dict[str, str], **kw) -> subprocess.CompletedProcess:
    """`subprocess.run` of a search with its output captured and the row's standard input (`query_stdin`)."""
    form = query_stdin(row)
    if form is None:
        return subprocess.run(command, capture_output=True, **kw)
    mode, path = form
    if mode == "file":
        with open(path, "rb") as handle:
            return subprocess.run(command, capture_output=True, stdin=handle, **kw)
    return subprocess.run(command, capture_output=True, input=path.read_bytes() if path else b"", **kw)


def search_argv(row: dict[str, str]) -> list[str]:
    """The arguments after the program name (the same for NCBI and LOSAT), the paths of a `cwd=` row relative to
    its run directory (`rebased`), and `/dev/null` by its name on this platform (`NUL` on Windows)."""
    extra = [os.devnull if token == "/dev/null" else token for token in extra_tokens(row)
             if not is_env_token(token) and not is_cwd_token(token)]
    def rebase(path: str) -> str:
        return rebased(path, row)
    query = stdin_query_argv(row) if query_stdin(row) else xinclude.query_argv(rebase(row["query"]), ENGINE)
    return [*subjects_argv(row["db"], rebase), *query, *extra, "-outfmt", row["outfmt"]]


def row_env(row: dict[str, str], base: dict[str, str]) -> dict[str, str]:
    """`base` plus the row's `NAME=VALUE` tokens (`BLASTDB=DIR`: the search path of the taxonomy
    database, DIR relative to LOSAT/; `NCBI=DIR` likewise; both given relative to the run directory of a
    `cwd=` row, `rebased`; `BATCH_SIZE`, `CHUNK_SIZE`, `FMTCFG`, ... as they are)."""
    env = dict(base)
    for token in extra_tokens(row):
        if is_env_token(token):
            name, _, value = token.partition("=")
            env[name] = rebased(value, row) if name in PATH_ENV_NAMES else value
    return env


def clean_env(base: dict[str, str], home: str) -> dict[str, str]:
    """`base` without what changes a result (NCBI*, BLAST*, LOSAT_*, `NCBI_ENV`), HOME and USERPROFILE
    set to the empty directory `home` (`$HOME/.ncbirc` is read by both programs). LOSAT_X_REACH is kept
    (LOSAT/src/utils/xreach.rs): it records LOSAT's switch paths and changes no output."""
    env = {k: v for k, v in base.items()
           if k == "LOSAT_X_REACH"
           or (not k.startswith(("NCBI", "BLAST", "LOSAT_")) and k not in NCBI_ENV)}
    env["HOME"] = env["USERPROFILE"] = home
    return env


# NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_usage_report.cpp:195-220 (the
# report's parameters, sent to NCBI's server when the application ends unless BLAST_USAGE_REPORT, in the
# environment or the registry, is a false value)
NCBI_RUN_ENV = {"BLAST_USAGE_REPORT": "false"}


def ncbi_env(base: dict[str, str]) -> dict[str, str]:
    """The environment of every run of the harness, NCBI's (`freeze`) and LOSAT's (`check`): `base`, the
    cleaned environment, with BLAST_USAGE_REPORT=false, so that NCBI BLAST+ 2.17.0 does not send the run's
    parameters to NCBI at exit. The variable changes what NCBI BLAST+ reads (no second read of `.ncbirc` for the
    report), and LOSAT reads as NCBI does, so LOSAT runs with it too: a row compares two runs of one environment.
    A row cannot set it (it is not one of `ENV_NAMES`)."""
    return {**base, **NCBI_RUN_ENV}


def sha256(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def is_sam_outfmt(outfmt: str) -> bool:
    """Whether `outfmt` (the `-outfmt` argument, a spec included) asks for SAM (17)."""
    return outfmt.split()[:1] == ["17"]


# The @PG line's start before its CL tag: NCBI's version (frozen bytes) or LOSAT's (LOSAT's output and
# NCBI's bytes in LOSAT's words, `losat_wording`).
_SAM_PGS = tuple(b"\n@PG\tID:0\tVN:" + version for version in (losat_wording.NCBI_VERSION, losat_wording.LOSAT_VERSION))
# The @PG line's PN tag, which ends its CL tag: the search's program (blastn, or tblastx where BLASTN's application runs a
# TBLASTX search strategy, -import_search_strategy).
_SAM_PN = re.compile(rb"\tPN:[a-z]+\n")


def strip_sam_cl(data: bytes) -> bytes:
    """The SAM document without the CL tag of its @PG line: the bytes from the `\tCL:` that follows
    `\n@PG\tID:0\tVN:2.17.0+` (NCBI's) or `\n@PG\tID:0\tVN:LOSAT 0.2.0` (LOSAT's) up to, not including,
    the first following `\tPN:<program>\n` (`blastn`, or `tblastx` for a TBLASTX search strategy run by BLASTN's
    application); the PN tag itself is compared.

    The one rule that the SAM (outfmt 17) rows of every fixture compare with, on the frozen NCBI bytes (as
    frozen, or in LOSAT's words) and on LOSAT's (DECISIONS 7 of the outfmt line): LOSAT writes its own command
    line (its program path, the `blastn` sub-command word and the arguments a harness adds, such as
    `-num_threads N`) where NCBI writes its argv. Every other byte must be equal. A document without the tag
    (no command line) is returned as it is."""
    for pg in _SAM_PGS:
        head = data.find(pg + b"\tCL:")
        if head >= 0:
            break
    else:
        return data
    start = head + len(pg)
    end = _SAM_PN.search(data, start + len(b"\tCL:"))
    return data if end is None else data[:start] + data[end.start():]


def frozen_stdout(row: dict[str, str], stdout: bytes) -> bytes:
    """The stdout that `freeze` writes for `row`: NCBI's, except a SAM document (outfmt 17) whose bytes differ
    from the frozen file's only in the CL tag of its @PG line, which keeps the frozen bytes. NCBI writes its
    argv[0] in that tag, the path of the NCBI build that ran (the oracle, Bioconda's, ws's). Without this rule
    a freeze with another build of the same NCBI release would rewrite the file and its sha256 and byte cells
    although the search output is the same by the rule that `check` (and set D's `run_oracle.py`) compares
    with, and a freeze of the candidate would leave `git status` dirty."""
    path = FROZEN / f"{row['row_id']}.out"
    if not path.is_file() or not is_sam_outfmt(row["outfmt"]):
        return stdout
    frozen = path.read_bytes()
    return frozen if strip_sam_cl(frozen) == strip_sam_cl(stdout) else stdout


def refuse_signal(row: dict[str, str], returncode: int) -> None:
    """Stops `freeze` before it writes any file of `row` when NCBI ended its run by a signal (`returncode` < 0, a
    crash). How much of its report NCBI writes before the crash depends on its heap and the environment (the same
    official 2.17.0 binary wrote 349 bytes of db.x2g.bx.of.p0127.nd0.1 when it was frozen and 17 in later runs),
    so the run's stdout is no expectation: such a row takes its stdout from a near row that NCBI runs to its end
    (`near_row`), or has empty stdout cells where LOSAT writes nothing before it refuses."""
    if returncode < 0:
        raise SystemExit(f"{row['row_id']}: NCBI ended its run by signal {-returncode}; a row whose NCBI run "
                         "crashes takes its stdout from a near row that NCBI runs to its end ('ncbi-near: ROW_ID' "
                         "or 'ncbi-near: ROW_ID first N bytes' in covers)")


def first_difference(expected: bytes, actual: bytes) -> str:
    for number, (left, right) in enumerate(zip(expected.split(b"\n"), actual.split(b"\n")), 1):
        if left != right:
            return f"line {number}: expected {left[:100]!r}, got {right[:100]!r}"
    return f"lengths differ: expected {len(expected)} bytes, got {len(actual)}"


def expected_text(row: dict[str, str], library: bool = False) -> str:
    """The text a `losat-rejection` row's stderr must contain: the covers cell's `expect: ` text, or in the
    library's run its `library-expect: ` text where the cell has one. The library checks an argv before it
    knows the inputs (`api::validate`), so a row whose command line's refusal comes from an input's word
    (NCBI's exclusion of `-phi_pattern` by `-in_msa`, line RG item K4i-2b) has the library's message of
    the argv alone, which is the command line's message of that argv with a query of records."""
    texts = {match[1]: match[2] for match in reversed(list(EXPECT_TEXT.finditer(row["covers"])))}
    if "" not in texts:
        raise SystemExit(f"{row['row_id']}: the covers cell has no 'expect: ' text")
    return texts["library-"] if library and "library-" in texts else texts[""]


# The first `expect: ` and `library-expect: ` texts of a covers cell, each to a ` | ` or the end of the cell.
EXPECT_TEXT = re.compile(r"(?<![\w-])(library-|)expect: (.*?)(?= \| |$)")


def near_row(row: dict[str, str]) -> tuple[str, int | None] | None:
    """The `ncbi` row whose frozen NCBI run of a near input is the expectation of `row` and the number of its first
    stdout bytes that are the expectation: (ROW_ID, None) for `ncbi-near: ROW_ID` in the covers cell (all of them),
    (ROW_ID, N) for `ncbi-near: ROW_ID first N bytes` (each up to a ` | ` or the end of the cell); None without the
    marker (the row's own frozen files)."""
    _, marker, rest = row["covers"].partition("ncbi-near: ")
    if not marker:
        return None
    words = rest.split(" | ")[0].split()
    if len(words) == 1:
        return words[0], None
    if len(words) == 4 and words[1] == "first" and words[2].isdecimal() and words[3] == "bytes":
        return words[0], int(words[2])
    raise SystemExit(f"{row.get('row_id')}: 'ncbi-near: {rest.split(' | ')[0]}' is neither "
                     "'ncbi-near: ROW_ID' nor 'ncbi-near: ROW_ID first N bytes'")


def own_cut(row: dict[str, str]) -> int | None:
    """The N of a ` | ncbi-first: N bytes` part of the covers cell: a rejection row whose stdout is the first N bytes
    of NCBI's run of its own command (the bytes before a value that NCBI leaves undetermined, the prolog before the
    batch that LOSAT refuses, or the reports of the query batches before it); None without it."""
    for part in row["covers"].split(" | ")[1:]:
        words = part.split()
        if words[:1] != ["ncbi-first:"]:
            continue
        if len(words) == 3 and words[1].isdecimal() and words[2] == "bytes":
            return int(words[1])
        raise SystemExit(f"{row.get('row_id')}: '{part.strip()}' is not 'ncbi-first: N bytes'")
    return None


def mem_gib(row: dict[str, str]) -> int | None:
    """The N of a ` | mem: N GiB` part of the covers cell: a row whose run takes about N GiB at most, which every
    runner runs after the other rows and one at a time (the module's docstring); None without it. A part whose first
    word starts with "mem" in any case and is not exactly that form stops the tool: a mistyped marker would run its
    row in the parallel phase."""
    for part in row["covers"].split(" | ")[1:]:
        words = part.split()
        if not words or not words[0].lower().startswith("mem"):
            continue
        if len(words) == 3 and words[0] == "mem:" and words[1].isdecimal() and int(words[1]) > 0 and words[2] == "GiB":
            return int(words[1])
        raise SystemExit(f"{row.get('row_id')}: '{part.strip()}' is not 'mem: N GiB'")
    return None


def near_row_id(row: dict[str, str]) -> str | None:
    """The ROW_ID of `near_row`, or None."""
    near = near_row(row)
    return near[0] if near else None


def near_cut(row: dict[str, str]) -> int | None:
    """The N of `ncbi-near: ROW_ID first N bytes` (`near_row`), or None: all the bytes, or no near row."""
    near = near_row(row)
    return near[1] if near else None


# What starts NCBI's report of the exception at which it stops (`ncbi_stderr`): a C++ exception's, or the
# application's report of an engine exception (`CATCH_ALL`'s `CBlastException` clause, exit 3, as cited at
# `cli::NativeError`).
EXCEPTION_REPORTS = (b"Error: NCBI C++ Exception:", b"BLAST engine error: ")


def exception_report_at(stderr: bytes) -> int:
    """Where NCBI's first report of the exception at which it stops starts in its stderr (`EXCEPTION_REPORTS`),
    or -1 where it has none."""
    return min((at for at in (stderr.find(report) for report in EXCEPTION_REPORTS) if at >= 0), default=-1)


def ncbi_stderr(row: dict[str, str]) -> bool:
    """Whether a `losat-rejection` row's stderr before its refusal is NCBI's up to its exception report (a
    ` | ncbi-stderr` part of its covers cell), frozen as <row_id>.err."""
    return any(part.strip() == "ncbi-stderr" for part in row["covers"].split(" | ")[1:])


# LOSAT's end of a run whose report it failed to write, where NCBI's ends with exit status 0
# (`cli::NativeError::write_failure`, Owner decision RGCUT-1, 2026-12-04).
WRITE_FAILURE = (6, b"BLAST failed to write output\n")

# LOSAT's end of a run that the object manager cut at the failed write of an object's text after it failed the main
# thread's diagnostic stream (`objmgr::annot_index::End::FailedWrite`), where NCBI's ends with exit status 0 and
# nothing more: the failed stream writes the line feed of LOSAT's text (`cli::catch_all_text`; RGCUT-1).
MUTED_WRITE_FAILURE = (6, b"\n")


# The end of the messages of an error archive (`-outfmt 11`) and of the archive, and an empty message before it.
ARCHIVE_MESSAGES_END = b"    }\n  }\n}\n"
EMPTY_ARCHIVE_MESSAGE = b"    },\n    {\n      code 2,\n      message \"\"\n"


def with_empty_archive_message(stdout: bytes) -> bytes:
    """`stdout` (NCBI's) of a row without a device that LOSAT ends as a failed write (`MUTED_WRITE_FAILURE`): an error
    archive at its end, of the messages that NCBI's run saved, gains the empty message of LOSAT's line feed, as the
    line feed of NCBI's `CATCH_ALL` saves one after the stream failed (`report::archive::error_lines`); other bytes stay
    as they are."""
    if b"Blast4-archive ::= {" in stdout and stdout.endswith(ARCHIVE_MESSAGES_END):
        return stdout[:-len(ARCHIVE_MESSAGES_END)] + EMPTY_ARCHIVE_MESSAGE + ARCHIVE_MESSAGES_END
    return stdout


def losat_write_failure(row: dict[str, str]) -> bool:
    """Whether LOSAT's run of `row` ends with exit status 6 where NCBI's ends with exit status 0 (a
    ` | losat-write-failure` part of its covers cell; the module's docstring, RGCUT-1): after NCBI's stderr, "BLAST
    failed to write output" of a device row (`WRITE_FAILURE`), the line feed of a row without a device, whose failed
    stream is NCBI's diagnostic stream (`MUTED_WRITE_FAILURE`)."""
    return any(part.strip() == "losat-write-failure" for part in row["covers"].split(" | ")[1:])


def losat_file_write_failure(row: dict[str, str]) -> bool:
    """Whether LOSAT's run of `row`, a row without a device, ends with exit status 6 where NCBI's ends with exit
    status 0 after its post of a PSSM file that it failed to write (a ` | losat-file-write-failure` part of its covers
    cell; the module's docstring, RGCUT-1): "BLAST failed to write output" after NCBI's stderr (`WRITE_FAILURE`), in
    the command line's run and the library's."""
    return any(part.strip() == "losat-file-write-failure" for part in row["covers"].split(" | ")[1:])


# The paths of NCBI's messages that its code writes with the separator of the platform: a file under the run directory
# or the database's directory, the file of an RPS-BLAST message, and the name of a database that is not found.
_PLATFORM_PATH = re.compile(rb"(\{cwd\}|\{db_dir\}|RPS-BLAST (?:database|auxiliary) file: |database \[)([\w./-]*)")
# The database of NCBI's message about a missing .freq: `rps_dbname`, given by the run's argument or a volume's path.
_NO_FREQ_DB = re.compile(rb"(?<![\w./}-])[\w./-]+(?=\s+contains no frequency ratios)|(?<=searching against )[\w./-]+")
_SEARCH_PATH = re.compile(rb"search path \[[^\]\n]*\]")


# NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbcommon.cpp:270-303
# NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbcommon.cpp:140-181
# NCBI reference (598d8ae6): c++/src/algo/blast/api/rps_aux.cpp:598-602
def windows_text(text: bytes, list_paths: dict[bytes, bytes], argv: list[str]) -> bytes:
    """`text`, NCBI's bytes frozen on Linux with the tokens `{cwd}` and `{db_dir}`, as NCBI's code writes it on
    Windows: the paths of `_PLATFORM_PATH` with `\\` (`SeqDB_ConvertOSPath`), the directories of a search path
    separated by `;` (`s_GetPathSplitter`), and the quoted paths `list_paths` (`alias_list_paths`). The rules of
    `tests/ncbi_windows_paths.rs`. The database of `_NO_FREQ_DB` keeps its `/` when it is an argument of the run
    (`argv`), which NCBI writes as it is given, and not when it is the path of a volume that NCBI found."""
    given = {argument.encode() for argument in argv}
    text = _NO_FREQ_DB.sub(lambda found: found[0] if found[0].rstrip(b".") in given
                           else found[0].replace(b"/", b"\\"), text)
    text = _PLATFORM_PATH.sub(lambda found: found[1] + found[2].replace(b"/", b"\\"), text)
    text = _SEARCH_PATH.sub(lambda found: found[0].replace(b":", b";"), text)
    for linux, windows in list_paths.items():
        text = text.replace(linux, windows)
    return text


# NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbalias.cpp:1963-2090
# NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbalias.cpp:755-876
# NCBI reference (598d8ae6): c++/src/corelib/ncbifile.cpp:5735-5756
def alias_list_paths(row: dict[str, str], db_dir: Path | None) -> dict[bytes, bytes]:
    """The quoted path of each list file that an alias file of `row`'s database names with a leading `/`, as NCBI
    writes it on Linux (`'/x/y'`), with its text on Windows, where such a path is not absolute
    (`SeqDB_CombinePath`): the alias file's directory (for an `OIDLIST`, which NCBI does not find there, the one of
    the first volume that the file itself lists, `m_VolNames`, if it lists one and not alias files alone) joined
    to the value as the file has it, every `\\` as `/`: `CMemoryFileMap` writes the name so before it throws "To be
    memory mapped the file must exist" (NCBI's win64 programs write it so for each of these rows). `db_dir` is the
    directory of an RPS row's files."""
    if (rps := rps_cell(row["db"])) is not None:
        names = [db_dir / rps[3]] if rps[3] is not None else []
    elif row["db"].startswith("subject:"):
        names = []
    else:
        names = [ENGINE / name for name in row["db"].split(" ") if name]
    paths = {}
    for file in (Path(f"{name}{extension}") for name in names for extension in (".pal", ".nal")):
        if not file.is_file():
            continue
        keys = dict(line.split(maxsplit=1) for line in file.read_text(encoding="utf-8").splitlines()
                    if len(line.split(maxsplit=1)) == 2)
        for key in ("OIDLIST", "GILIST", "TILIST", "SEQIDLIST", "TAXIDLIST"):
            if keys.get(key, "").startswith("/"):
                value = keys[key].strip()
                volumes = [file.parent / name for name in keys["DBLIST"].split()
                           if name == file.stem or not Path(f"{file.parent / name}{file.suffix}").is_file()]
                beside = volumes[0] if key == "OIDLIST" and volumes else file
                directory = os.path.dirname(os.path.normpath(beside))
                paths[f"'{value}'".encode()] = f"'{directory}/{value}'".replace("\\", "/").encode()
    return paths


# What NCBI's application registry writes when it cannot read `.ncbirc`.
NCBI_REGISTRY_POST = b"(110.6) CNcbiRegistry: Syntax error in system-wide configuration file: "


# NCBI reference (598d8ae6): c++/src/corelib/ncbireg.cpp:1634-1664
# NCBI reference (598d8ae6): c++/include/corelib/metareg.hpp:64-69
# NCBI reference (598d8ae6): c++/src/corelib/metareg.cpp:284-304
# NCBI reference (598d8ae6): c++/src/algo/blast/format/blastfmtutil.cpp:98
def windows_cannot(row: dict[str, str]) -> bool:
    """Whether NCBI's frozen run of `row` did what Windows cannot do: it opened a directory as a file (a run directory
    whose `.ncbirc` is a directory, a `pssm:` query that is one), or its application's registry read `.ncbirc`
    (`NCBI_REGISTRY_POST` in its standard error; on Windows that registry's file is `ncbi.ini`, and only the
    formatter reads `.ncbirc`). NCBI's win64 programs give the frozen bytes for none of these rows (2.17.0,
    2026-12-27): with a directory `.ncbirc` they report no error, the directory of the `pssm:` query is "File is not
    accessible", and `NCBI_REGISTRY_POST` is not written."""
    if (row_cwd(row) / ".ncbirc").is_dir():
        return True
    if row["query"].startswith("pssm:") and (ENGINE / row["query"].removeprefix("pssm:")).is_dir():
        return True
    return bool(row["stderr_sha256"]) and row["kind"] == "ncbi" \
        and NCBI_REGISTRY_POST in (FROZEN / f"{frozen_id(row)}.err").read_bytes()


def losat_end(row: dict[str, str], rc: int, out: bytes, err: bytes) -> tuple[int, bytes, bytes, str | None]:
    """The exit status, stdout and stderr that LOSAT's run of `row` must have, from NCBI's (`rc`, and `out` and
    `err` in LOSAT's words), and a problem of the row: a failed write where NCBI's run ends with exit status 0 ends
    LOSAT's with exit status 6 and its text after NCBI's stderr (`losat_write_failure`, `losat_file_write_failure`,
    RGCUT-1); the bytes that reached the device or the report stay NCBI's. A flagged row whose NCBI exit status is
    not 0 is a problem."""
    file_failure = losat_file_write_failure(row)
    if not (losat_write_failure(row) or file_failure):
        return rc, out, err, None
    if rc != 0:
        flag = "losat-file-write-failure" if file_failure else "losat-write-failure"
        return rc, out, err, f"{flag}, but NCBI's exit status is {rc}, not 0"
    if device_mode(row) or file_failure:
        rc, text = WRITE_FAILURE
        return rc, out, err + text, None
    rc, text = MUTED_WRITE_FAILURE
    return rc, with_empty_archive_message(out), err + text, None


def changed_input(row: dict[str, str]) -> str | None:
    """The TEXT of a ` | ncbi-changed: TEXT` part of the covers cell (up to the next ` | `), or None without one: the
    frozen bytes are NCBI's run of the row after the change of its inputs, or with the difference, that TEXT names
    (README.md of the manifest). `freeze` keeps such a row as it is, since NCBI's run of the row writes other bytes."""
    for part in row["covers"].split(" | ")[1:]:
        name, _, text = part.strip().partition(" ")
        if name == "ncbi-changed:":
            if text.strip():
                return text.strip()
            raise SystemExit(f"{row.get('row_id')}: 'ncbi-changed:' names no change")
    return None


def under_valgrind(row: dict[str, str]) -> bool:
    """Whether the frozen bytes of `row` are NCBI's run under valgrind (a ` | ncbi-valgrind` part of its covers
    cell): rows where NCBI's native run reads past its buffers or uses uninitialised memory (the module's docstring,
    `ncbi-valgrind`)."""
    return any(part.strip() == "ncbi-valgrind" for part in row["covers"].split(" | ")[1:])


def valgrind_messages(stderr: bytes) -> bool:
    """Whether `stderr` holds valgrind's own lines (`==PID== ...`): `freeze` refuses to freeze them as NCBI's
    stderr (the `--valgrind` command needs a `--log-file`)."""
    return re.search(rb"^==\d+==", stderr, re.MULTILINE) is not None


def refuse_valgrind_messages(row: dict[str, str], stderr: bytes) -> None:
    """Stops `freeze` before it writes any file of an `ncbi-valgrind` row whose NCBI stderr holds valgrind's lines."""
    if under_valgrind(row) and valgrind_messages(stderr):
        raise SystemExit(f"{row['row_id']}: valgrind's messages in NCBI's stderr; give --valgrind a --log-file")


def frozen_id(row: dict[str, str]) -> str:
    """The row id that names the frozen files of `row`'s expectation (`near_row_id`, else its own)."""
    return near_row_id(row) or row["row_id"]


def online_cpus() -> int:
    """The online CPUs. NCBI 2.17.0 runs min(`-num_threads`, online CPUs) threads (NCBI reference (598d8ae6):
    c++/src/algo/blast/blastinput/blast_args.cpp:3205-3222; the count of online CPUs:
    c++/src/corelib/ncbi_system.cpp:598-638), and so does LOSAT."""
    try:
        return max(1, os.sysconf("SC_NPROCESSORS_ONLN"))
    except (AttributeError, OSError, ValueError):
        return os.cpu_count() or 1


@functools.cache
def thread_dirs(frozen: Path) -> dict[int, Path]:
    """The directories of the N-thread freezes (`freeze_threads`) under `frozen` (FROZEN, read when it is called, so
    that a test's own FROZEN has its own entry) by N > 1; `freeze_threads` clears the cache when it writes."""
    if not frozen.is_dir():
        return {}
    found = {}
    for path in frozen.iterdir():
        match = THREADS_DIR.fullmatch(path.name)
        if match and int(match.group(1)) > 1 and path.is_dir():
            found[int(match.group(1))] = path
    return found


def thread_counts(row_id: str) -> list[int]:
    """The thread counts N > 1 at which `row_id` has an N-thread freeze."""
    return sorted(n for n, directory in thread_dirs(FROZEN).items() if (directory / f"{row_id}.rc").exists())


def read_threads_freeze(row_id: str, threads: int) -> tuple[int, bytes, bytes]:
    """The exit status, stdout and stderr of the `threads`-thread freeze of `row_id`."""
    directory = thread_dirs(FROZEN)[threads]
    err = directory / f"{row_id}.err"
    return (int((directory / f"{row_id}.rc").read_text()), (directory / f"{row_id}.out").read_bytes(),
            err.read_bytes() if err.exists() else b"")


def expected_stdout(row: dict[str, str]) -> bytes:
    """The frozen stdout that a `losat-rejection` row with stdout cells expects: the `.out` of `frozen_id`, its first N
    bytes for `ncbi-near: ROW_ID first N bytes` (`near_cut`); empty where the file does not exist. Of a row with side
    files (`xinclude.wants_files`) the master file."""
    path = FROZEN / f"{frozen_id(row)}.out"
    return path.read_bytes()[:near_cut(row)] if path.exists() else b""


def rejection_side_problems(row: dict[str, str], written, first_diff) -> list[str]:
    """What differs in the files of a `losat-rejection` row of outfmt 13 or 14 with side files (`xinclude.wants_files`;
    line DBID rf-2, rf-1 review 1 L3) from its near row's (`ncbi-near: ROW_ID first N bytes`): the master, its first N
    bytes (none where NCBI writes its list of the side files after the last batch, which LOSAT refuses), and every side
    file that the near row froze, each the report of a query batch before the refused one. Both in LOSAT's words."""
    near = near_row_id(row)
    if near is None:
        return ["a rejection row with side files takes them from an ncbi-near row"]
    names = sorted(FROZEN.glob(f"{near}.out_*"), key=lambda path: int(path.name.removeprefix(f"{near}.out_").split(".")[0]))
    sides = [losat_wording.losat_output_bytes(path.read_bytes()) for path in names]
    problems = [f"stdout is not empty ({len(written.run.stdout)} bytes)"] if written.run.stdout else []
    if ",".join(sha256(path.read_bytes()) for path in names) != row.get("side_sha256", ""):
        problems.append(f"side_sha256 is not the frozen side files of {near}")
    master = losat_wording.losat_output_bytes(expected_stdout(row))
    if written.master is None or written.master != master:
        problems.append("master " + ("missing" if written.master is None else first_diff(master, written.master)))
    if len(written.sides) != len(sides):
        problems.append(f"{len(written.sides)} side files, expected {len(sides)}")
    problems += [f"side file {n} " + first_diff(want, got)
                 for n, (want, got) in enumerate(zip(sides, written.sides), 1) if want != got]
    return problems + ([f"unexpected files {written.stray}"] if written.stray else [])


# Copy rows (`ncbi-copies:`): NCBI's run on a query file in which each query is followed by a copy of itself, cut to
# the reports of the original queries.
COPY_PREFIX = "COPY"
COPY_OUTFMTS = ("0", "5", "6", "7")
# NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input_aux.cpp:86-88, 135-137
BLASTP_BATCH_SIZE = 10000
# A full hit list does not limit a copy row. The composition-based redo ends the remaining matches early only while
# the heap of every query of the batch is full (below), and it takes the matches in the order of their queries
# (blast_hspstream.c:289-319), so the heaps of the queries after the one in work are still empty: in the oracle run no
# match of an original query is ended early, only the copy's can be (the batch's last query), and its report is cut
# out. LOSAT ends no match early with unified P-values (`BlastCompoHeap::without_early_end`).
# NCBI reference (598d8ae6): c++/src/algo/blast/composition_adjustment/redo_alignment.c:1565-1566, 1575-1577
# The query chunks of a BLASTP batch: CHUNK_SIZE (else 10000) and OVERLAP_CHUNK_SIZE (else 100) residues.
# NCBI reference (598d8ae6): c++/src/algo/blast/api/local_blast.cpp:59-61, 91-93
# NCBI reference (598d8ae6): c++/src/algo/blast/api/split_query_aux_priv.cpp:53-57
BLASTP_CHUNK_SIZE = 10000
QUERY_CHUNK_OVERLAP = 100
# The variables that a copy row's oracle run may set in place of the row's own: only those that place the queries in
# batches and chunks (another variable would give the oracle conditions that the row's LOSAT run does not have).
COPY_ENV_NAMES = ("BATCH_SIZE", "CHUNK_SIZE", "OVERLAP_CHUNK_SIZE")


def copies_cell(row: dict[str, str]) -> tuple[str, dict[str, str]] | None:
    """The oracle query file of a copy row (`ncbi-copies: PATH [NAME=VALUE ...]` in its covers cell, up to a ` | `
    or the end; PATH relative to LOSAT/) and the variables of the oracle run that replace the row's own; None for
    another row."""
    _, marker, rest = row["covers"].partition("ncbi-copies: ")
    if not marker:
        return None
    words = rest.split(" | ")[0].split()
    if not words or not all(is_env_token(word) and word.split("=", 1)[0] in COPY_ENV_NAMES for word in words[1:]):
        raise SystemExit(f"{row['row_id']}: ncbi-copies takes a path and NAME=VALUE words of {', '.join(COPY_ENV_NAMES)}")
    return words[0], dict(word.split("=", 1) for word in words[1:])


def fasta_records(path: Path) -> list[tuple[str, str]]:
    """The records of a FASTA file: each defline without its `>`, and its residues without white space."""
    records: list[tuple[str, str]] = []
    for line in path.read_text(encoding="utf-8").splitlines():
        if line.startswith(">"):
            records.append((line[1:], ""))
        elif line.strip():
            if not records:
                raise SystemExit(f"{path}: letters before the first defline")
            records[-1] = (records[-1][0], records[-1][1] + "".join(line.split()))
    return records


def record_id(defline: str) -> str:
    """The id of a record: the first word of its defline."""
    return (defline.split() or [""])[0]


def is_copy(name: str | bytes) -> bool:
    """Whether a query id (or a line that starts with it) is a copy's: it starts with `COPY`."""
    return name.startswith(COPY_PREFIX.encode() if isinstance(name, bytes) else COPY_PREFIX)


def query_batches(lengths: list[int], batch_size: int) -> list[list[int]]:
    """NCBI's query batches of a query file (the indexes of its queries): a batch takes queries while the sum of
    their lengths is below `batch_size`; the query that brings it to `batch_size` or more is the batch's last.

    NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input.cpp:140, 163, 170
            """
    batches: list[list[int]] = []
    current: list[int] = []
    size = 0
    for index, length in enumerate(lengths):
        current.append(index)
        size += length
        if size >= batch_size:
            batches.append(current)
            current, size = [], 0
    return batches + [current] if current else batches


def batch_size(env: dict[str, str]) -> int:
    """BLASTP's query batch size in an environment: BATCH_SIZE, else 10000."""
    return int(env.get("BATCH_SIZE", BLASTP_BATCH_SIZE))


def query_chunks(length: int, env: dict[str, str]) -> int:
    """The number of chunks in which NCBI searches a BLASTP query batch of `length` residues in an environment:
    `length` // (CHUNK_SIZE - OVERLAP_CHUNK_SIZE) when CHUNK_SIZE is the larger (each a blank value or none: 10000,
    100), and 1 when that is 1 or less (19,799 residues and fewer by default).

    NCBI reference (598d8ae6): c++/src/algo/blast/api/split_query_aux_priv.cpp:124-131

           """
    chunk, overlap = (int(env.get(name, "").strip() or default) for name, default in
                      (("CHUNK_SIZE", BLASTP_CHUNK_SIZE), ("OVERLAP_CHUNK_SIZE", QUERY_CHUNK_OVERLAP)))
    return max(length // (chunk - overlap) if chunk > overlap else 0, 1)


def copy_oracle_problems(row: dict[str, str]) -> list[str]:
    """Why the oracle file of a copy row cannot stand for its query file (an empty list when it can): the row is a
    BLASTP `ncbi` row of outfmt 0, 5, 6 or 7 with the default fields and a query file of its own; no query id of the
    row starts with `COPY`; the oracle's records without the copies are the row's records (deflines and residues);
    each original query is followed by one copy, which has a new id and its residues; each batch of the oracle run
    (its BATCH_SIZE: the row's, replaced by the cell's words) ends with a copy and without its copies is a batch of
    LOSAT's run; each batch of both runs is searched in one chunk (`query_chunks`, with the run's
    CHUNK_SIZE and OVERLAP_CHUNK_SIZE). The lengths are the residues of
    the FASTA records (`fasta_records`), which are NCBI's lengths for plain FASTA files of letters only."""
    oracle_path, words = copies_cell(row)
    problems = []
    if row["program"] != "blastp" or row["kind"] != "ncbi":
        problems.append("a copy row is a blastp ncbi row")
    if row["outfmt"] not in COPY_OUTFMTS:
        problems.append(f"outfmt {row['outfmt']!r} has no cut rule (0, 5, 6 or 7 with the default fields)")
    if near_row_id(row) or under_valgrind(row) or xinclude.wants_files(row) or xinclude.wants_pssm(row):
        problems.append("a copy row is not ncbi-near, ncbi-valgrind or a row with files")
    if row["query"].startswith(("stdin:", "pssm:", "pssm-gz:")):
        return problems + ["a copy row reads its query from a FASTA file"]
    originals = fasta_records(ENGINE / row["query"])
    oracle = fasta_records(ENGINE / oracle_path)
    if any(is_copy(record_id(defline)) for defline, _ in originals):
        problems.append(f"a query id of {row['query']} starts with {COPY_PREFIX}")
    copies = [index for index, (defline, _) in enumerate(oracle) if is_copy(record_id(defline))]
    if [record for record in oracle if not is_copy(record_id(record[0]))] != originals:
        problems.append(f"the queries of {oracle_path} without the copies are not those of {row['query']}")
    if len({record_id(oracle[index][0]) for index in copies}) != len(copies):
        problems.append("two copies have one id")
    for index in copies:
        if index == 0 or index - 1 in copies or oracle[index][1] != oracle[index - 1][1]:
            problems.append(f"the copy {record_id(oracle[index][0])} does not follow a query with its residues")
    for index, (defline, _) in enumerate(oracle):
        if index not in copies and index + 1 not in copies:
            problems.append(f"no copy follows the query {record_id(defline)}")
    original_index = {index: number for number, index in
                      enumerate(index for index in range(len(oracle)) if index not in copies)}
    env = row_env(row, {})
    own = query_batches([len(residues) for _, residues in originals], batch_size(env))
    batches = query_batches([len(residues) for _, residues in oracle], batch_size({**env, **words}))
    for batch in batches:
        if batch[-1] not in copies:
            problems.append(f"the oracle batch of queries {batch} does not end with a copy")
    if [[original_index[index] for index in batch if index not in copies] for batch in batches] != own:
        problems.append(f"the oracle batches without the copies are not LOSAT's batches {own}")
    for run, records, run_batches, run_env in (("oracle", oracle, batches, {**env, **words}),
                                               ("LOSAT", originals, own, env)):
        for batch in run_batches:
            length = sum(len(records[index][1]) for index in batch)
            if query_chunks(length, run_env) > 1:
                problems.append(f"the {run} batch of queries {batch} ({length} residues) is searched in "
                                f"{query_chunks(length, run_env)} chunks; a copy row's batches are searched in one")
    return problems


def copy_count(row: dict[str, str]) -> int:
    """The number of copies in a copy row's oracle file."""
    return sum(is_copy(record_id(defline)) for defline, _ in fasta_records(ENGINE / copies_cell(row)[0]))


def output_lines(data: bytes) -> list[bytes]:
    """The lines of an output, each with its newline (the last without one when the output does not end with it)."""
    parts = data.split(b"\n")
    return [part + b"\n" for part in parts[:-1]] + ([parts[-1]] if parts[-1] else [])


_PROCESSED = re.compile(rb"# BLAST processed (\d+) queries\n")
_QUERY_DEF = b"  <Iteration_query-def>"


def outfmt7_blocks(lines: list[bytes]) -> list[list[bytes]]:
    """The query blocks of an outfmt 7 document (each from its program line, the document's first line, to the next
    one), without the final line `# BLAST processed N queries`, whose N must be their number."""
    final = _PROCESSED.fullmatch(lines[-1]) if lines else None
    if final is None:
        raise ValueError("outfmt 7 without its final line '# BLAST processed N queries'")
    starts = [index for index, line in enumerate(lines[:-1]) if line == lines[0]]
    blocks = [lines[start:end] for start, end in zip(starts, starts[1:] + [len(lines) - 1])]
    if int(final.group(1)) != len(blocks) or any(not block[1:2] or not block[1].startswith(b"# Query: ")
                                                 for block in blocks):
        raise ValueError(f"outfmt 7: {len(blocks)} blocks with a '# Query: ' line, final line {lines[-1]!r}")
    return blocks


def outfmt0_reports(lines: list[bytes]) -> list[tuple[int, int]]:
    """The line ranges of the query reports of an outfmt 0 document: each from its `Query= ` line to the next one
    or, for the last, to the document's final `  Database: ` block."""
    starts = [index for index, line in enumerate(lines) if line.startswith(b"Query= ")]
    footers = [index for index, line in enumerate(lines) if line.startswith(b"  Database: ")]
    if not starts or not footers or footers[-1] < starts[-1]:
        raise ValueError("outfmt 0 without 'Query= ' lines before a final '  Database: ' block")
    return list(zip(starts, starts[1:] + [footers[-1]]))


def outfmt5_iterations(lines: list[bytes]) -> list[tuple[int, int]]:
    """The line ranges of the `<Iteration>` elements of an outfmt 5 document, each with its end line."""
    starts = [index for index, line in enumerate(lines) if line == b"<Iteration>\n"]
    ends = [index + 1 for index, line in enumerate(lines) if line == b"</Iteration>\n"]
    if not starts or len(starts) != len(ends) or any(not start < end for start, end in zip(starts, ends)):
        raise ValueError("outfmt 5 without whole <Iteration> elements")
    return list(zip(starts, ends))


def iteration_is_copy(lines: list[bytes]) -> bool:
    """Whether an outfmt 5 `<Iteration>` element (its lines) is a copy's: its `<Iteration_query-def>` starts with
    `COPY` (an element without one is refused)."""
    names = [line[len(_QUERY_DEF):] for line in lines if line.startswith(_QUERY_DEF)]
    if len(names) != 1:
        raise ValueError("an outfmt 5 <Iteration> without one <Iteration_query-def>")
    return is_copy(names[0])


_MESSAGE = b"  <Iteration_message>"
_ITERATION_NUMBERS = re.compile(rb"(  <Iteration_(?:iter-num>|query-ID>Query_))(\d+)(</Iteration_(?:iter-num|query-ID)>\n)")


def numbered_iteration(lines: list[bytes], number: int) -> list[bytes]:
    """An outfmt 5 `<Iteration>` element (its lines) as the iteration `number` of its document: the numbers of its
    `<Iteration_iter-num>` and of its `<Iteration_query-ID>` (`Query_N`), which must both be there and equal, and each
    `Query_N` of its `<Iteration_message>` (a warning of the query). ValueError where another `Query_M` stands in the
    message, or `Query_N` in any other line."""
    found = [match for match in map(_ITERATION_NUMBERS.fullmatch, lines) if match is not None]
    if len(found) != 2 or found[0].group(2) != found[1].group(2):
        raise ValueError("an outfmt 5 <Iteration> without its number and its query id Query_N")
    old, changed = found[0].group(2), []
    for line in lines:
        if _ITERATION_NUMBERS.fullmatch(line) is not None:
            line = _ITERATION_NUMBERS.sub(rb"\g<1>%d\g<3>" % number, line)
        elif old in (ids := re.findall(rb"\bQuery_(\d+)", line)) or ids and line.startswith(_MESSAGE):
            if not line.startswith(_MESSAGE) or set(ids) != {old}:
                raise ValueError(f"an outfmt 5 <Iteration> names a query where the cut does not count it: {line[:200]!r}")
            line = re.sub(rb"\bQuery_\d+", b"Query_%d" % number, line)
        changed.append(line)
    return changed


def cut_copies(data: bytes, outfmt: str, copies: int) -> bytes:
    """NCBI's whole output `data` of a copy row's oracle run without the reports of its `copies` copies (queries
    whose id starts with `COPY`), by the rule of the output format (`copy_oracle_problems` allows 0, 5, 6 and 7):

    - 6: the lines whose first field starts with `COPY` are left out.
    - 7: each copy's block (`outfmt7_blocks`) is left out, and the final line `# BLAST processed N queries` gets
      the number of the blocks kept.
    - 0: each copy's report (`outfmt0_reports`: its `Query= COPY` line up to the next `Query= ` line or, for the
      last query, up to the final `  Database: ` block) is left out.
    - 5: each copy's `<Iteration>` element is left out, and the elements kept are numbered from 1 again
      (`numbered_iteration`).

    ValueError where the output does not have that shape or another number of copies."""
    lines = output_lines(data)
    if outfmt == "6":
        return b"".join(line for line in lines if not is_copy(line.split(b"\t", 1)[0]))
    if outfmt == "7":
        blocks = outfmt7_blocks(lines)
        kept = [block for block in blocks if not is_copy(block[1][len(b"# Query: "):])]
        if len(blocks) - len(kept) != copies:
            raise ValueError(f"outfmt 7: {len(blocks) - len(kept)} copy blocks for {copies} copies")
        return b"".join(line for block in kept for line in block) + b"# BLAST processed %d queries\n" % len(kept)
    if outfmt == "0":
        dropped = [(start, end) for start, end in outfmt0_reports(lines) if is_copy(lines[start][len(b"Query= "):])]
        if len(dropped) != copies:
            raise ValueError(f"outfmt 0: {len(dropped)} copy reports for {copies} copies")
        return b"".join(line for index, line in enumerate(lines)
                        if not any(start <= index < end for start, end in dropped))
    if outfmt == "5":
        iterations = outfmt5_iterations(lines)
        flags = [iteration_is_copy(lines[start:end]) for start, end in iterations]
        if sum(flags) != copies:
            raise ValueError(f"outfmt 5: {sum(flags)} copy iterations for {copies} copies")
        kept = [span for span, copy in zip(iterations, flags) if not copy]
        numbered = [line for number, (start, end) in enumerate(kept, 1)
                    for line in numbered_iteration(lines[start:end], number)]
        return b"".join(lines[:iterations[0][0]] + numbered + lines[iterations[-1][1]:])
    raise ValueError(f"no cut rule for outfmt {outfmt!r}")


_QUERY_WARNING = re.compile(rb"(Warning: \[blastp\] Query_)(\d+)( .*\n)")


def cut_copies_stderr(data: bytes) -> bytes:
    """NCBI's standard error of a copy row's oracle run without the copies' warnings (each even query, as
    `copy_oracle_problems` asks: `Warning: [blastp] Query_N TITLE: ...`), the original queries counted again. Any other
    line (a warning of the arguments) is the row's own. ValueError where such a line names a copy."""
    kept = []
    for line in output_lines(data):
        warning = _QUERY_WARNING.fullmatch(line)
        if warning is not None:
            number = int(warning.group(2))
            if number % 2 == 0:
                continue
            line = b"%s%d%s" % (warning.group(1), (number + 1) // 2, warning.group(3))
        if COPY_PREFIX.encode() in line:
            raise ValueError(f"a line of standard error names a copy: {line[:200]!r}")
        kept.append(line)
    return b"".join(kept)


def subjects_per_query(data: bytes, outfmt: str) -> list[int]:
    """The number of subjects in each query's report of an output of outfmt 0, 5, 6 or 7 (the copies' included):
    the distinct second fields of a query's rows (6, 7), the lines of its description table (0), its `<Hit>`
    elements (5)."""
    lines = output_lines(data)
    if outfmt in ("6", "7"):
        blocks = ([[line for line in block if not line.startswith(b"#")] for block in outfmt7_blocks(lines)]
                  if outfmt == "7" else [lines])
        counts: dict[tuple[int, bytes], set[bytes]] = {}
        for number, block in enumerate(blocks):
            for line in block:
                fields = line.split(b"\t")
                counts.setdefault((number, fields[0]), set()).add(fields[1] if len(fields) > 1 else b"")
        return [len(subjects) for subjects in counts.values()]
    if outfmt == "0":
        result = []
        for start, end in outfmt0_reports(lines):
            table = [index for index in range(start, end)
                     if lines[index].startswith(b"Sequences producing significant alignments:")]
            count = 0
            if table:
                index = table[0] + 2
                while index < end and lines[index].strip():
                    count, index = count + 1, index + 1
            result.append(count)
        return result
    if outfmt == "5":
        return [sum(line == b"<Hit>\n" for line in lines[start:end]) for start, end in outfmt5_iterations(lines)]
    raise ValueError(f"no subject count for outfmt {outfmt!r}")


# Counted rows (`ncbi-pident`): a table whose only column of the alignment is `nident`, where NCBI prints 0 for an HSP
# that its engine did not count (the README's section; PD-LOSAT-NCBI-DEFECTS, `nident` alone).
COUNTED_FIELDS = ("nident", "frames", "sframe")


COUNTED_PART = re.compile(r"ncbi-pident(?: but lines (\d+(?:,\d+)*))?")


def counted_row(row: dict[str, str]) -> bool:
    """Whether the covers cell has the part ` | ncbi-pident`: LOSAT's stdout is NCBI's run of the row with `pident` as
    one more, last column (<row_id>.pident.out), without that column."""
    return any(COUNTED_PART.fullmatch(part.strip()) for part in row["covers"].split(" | ")[1:])


def counted_kept(row: dict[str, str]) -> list[int]:
    """The lines (from 1) of a counted row that stay NCBI's (`ncbi-pident but lines N[,N...]`)."""
    parts = [COUNTED_PART.fullmatch(part.strip()) for part in row["covers"].split(" | ")[1:]]
    return [int(line) for part in parts if part and part[1] for line in part[1].split(",")]


def counted_cell(row: dict[str, str]) -> str:
    """The `side_sha256` cell of a counted row: `.pident.out=<SHA-256>` of its frozen <row_id>.pident.out."""
    return ".pident.out=" + sha256((FROZEN / f"{row['row_id']}.pident.out").read_bytes())


def counted_stdout(row: dict[str, str], keep: bool = True) -> bytes:
    """<row_id>.pident.out without its last column, `pident` (outfmt 7: also without its name in the `# Fields:` line),
    and with the lines of <row_id>.out that stay NCBI's (`counted_kept`; without `keep`, with its own lines there)."""
    number = format_number(row)
    comma, lines, kept = b"," if number == "10" else b"\t", [], counted_kept(row) if keep else []
    own = (FROZEN / f"{row['row_id']}.out").read_bytes().splitlines(keepends=True) if kept else []
    for at, line in enumerate((FROZEN / f"{row['row_id']}.pident.out").read_bytes().splitlines(keepends=True), 1):
        if at in kept and at <= len(own):
            lines.append(own[at - 1])
            continue
        if number == "7" and line.startswith(b"#"):
            if line.startswith(b"# Fields: "):
                line = line.removesuffix(b", % identity\n") + b"\n"
        elif comma in line:  # (Not PSI-BLAST's empty line and `Search has CONVERGED!`.)
            line = line.rpartition(comma)[0] + b"\n"
        lines.append(line)
    return b"".join(lines)


def counted_problems(row: dict[str, str]) -> list[str]:
    """The problems of a counted row's frozen files: NCBI's own bytes (<row_id>.out) and `counted_stdout` may differ only
    in rows whose `nident` is NCBI's 0, there only in `nident`, `frames` and `sframe`, and must differ somewhere. The
    lines that stay NCBI's (`counted_kept`) differ between the two runs, whatever NCBI's count, and the manifest holds
    the hash of <row_id>.pident.out."""
    number, *fields = row["outfmt"].split()
    if number not in ("6", "7", "10") or "nident" not in fields or "pident" in fields or near_row(row) is not None:
        return ["ncbi-pident needs outfmt 6, 7 or 10 with nident, without pident, and the row's own freeze"]
    if not (FROZEN / f"{row['row_id']}.pident.out").is_file():
        return [f"no frozen {row['row_id']}.pident.out"]
    if row.get("side_sha256", "") != counted_cell(row):
        return [f"side_sha256 is not the hash of the frozen {row['row_id']}.pident.out"]
    own = (FROZEN / f"{row['row_id']}.out").read_bytes().splitlines()
    counted = counted_stdout(row).splitlines()
    if own == counted or len(own) != len(counted):
        return [f"{row['row_id']}.pident.out gives {len(counted)} lines for NCBI's {len(own)}, or the same bytes"]
    comma, at = b"," if number == "10" else b"\t", fields.index("nident")
    wide = counted_stdout(row, keep=False).splitlines()
    for line in counted_kept(row):
        if line > len(own) or own[line - 1] == wide[line - 1]:
            return [f"line {line} stays NCBI's, but the run with pident has the same line"]
    for line, (one, two) in enumerate(zip(own, counted), 1):
        if one == two:
            continue
        cells, shown = one.split(comma), two.split(comma)
        if len(cells) != len(shown) or cells[at] != b"0" or any(
                a != b and name not in COUNTED_FIELDS for name, a, b in zip(fields, cells, shown)):
            return [f"line {line}: {one!r} and {two!r} differ in more than the count of NCBI's 0"]
    return []


def freeze_counted(row: dict[str, str], got: NcbiRun) -> None:
    """The run with `pident` of a counted row (`got`; for an `ncbi-own` row with new ids too): its file and hash."""
    if got.run.returncode != int(row["rc"]):
        raise SystemExit(f"{row['row_id']}: NCBI's run with pident exited {got.run.returncode}, not {row['rc']}")
    (FROZEN / f"{row['row_id']}.pident.out").write_bytes(got.out)
    row["side_sha256"] = counted_cell(row)


def copy_row_problems(row: dict[str, str]) -> list[str]:
    """The problems of a copy row's frozen files (`check` and the manifest's test): those of its oracle file
    (`copy_oracle_problems`), and a cut of the frozen whole output <row_id>.copies.out that is not <row_id>.out."""
    problems = copy_oracle_problems(row)
    whole = FROZEN / f"{row['row_id']}.copies.out"
    if not whole.is_file():
        return problems + [f"no frozen {whole.name}"]
    try:
        cut = cut_copies(whole.read_bytes(), row["outfmt"], copy_count(row))
    except ValueError as error:
        return problems + [f"{whole.name}: {error}"]
    expected = FROZEN / f"{row['row_id']}.out"
    if not expected.is_file() or cut != expected.read_bytes():
        problems.append(f"the cut of {whole.name} is not {expected.name}")
    return problems


def freeze_copies(row: dict[str, str], ncbi_bin: str, env: dict[str, str]) -> None:
    """`freeze` of a copy row: NCBI `-num_threads 1` on the oracle file with the oracle's variables (exit 0, else
    the freeze stops), its whole stdout as <row_id>.copies.out, its cut (`cut_copies`) as <row_id>.out and the cut of
    its stderr (`cut_copies_stderr`) as <row_id>.err, with the row's cells (rc 0); it prints the number of subjects of each query of
    the whole output (`subjects_per_query`, the copies' included), which shows a full hit list."""
    problems = copy_oracle_problems(row)
    if problems:
        raise SystemExit(f"{row['row_id']}: " + "; ".join(problems))
    oracle_path, words = copies_cell(row)
    command = [str(Path(ncbi_bin) / row["program"]), *search_argv({**row, "query": oracle_path}), "-num_threads", "1"]
    run = run_search(command, row, cwd=ENGINE, timeout=TIMEOUT, env={**row_env(row, env), **words})
    if run.returncode != 0:
        raise SystemExit(f"{row['row_id']}: NCBI's oracle run exited {run.returncode} with stderr "
                         f"{run.stderr.decode(errors='replace')[:200]!r}; a copy row needs exit 0")
    try:
        out = cut_copies(run.stdout, row["outfmt"], copy_count(row))
        err = cut_copies_stderr(run.stderr)
    except ValueError as error:
        raise SystemExit(f"{row['row_id']}: {error}") from None
    # The copies' own reports are those of a batch's last query, which NCBI computes with bytes past its array
    # that change from run to run: a frozen whole output whose cut is this run's cut is kept as it is.
    whole = FROZEN / f"{row['row_id']}.copies.out"
    try:
        kept = whole.is_file() and cut_copies(whole.read_bytes(), row["outfmt"], copy_count(row)) == out
    except ValueError:
        kept = False
    if not kept:
        whole.write_bytes(run.stdout)
    (FROZEN / f"{row['row_id']}.out").write_bytes(out)
    if err:
        (FROZEN / f"{row['row_id']}.err").write_bytes(err)
    else:
        (FROZEN / f"{row['row_id']}.err").unlink(missing_ok=True)
    row.update(rc="0", stdout_sha256=sha256(out), stdout_bytes=str(len(out)),
               stderr_sha256=sha256(err) if err else "")
    print(f"{row['row_id']}\tcopies={oracle_path}\twhole={len(run.stdout)}{' (frozen whole kept)' if kept else ''}"
          f"\tstdout={len(out)}\tsubjects={subjects_per_query(run.stdout, row['outfmt'])}")


def ncbi_stack(row: dict[str, str]) -> Callable[[], None] | None:
    """The `preexec_fn` of `freeze`'s NCBI run of `row`: with `ncbi-stack: unlimited` in its covers cell, the run's
    stack limit is its hard limit (`RLIMIT_STACK` infinity by default, as `prlimit --stack=unlimited`); else None,
    the caller's limit."""
    if "ncbi-stack: unlimited" not in row["covers"]:
        return None
    import resource  # POSIX: NCBI's runs of `freeze` are on Linux

    def unlimited() -> None:
        _, hard = resource.getrlimit(resource.RLIMIT_STACK)
        resource.setrlimit(resource.RLIMIT_STACK, (hard, hard))

    return unlimited


def device_mode(row: dict[str, str]) -> str | None:
    """`device: MODE` in the covers cell of `row` (the module's docstring), or None."""
    _, marker, rest = row["covers"].partition("device: ")
    return rest.split(" | ")[0].split()[0] if marker else None


def run_on_device(row: dict[str, str], command: list[str], env: dict[str, str],
                  preexec: Callable[[], None] | None = None, growth: int = 0,
                  timeout: int = TIMEOUT) -> subprocess.CompletedProcess:
    """The run of `command` with its report on the failing device of `row` (`device_mode`): its `stdout` is the bytes
    that reached the device (the file of `fsize=N`, else none), or a marker and the bytes where the run wrote to its
    standard output although the device is `-out`. `growth`: the bytes that LOSAT's words add to the bytes NCBI's run
    left on the `fsize=N` device (`device_growth`), by which LOSAT's limit is N + growth. `timeout`: the limit of
    the run in seconds (`VALGRIND_TIMEOUT` under the command of `freeze --valgrind`)."""
    import resource  # POSIX: the device rows run on Linux
    import signal

    mode = device_mode(row)
    if mode == "stdout-full":
        with open("/dev/full", "wb") as full:
            run = subprocess.run(command, cwd=ENGINE, stdout=full, stderr=subprocess.PIPE, timeout=timeout,
                                 env=env, preexec_fn=preexec)
        run.stdout = b""
        return run
    if mode in ("stdout-closed", "stderr-closed"):
        # A pipe whose reader closed before the start: every write to it fails (EPIPE; LOSAT, whose runtime ignores
        # SIGPIPE, sees the failed write that the `ncbi-near` row's full device gives NCBI, exception 5).
        read, write = os.pipe()
        os.close(read)
        try:
            if mode == "stdout-closed":
                run = subprocess.run(command, cwd=ENGINE, stdout=write, stderr=subprocess.PIPE, timeout=timeout,
                                     env=env, preexec_fn=preexec)
                run.stdout = b""
            else:
                run = subprocess.run(command, cwd=ENGINE, stdout=subprocess.PIPE, stderr=write, timeout=timeout,
                                     env=env, preexec_fn=preexec)
                run.stderr = b""
        finally:
            os.close(write)
        return run
    if mode == "out-stdout-merged":
        # `-out /dev/stdout` with standard output a pipe and standard error into it: the report's file and the
        # messages share one pipe, and the bytes read from it show where each message lands in the report (line RG
        # item T8a).
        run = subprocess.run([*command, "-out", "/dev/stdout"], cwd=ENGINE, stdout=subprocess.PIPE,
                             stderr=subprocess.STDOUT, timeout=timeout, env=env, preexec_fn=preexec)
        run.stderr = b""
        return run
    if mode == "stderr-full":
        with open("/dev/full", "wb") as full:
            run = subprocess.run(command, cwd=ENGINE, stdout=subprocess.PIPE, stderr=full, timeout=timeout,
                                 env=env, preexec_fn=preexec)
        run.stderr = b""
        return run
    if mode == "out-full":
        run = subprocess.run([*command, "-out", "/dev/full"], cwd=ENGINE, capture_output=True, timeout=timeout,
                             env=env, preexec_fn=preexec)
        landed = b""
    elif mode is not None and mode.split("=")[0] in ("fsize", "stdout-fsize", "stdout-stderr-fsize"):
        kind, _, size = mode.partition("=")
        limit = int(size) + growth
        # The limit holds for every file of the process: LOSAT_X_REACH's record (clean_env) would be cut too, and
        # LOSAT would say so on standard error, so a limited run records no switch paths.
        env = {k: v for k, v in env.items() if k != "LOSAT_X_REACH"}

        def limited() -> None:
            if preexec is not None:
                preexec()
            signal.signal(signal.SIGXFSZ, signal.SIG_IGN)
            resource.setrlimit(resource.RLIMIT_FSIZE, (limit, limit))

        with tempfile.TemporaryDirectory(prefix="db_search_device_") as directory:
            path = Path(directory) / "device.out"
            if kind == "fsize":
                run = subprocess.run([*command, "-out", str(path)], cwd=ENGINE, capture_output=True,
                                     timeout=timeout, env=env, preexec_fn=limited, restore_signals=False)
            else:
                # Standard output (`stdout-fsize`), and standard error with it (`stdout-stderr-fsize`, a shell's
                # `> file 2>&1`: one open file, one offset), is the limited file.
                with open(path, "wb") as device:
                    errors = device if kind == "stdout-stderr-fsize" else subprocess.PIPE
                    run = subprocess.run(command, cwd=ENGINE, stdout=device, stderr=errors, timeout=timeout,
                                         env=env, preexec_fn=limited, restore_signals=False)
                run.stdout = b""
                if run.stderr is None:
                    run.stderr = b""
            landed = path.read_bytes() if path.exists() else b""
    else:
        raise SystemExit(f"{row['row_id']}: unknown device {mode!r}")
    if run.stdout:
        landed = b"STANDARD OUTPUT:\n" + run.stdout
    run.stdout = landed
    return run


def device_growth(row: dict[str, str], landed: bytes, losat_words: Callable[[bytes], bytes]) -> int:
    """The bytes that LOSAT's words (`losat_words`: the mapping of NCBI's frozen output, AGENTS.md rule 8) add to the
    bytes that NCBI's run left on the `fsize=N` device of `row` (`landed`, its frozen .out): LOSAT's report states
    LOSAT's version where NCBI's states `2.17.0+` (`BLASTN (LOSAT 0.2.0)`, `PD-LOSAT-CLI-NONSEARCH-DIFFERENCES`
    exception 14), so the same point of the report lies that many bytes further in LOSAT's, and `check` limits
    LOSAT's file to N plus them: the run fails at the same point of the report as NCBI's, and the bytes on the
    device are NCBI's in LOSAT's words. 0 for the other devices (nothing reaches them)."""
    mode = device_mode(row) or ""
    limited = mode.split("=")[0] in ("fsize", "stdout-fsize", "stdout-stderr-fsize")
    return len(losat_words(landed)) - len(landed) if limited else 0


def format_number(row: dict[str, str]) -> str:
    """The number of the row's output format: the first word of its `outfmt` cell (a custom spec follows it)."""
    return (row["outfmt"].split() or [""])[0]


def selected(row: dict[str, str], args: argparse.Namespace) -> bool:
    formats = [number for number in getattr(args, "outfmts", "").split(",") if number]
    # `check --mem-rows`: every row (`freeze` has no such option), only the rows without a `mem: N GiB` part, or
    # only those with one (`mem_gib`).
    mem_rows = getattr(args, "mem_rows", "all")
    return (row["row_id"].startswith(args.only) and args.program in ("", row["program"])
            and (not formats or format_number(row) in formats)
            and (mem_rows == "all" or (mem_gib(row) is not None) == (mem_rows == "only")))


def refuse_engine_ncbirc() -> None:
    """Stops `freeze` and `check` before any run when LOSAT/.ncbirc exists: NCBI (its application's registry and
    its formatter) and LOSAT read the `.ncbirc` of the run directory, so it would change every row that runs in
    LOSAT/. A row's own `.ncbirc` is in its `cwd=` directory."""
    if (ENGINE / ".ncbirc").exists():
        raise SystemExit(f"{ENGINE / '.ncbirc'} exists: it would change every row (a row's own .ncbirc goes in "
                         "the directory of its cwd= token)")


def no_core_dumps() -> None:
    """Sets the soft `RLIMIT_CORE` of the harness to 1 byte, which every run it starts inherits: a run that a
    signal ends (the rows of exit status -6: NCBI's aborts, and LOSAT's, which end as NCBI's do) ends at once,
    without a core dump. Linux gives the core to the program of a `core_pattern` that starts with `|` whatever
    the limit, 0 included, but for the limit 1, which it takes as no dump (core(5)); 1 byte is also below
    every core file. On WSL the pattern is `|/wsl-capture-crash`, which sends the core to Windows: on
    2026-11-30 a run of db.device.rps.q40outfull.6 took 0.13 s with it and 0.02 s without it (medians of 100),
    up to 20 s under load, and one run did not end in the 600 s of `TIMEOUT` after its abort (line PS item
    PS-RPSFULL). The run's exit status and output do not change. Nothing to do off POSIX, or where the hard
    limit is 0 (the soft limit stays 0)."""
    if os.name != "posix":
        return
    import resource  # POSIX

    _, hard = resource.getrlimit(resource.RLIMIT_CORE)
    if hard == resource.RLIM_INFINITY or hard >= 1:
        resource.setrlimit(resource.RLIMIT_CORE, (1, hard))


def freeze(args: argparse.Namespace) -> int:
    refuse_engine_ncbirc()
    comments, rows = read_manifest()
    FROZEN.mkdir(parents=True, exist_ok=True)
    home = tempfile.TemporaryDirectory(prefix="db_search_home_")
    # Every NCBI run below (`ncbi_row_run`, `freeze_copies`) takes this environment, with the usage report off.
    env = ncbi_env(clean_env(dict(os.environ), home.name))
    # Absolute, as a `cwd=` row runs in another directory (`row_cwd`).
    ncbi_bin = Path(os.path.abspath(args.ncbi_bin))
    threads = getattr(args, "threads", 1)
    if threads != 1:
        # The N-thread freezes alone; the manifest stays as it is.
        refuse_thread_count(threads)
        # A row whose N-thread NCBI runs signal or differ (`ThreadRunProblem`) keeps its files as they are; the
        # sweep goes on with the other rows and ends with every such row, so that it need not start again.
        problems = []
        for row in rows:
            if selected(row, args):
                try:
                    freeze_threads(row, ncbi_bin, env, threads)
                except ThreadRunProblem as problem:
                    print(f"{row['row_id']}\tn{threads} not frozen: {problem}")
                    problems.append(str(problem))
        if problems:
            raise SystemExit(f"{len(problems)} rows have no N-thread expectation at {threads} threads; "
                             "the other rows are frozen:\n" + "\n".join(problems))
        return 0
    # A plain freeze refreezes the N-thread freezes of its rows (below), each at its N, which NCBI runs only with N
    # online CPUs: decided before any run, so that the freeze does not stop after it rewrote the files of some rows
    # and before the manifest.
    above = [f"{row['row_id']} (n{count})" for row in rows
             if selected(row, args) and row["kind"] == "ncbi" and not near_row_id(row)
             for count in thread_counts(row["row_id"]) if count > online_cpus()]
    if above:
        raise SystemExit(f"{len(above)} N-thread freezes of the selected rows need more than the {online_cpus()} "
                         f"online CPUs (NCBI runs min(N, online CPUs) threads): {', '.join(above[:10])}"
                         f"{' ...' if len(above) > 10 else ''}; freeze them on a host with N online CPUs, or leave "
                         "their rows out (--program, --only)")
    for row in rows:
        if not selected(row, args):
            continue
        command = [str(ncbi_bin / row["program"]), *search_argv(row), "-num_threads", "1"]
        own_stdout = bool(row["stdout_bytes"]) and not near_row_id(row)
        if row["kind"] in ("ncbi", "losat-rejection") and not near_row_id(row) and changed_input(row) is not None:
            print(f"{row['row_id']}\tkept: NCBI's run of a changed input ({changed_input(row)})")
            continue
        if row["kind"] == "losat-rejection" and xinclude.wants_files(row) and not near_row_id(row):
            rejection_files(row, command, env)
            continue
        if row["kind"] == "losat-rejection" and (own_stdout or ncbi_stderr(row)):
            # NCBI's stdout of the command that LOSAT refuses after the reports NCBI writes too, or its stderr up
            # to its exception report (`ncbi_stderr`), from NCBI's run of the row as an `ncbi` row's (`ncbi_row_run`:
            # an RPS row with BLASTDB the inflated database). A rejection row with side files takes them and its
            # stdout from a near row (`rejection_side_problems`) or from NCBI's run of its own command
            # (`rejection_files`, above), and one with NCBI's stdout writes no `{db_dir}`.
            if rps_dir_token(row):
                raise SystemExit(f"{row['row_id']}: a rejection row with NCBI's stdout writes no {{db_dir}}")
            got = ncbi_row_run(row, command, env)
            run = got.run
            if not device_mode(row):
                refuse_signal(row, run.returncode)
            if ncbi_stderr(row):
                cut = exception_report_at(got.err)
                if cut < 0:
                    raise SystemExit(f"{row['row_id']}: ncbi-stderr, but NCBI wrote no exception report")
                err, err_path = got.err[:cut], FROZEN / f"{row['row_id']}.err"
                if err:
                    err_path.write_bytes(err)
                else:
                    err_path.unlink(missing_ok=True)
                row.update(stderr_sha256=sha256(err) if err else "")
                print(f"{row['row_id']}\tncbi_rc={run.returncode}\tstderr before the exception={len(err)}")
            if own_stdout:
                out = got.out
                cut = own_cut(row)
                if cut is not None:
                    if cut > len(out):
                        raise SystemExit(f"{row['row_id']}: NCBI wrote {len(out)} bytes, fewer than its first {cut}")
                    out = out[:cut]
                (FROZEN / f"{row['row_id']}.out").write_bytes(out)
                row.update(stdout_sha256=sha256(out), stdout_bytes=str(len(out)))
                print(f"{row['row_id']}\tncbi_rc={run.returncode}\tstdout={len(out)} (rejection row: stdout only)")
            continue
        if row["kind"] != "ncbi" or near_row_id(row):
            continue
        if copies_cell(row) is not None:
            freeze_copies(row, args.ncbi_bin, env)
            continue
        if ncbi_own.own_side(row) is not None:
            freeze_own(row, ncbi_bin, env)
            if counted_row(row):
                wide = {**row, "outfmt": f"{row['outfmt']} pident"}
                side = ncbi_own.own_side(row)
                freeze_counted(row, own_run(wide, side, own_inputs(wide, side, ncbi_bin, env), ncbi_bin, env))
            continue
        timeout = TIMEOUT
        if under_valgrind(row):
            if not args.valgrind:
                print(f"{row['row_id']}\tkept: frozen from NCBI under valgrind (freeze it with --valgrind)")
                continue
            command = [*shlex.split(args.valgrind), *command]
            timeout = VALGRIND_TIMEOUT
        write_freeze(row, ncbi_row_run(row, command, env, timeout))
        if counted_row(row):
            wide = {**row, "outfmt": f"{row['outfmt']} pident"}
            freeze_counted(row, ncbi_row_run(wide, [*command[:-3], wide["outfmt"], *command[-2:]], env, timeout))
        for threads in thread_counts(row["row_id"]):
            freeze_threads(row, ncbi_bin, env, threads)
    # The rows whose expectation is a near input's NCBI run (`near_row`) take that row's columns, after it is
    # frozen (it may come later in the file); a rejection row takes its stdout columns only.
    by_id = {row["row_id"]: row for row in rows}
    for row in rows:
        near = near_row_id(row)
        if not selected(row, args) or row["kind"] not in ("ncbi", "losat-rejection") or not near:
            continue
        source = by_id.get(near)
        if source is None or source["kind"] != "ncbi" or near_row_id(source) or source["outfmt"] != row["outfmt"]:
            raise SystemExit(f"{row['row_id']}: ncbi-near {near} is not an ncbi row of its own run with the same outfmt")
        cut = near_cut(row)
        if row["kind"] == "ncbi":
            if cut is not None:
                raise SystemExit(f"{row['row_id']}: an ncbi row takes all of its near row's bytes (no 'first N bytes')")
            row.update({key: source[key] for key in ("rc", "stdout_sha256", "stdout_bytes", "stderr_sha256")})
            if row.get("files") or source.get("files"):
                copy_near_pssm(row, source)
        else:
            # A rejection row keeps its own rc and stderr (LOSAT's) and takes the near run's stdout, or its first
            # N bytes, which the near run must still write.
            out = (FROZEN / f"{near}.out").read_bytes()
            if cut is not None and cut > len(out):
                raise SystemExit(f"{row['row_id']}: ncbi-near {near} wrote {len(out)} bytes, fewer than its first {cut}")
            out = out[:cut]
            row.update(stdout_sha256=sha256(out), stdout_bytes=str(len(out)))
            if xinclude.wants_files(row):
                # Its master's first N bytes and all the near run's side files (`rejection_side_problems`).
                row["side_sha256"] = source.get("side_sha256", "")
        print(f"{row['row_id']}\tncbi-near={near}" + (f" first {cut} bytes" if cut is not None else "")
              + f"\trc={row['rc']}\tstdout={row['stdout_bytes']}")
    write_manifest(comments, rows)
    return 0


def rejection_files(row: dict[str, str], command: list[str], env: dict[str, str]) -> None:
    """`freeze` of a rejection row of outfmt 13 or 14 (`xinclude.wants_files`): the master and the side files of NCBI's
    run of its own command, which NCBI writes whole before each next report, also where it then crashes making the
    report that LOSAT refuses (its file opened and empty, the master empty: no epilog). Its rc and stderr stay LOSAT's
    (the row's)."""
    if near_row_id(row) or own_cut(row) is not None or ncbi_stderr(row) or rps_cell(row["db"]) is not None:
        raise SystemExit(f"{row['row_id']}: a rejection row with files takes NCBI's files of its own -db or -subject run")
    written = xinclude.run_with_files(command, row["row_id"], row["outfmt"], cwd=row_cwd(row), timeout=TIMEOUT,
                                      env=row_env(row, env), preexec_fn=ncbi_stack(row))
    xinclude.freeze(written, FROZEN, row["row_id"], row["outfmt"])
    row.update(xinclude.observed(written))
    print(f"{row['row_id']}\tncbi_rc={written.run.returncode}\tmaster={len(written.master or b'')}"
          f"\tsides={[len(side) for side in written.sides]} (rejection row: files only)")


def copy_near_pssm(row: dict[str, str], source: dict[str, str]) -> None:
    """The PSSM files of an `ncbi` row whose expectation is its near row's (`near_row`): the near row's `side_sha256`
    and its frozen PSSM files under the row's own names, so that `check` and `frozen_pssm_agrees` read them as the
    row's (DELTABLAST `-query_loc` past NCBI's alignment, PD-LOSAT-NCBI-DEFECTS exception 37: the PSSM of the
    range's letters as their own query). Both rows have the same PSSM `files` kind. The near row's freeze keeps
    of the kinds `pssm-asn` and `pssm-both` only the files of `xinclude.FREEZE_LIMIT` or less (`xinclude.freeze_pssm`;
    a larger one is its `side_sha256` item alone), so a near run whose every PSSM file is larger has none frozen
    and the row takes the cell alone; what refuses is a near row without PSSM files in its cell or whose frozen
    files do not agree with it (`xinclude.frozen_pssm_agrees`)."""
    if not (xinclude.wants_pssm(row) and xinclude.wants_pssm(source)) or row["files"] != source["files"]:
        raise SystemExit(f"{row['row_id']}: ncbi-near {source['row_id']} has other files ({source.get('files', '')!r})")
    if not source.get("side_sha256") or not xinclude.frozen_pssm_agrees(source, FROZEN):
        raise SystemExit(f"{row['row_id']}: ncbi-near {source['row_id']} has no PSSM files that agree with its "
                         f"side_sha256 ({source.get('side_sha256', '')!r})")
    new, _ = xinclude.pssm_files(FROZEN, source["row_id"])
    old, _ = xinclude.pssm_files(FROZEN, row["row_id"])
    for name, _ in old:
        (FROZEN / name).unlink()
    for name, data in new:
        (FROZEN / (row["row_id"] + name[len(source["row_id"]):])).write_bytes(data)
    row.update(side_sha256=source.get("side_sha256", ""))


# NCBI 2.17.0's release build tree, the prefix of the source paths in its exception lines (`T0 "<prefix>src/...cpp", line N`)
# that every frozen file carries: LOSAT's `NCBI_BUILD_ROOT` (src/ncbi_exception.rs, read from there so the tree has one
# owner) plus `/`. The Bioconda build of the same release (ws's NCBI) names its own tree,
# `/opt/conda/conda-bld/blast_<n>/work/c++/`, which `release_tree` rewrites to this, so that a freeze made with either
# build writes the same bytes.
RELEASE_TREE = re.search(r'pub const NCBI_BUILD_ROOT: &str = "([^"]+)";',
                         (ENGINE / "src" / "ncbi_exception.rs").read_text(encoding="utf-8")).group(1).encode() + b"/"
BIOCONDA_TREE = re.compile(rb"/opt/conda/conda-bld/blast_\d+/work/c\+\+/(?=src/)")


def release_tree(data: bytes) -> bytes:
    """`data` (NCBI's stdout or stderr) with a Bioconda build's source-tree prefix (`BIOCONDA_TREE`) written as the
    release tree's (`RELEASE_TREE`); the one place where a freeze takes it, for `freeze` and `freeze --threads N`
    (`ncbi_row_run`) alike. Text without the prefix is returned as it is."""
    return BIOCONDA_TREE.sub(lambda _: RELEASE_TREE, data)


@dataclass
class NcbiRun:
    """NCBI's run of an own `ncbi` row as `freeze` keeps it (`ncbi_row_run`): the process, its stdout and stderr as
    they are frozen (`frozen_stdout`, the `{cwd}` and `{db_dir}` tokens; of a row with side files the process's
    stdout, its master file being in `written`), and the side files (`xinclude.run_with_files`) or PSSM files
    (`xinclude.run_with_pssm`) of a row that has them."""

    run: subprocess.CompletedProcess
    out: bytes
    err: bytes
    written: xinclude.Result | None = None
    pssms: xinclude.PssmResult | None = None


def ncbi_row_run(row: dict[str, str], command: list[str], env: dict[str, str],
                 timeout: int = TIMEOUT) -> NcbiRun:
    """NCBI's run of `command` for the own `ncbi` row `row`, its 1-thread freeze (`write_freeze`) and its N-thread
    ones (`freeze_threads`), and for a `losat-rejection` row with NCBI's stdout or stderr (`freeze`): an RPS row runs with BLASTDB the inflated database, its directory written as
    `{db_dir}` where the row says so; a row of outfmt 13 or 14 with its files (`xinclude.wants_files`) collects the
    master and the side files, a row with PSSM files (`xinclude.wants_pssm`) those; a `cwd=` row's directory is
    written as `{cwd}`. `timeout`: the limit of each run in seconds (`VALGRIND_TIMEOUT` under the command of
    `freeze --valgrind`)."""
    files, pssm = xinclude.wants_files(row), xinclude.wants_pssm(row)
    if (files or pssm) and query_stdin(row):
        raise SystemExit(f"{row['row_id']}: a row with files reads no query from standard input")
    written = pssms = None
    if rps_cell(row["db"]) is not None:
        if files and rps_dir_token(row):
            raise SystemExit(f"{row['row_id']}: a row with files writes no {{db_dir}}")
        db_dir = inflate_rps(row["db"], rps_dir_token(row))
        run_env = rps_env(row, env, db_dir)
        try:
            if files:
                written = xinclude.run_with_files(command, row["row_id"], row["outfmt"], cwd=row_cwd(row),
                                                  timeout=timeout, env=run_env)
                run = written.run
            elif device_mode(row):
                run = run_on_device(row, command, run_env, timeout=timeout)
            else:
                run = run_search(command, row, cwd=row_cwd(row), timeout=timeout, env=run_env)
        finally:
            shutil.rmtree(db_dir, ignore_errors=True)
        out, err = run.stdout, run.stderr
        if rps_dir_token(row):
            out, err = out.replace(str(db_dir).encode(), b"{db_dir}"), err.replace(str(db_dir).encode(), b"{db_dir}")
        return NcbiRun(run, release_tree(out), release_tree(err), written)
    run_env, stack = row_env(row, env), ncbi_stack(row)
    if files:
        written = xinclude.run_with_files(command, row["row_id"], row["outfmt"], cwd=row_cwd(row), timeout=timeout,
                                          env=run_env, preexec_fn=stack)
        run = written.run
        out = run.stdout
    elif pssm:
        pssms = xinclude.run_with_pssm(command, row["row_id"], xinclude.files_kind(row), cwd=row_cwd(row),
                                       timeout=timeout, env=run_env, preexec_fn=stack)
        run = pssms.run
        out = frozen_stdout(row, run.stdout)
    elif device_mode(row):
        run = run_on_device(row, command, run_env, stack, timeout=timeout)
        out = run.stdout
    else:
        run = run_search(command, row, cwd=row_cwd(row), timeout=timeout, env=run_env, preexec_fn=stack)
        out = frozen_stdout(row, run.stdout)
        if cwd_dir_token(row):
            out = out.replace(str(row_cwd(row).resolve()).encode(), b"{cwd}")
    if not device_mode(row):
        refuse_valgrind_messages(row, run.stderr)
    err = run.stderr
    if cwd_dir_token(row):
        err = err.replace(str(row_cwd(row).resolve()).encode(), b"{cwd}")
    return NcbiRun(run, release_tree(out), release_tree(err), written, pssms)


def side_cells(row: dict[str, str], got: NcbiRun) -> dict[str, str]:
    """The manifest cells of the master and side files (`xinclude.observed`) or the PSSM files
    (`xinclude.observed_pssm`) of NCBI's run; none for a row without them."""
    if got.written is not None:
        return xinclude.observed(got.written)
    if got.pssms is not None:
        return xinclude.observed_pssm(got.pssms, row["row_id"], xinclude.files_kind(row))
    return {}


def write_freeze(row: dict[str, str], got: NcbiRun) -> None:
    """The 1-thread freeze of an own `ncbi` row from NCBI's run (`ncbi_row_run`): its frozen files and manifest
    cells, none of them where NCBI ended the run by a signal (`refuse_signal`; a device row's run ends by the
    device's)."""
    if not device_mode(row):
        refuse_signal(row, got.run.returncode)
    row_id = row["row_id"]
    if got.written is not None:
        xinclude.freeze(got.written, FROZEN, row_id, row["outfmt"])
    else:
        (FROZEN / f"{row_id}.out").write_bytes(got.out)
    if got.pssms is not None:
        xinclude.freeze_pssm(got.pssms, FROZEN, row_id, xinclude.files_kind(row))
    err = FROZEN / f"{row_id}.err"
    if got.err:
        err.write_bytes(got.err)
    else:
        err.unlink(missing_ok=True)
    row.update(rc=str(got.run.returncode), stdout_sha256=sha256(got.out), stdout_bytes=str(len(got.out)),
               stderr_sha256=sha256(got.err) if got.err else "")
    row.update(side_cells(row, got))
    print(f"{row_id}\trc={got.run.returncode}\tstdout={len(got.out)}\tstderr={len(got.err)}"
          + (f"\tsides={len(got.written.sides)}" if got.written is not None else "")
          + (f"\tpssm_files={len(got.pssms.files)}" if got.pssms is not None else ""))


@contextlib.contextmanager
def engine_at(root: Path) -> Iterator[None]:
    """The rows run in `root`, a copy of LOSAT/ (`ncbi_own.Shadow`), in place of LOSAT/ (one run at a time in a
    process). The harness's own files (`TESTS`, `FROZEN`, the manifests) stay."""
    global ENGINE
    kept, ENGINE = ENGINE, root
    try:
        yield
    finally:
        ENGINE = kept


def own_run(row: dict[str, str], side: str, inputs: ncbi_own.Inputs, ncbi_bin: Path, env: dict[str, str]) -> NcbiRun:
    """NCBI's run of `row` with new ids on `side` and the old ids put back (ncbi_own.py); `ncbi_own.Refused` where that
    is no exact expectation."""
    def run_in(root: Path, outfmt: str) -> NcbiRun:
        run = {**row, "outfmt": outfmt}
        with engine_at(root):
            return ncbi_row_run(run, [str(ncbi_bin / run["program"]), *search_argv(run), "-num_threads", "1"], env)

    got = ncbi_own.judged_run(row, side, inputs, ENGINE, ncbi_bin, env, run_in)
    if got.written is None and got.pssms is None:
        got.out = frozen_stdout(row, got.out)
    return got


def own_inputs(row: dict[str, str], side: str, ncbi_bin: Path, env: dict[str, str]) -> ncbi_own.Inputs:
    """The inputs of `row` for `own_run`, or `ncbi_own.Refused`."""
    problem = ncbi_own.own_problems(row, side, extra_tokens(row), format_number(row))
    if problem is not None:
        raise ncbi_own.Refused(problem)
    inputs = ncbi_own.read_inputs(row, side, ENGINE, ncbi_bin, row_env(row, env))
    if row["db"].startswith("rps-gz:"):
        directory = inflate_rps(row["db"])
        try:
            ncbi_own.read_profiles(inputs, directory, " ".join(subjects_argv(row["db"])[1:]))
        finally:
            shutil.rmtree(directory)
    tokens = extra_tokens(row)
    for option, names in zip(tokens, tokens[1:]):
        if option == "-rpsdb":
            ncbi_own.read_profiles(inputs, ENGINE, names)
    return inputs


def freeze_own(row: dict[str, str], ncbi_bin: Path, env: dict[str, str]) -> None:
    """The freeze of an `ncbi-own` row: the files and cells of any `ncbi` row, from NCBI's run with new ids."""
    if (copies_cell(row) is not None or under_valgrind(row) or device_mode(row) or near_row_id(row)
            or changed_input(row) is not None):
        raise SystemExit(f"{row['row_id']}: an ncbi-own row has no other marker of its NCBI run")
    side = ncbi_own.own_side(row)
    try:
        got = own_run(row, side, own_inputs(row, side, ncbi_bin, env), ncbi_bin, env)
    except ncbi_own.Refused as problem:
        raise SystemExit(f"{row['row_id']}: cannot be judged with new ids: {problem}") from None
    write_freeze(row, got)


def own_proof_row(row: dict[str, str], ncbi_bin: Path, env: dict[str, str]) -> tuple[str, str, str, str]:
    """The proof of ncbi_own.py on one plain `ncbi` row: (side, whether ids may meet, status, detail), the status `same`
    when NCBI's run with new ids on both sides, or on the one that can be renamed, has the frozen bytes once the old
    ids are back."""
    reasons = []
    for side in ("both", "query", "db"):
        try:
            inputs = own_inputs(row, side, ncbi_bin, env)
            meets = "meet" if ncbi_own.meeting(inputs, extra_tokens(row)) else "apart"
            got = own_run(row, side, inputs, ncbi_bin, env)
        except ncbi_own.Refused as problem:
            reasons.append(f"{side}: {problem}")
            continue
        problems = []
        if got.run.returncode != int(row["rc"]):
            problems.append(f"exit {got.run.returncode}, frozen {row['rc']}")
        err = FROZEN / f"{row['row_id']}.err"
        pairs = [("stderr", err.read_bytes() if err.exists() else b"", got.err)]
        if got.written is not None:
            master, sides, _ = xinclude.frozen_files(row, FROZEN)
            pairs += [("master", master, got.written.master or b"")]
            pairs += [("sides", b"".join(sides), b"".join(got.written.sides))]
        else:
            pairs.append(("stdout", (FROZEN / f"{row['row_id']}.out").read_bytes(), got.out))
        if got.pssms is not None and side_cells(row, got)["side_sha256"] != row["side_sha256"]:
            problems.append("PSSM files")
        problems += [f"{name} {first_difference(old, new)}" for name, old, new in pairs if old != new]
        return side, meets, "differs" if problems else "same", "; ".join(problems + reasons)
    return "-", "-", "refused", "; ".join(reasons)


def own_proof_task(task: tuple[dict[str, str], Path]) -> str:
    row, ncbi_bin = task
    with tempfile.TemporaryDirectory(prefix="db_search_home_") as home:
        env = ncbi_env(clean_env(dict(os.environ), home))
        try:
            result = own_proof_row(row, ncbi_bin, env)
        except (Exception, SystemExit) as problem:  # one row's failure is its line, not the end of the others
            result = ("-", "-", "failed", f"{type(problem).__name__}: {problem}")
    cells = (row["row_id"], row["program"], row["outfmt"].split(" ")[0], *result)
    return "\t".join(" ".join(cell.split()) for cell in cells)


def own_proof(args: argparse.Namespace) -> int:
    """Runs the judge of ncbi_own.py on plain `ncbi` rows, whose frozen bytes it must give where no id meets another
    (exit 1 where it does not); writes no file of the harness."""
    refuse_engine_ncbirc()
    names = set(args.rows.read_text().split()) if args.rows else None
    rows = [row for row in read_manifest()[1]
            if selected(row, args) and row["kind"] == "ncbi" and not near_row_id(row) and copies_cell(row) is None
            and not under_valgrind(row) and not device_mode(row) and ncbi_own.own_side(row) is None
            and changed_input(row) is None and mem_gib(row) is None and (names is None or row["row_id"] in names)]
    tasks = [(row, Path(os.path.abspath(args.ncbi_bin))) for row in rows]
    counts: dict[tuple[str, str], int] = {}
    # Forked workers (from Python 3.14 not the default) have the paths that `--rows-dir` set.
    with multiprocessing.get_context("fork").Pool(args.jobs) as pool, open(args.out, "w", encoding="utf-8") as out:
        for line in pool.imap(own_proof_task, tasks, chunksize=4):
            cells = line.split("\t")
            counts[cells[4], cells[5]] = counts.get((cells[4], cells[5]), 0) + 1
            out.write(line + "\n")
    print(f"# rows={len(rows)} " + " ".join(f"{meets}/{status}={count}"
                                           for (meets, status), count in sorted(counts.items())))
    return 1 if counts.get(("apart", "differs")) or counts.get(("-", "failed")) else 0


# The part of a covers cell that records a row whose NCBI run at `-num_threads N` (N > 1) ends by a signal or
# changes from run to run: its expectation is NCBI's `-num_threads 1` run at every thread count (`threads_contract`).
ONE_THREAD_RECORD = "ncbi-threads: 1"


def one_thread_record(row: dict[str, str]) -> bool:
    """Whether the covers cell of `row` has the part ` | ncbi-threads: 1` (`ONE_THREAD_RECORD`)."""
    return any(part.strip() == ONE_THREAD_RECORD for part in row["covers"].split(" | ")[1:])


def threads_contract(row: dict[str, str]) -> str | None:
    """Why `row` has no N-thread freeze (`freeze_threads`), or None: the rows other than an `ncbi` row of its own run
    (a near row compares with its near row's freezes, `frozen_id`), the copy rows (the cut of a frozen whole
    output, `freeze_copies`), the rows frozen under valgrind, of a changed input or on a failing device, the `-subject` rows (NCBI runs
    them on one thread, `IGNORED_THREADS`), the rows of rpsblast and rpstblastn, whose output is NCBI's `-num_threads 1` at every thread count (docs/manual/src/programs/rpsblast.md,
    rpstblastn.md: NCBI's multi-thread runs can differ from it), and the rows recorded with `ncbi-threads: 1`
    (`one_thread_record`: NCBI's N-thread run ends by a signal or changes from run to run)."""
    if row["kind"] != "ncbi" or near_row_id(row):
        return "not an ncbi row of its own run"
    if copies_cell(row) is not None:
        return "a copy row"
    if ncbi_own.own_side(row) is not None:
        return "an ncbi-own row"
    if changed_input(row) is not None:
        return "an ncbi-changed row"
    if under_valgrind(row):
        return "frozen under valgrind"
    if device_mode(row):
        return "a device row"
    if row["program"] in ("rpsblast", "rpstblastn"):
        return f"{row['program']}'s output is NCBI's -num_threads 1 at every thread count"
    if one_thread_record(row):
        return f"recorded with {ONE_THREAD_RECORD!r}"
    if row["db"].startswith("subject:"):
        return "NCBI runs a -subject search on one thread"
    return None


def refuse_thread_count(threads: int) -> None:
    """Stops `freeze --threads N` before any run unless 1 < N <= the online CPUs: NCBI 2.17.0 runs min(N, online
    CPUs) threads, so a run at more is not NCBI's N-thread run."""
    if threads < 2 or online_cpus() < threads:
        raise SystemExit(f"--threads {threads}: N must be at least 2 and at most the {online_cpus()} online CPUs "
                         "(NCBI runs min(N, online CPUs) threads)")


class ThreadRunProblem(SystemExit):
    """An N-thread NCBI run of a row that ends by a signal or differs from run to run (`freeze_threads`): a
    `freeze --threads N` collects these rows and goes on, a plain `freeze` stops at the first."""


def freeze_threads(row: dict[str, str], ncbi_bin: Path, env: dict[str, str], threads: int) -> None:
    """The `threads`-thread freeze (N > 1) of `row`: NCBI's run at `-num_threads N`, three times; where its exit
    status, stdout or stderr is not the row's 1-thread freeze, the files FROZEN/n<N>/<row_id>.out, .err (only
    when stderr is not empty) and .rc, else none. Its master and side files or PSSM files must be the row's 1-thread
    ones (its manifest cells), which `check` compares at every thread count. A row of `threads_contract` (not run;
    a `-subject` row too: NCBI runs it on one thread) keeps the 1-thread expectation: no N files, and an N freeze
    it has stops the freeze. A run of any other row that prints `IGNORED_THREADS` stops the freeze. A run that
    ends by a signal or three runs that differ raise `ThreadRunProblem` before the row's files are touched
    (`freeze --threads N` collects them and goes on): such a row keeps NCBI's 1-thread bytes at N threads only with
    its record, `ncbi-threads: 1` (`one_thread_record`), an NCBI-defect exception, never by itself."""
    refuse_thread_count(threads)
    row_id, directory = row["row_id"], FROZEN / f"n{threads}"
    reason = threads_contract(row)
    if reason is None:
        command = [str(ncbi_bin / row["program"]), *search_argv(row), "-num_threads", str(threads)]
        runs = [ncbi_row_run(row, command, env) for _ in range(3)]
        got = runs[0]
        problem = None
        if any(run.run.returncode < 0 for run in runs):
            problem = f"NCBI ended a run at -num_threads {threads} by signal {-min(run.run.returncode for run in runs)}"
        elif any((run.run.returncode, run.out, run.err, side_cells(row, run))
                 != (got.run.returncode, got.out, got.err, side_cells(row, got)) for run in runs[1:]):
            problem = f"NCBI's three runs at -num_threads {threads} differ"
        if problem is not None:
            raise ThreadRunProblem(f"{row_id}: {problem}, which is no expectation; a row keeps NCBI's -num_threads 1 bytes "
                             f"at more threads only with a part ' | {ONE_THREAD_RECORD}' of its covers cell (an "
                             "NCBI-defect exception, which docs/product_decisions/PD-LOSAT-NCBI-DEFECTS.md or a fragment in its "
                             "PD-LOSAT-NCBI-DEFECTS.d/ must list; "
                             "LOSAT/tests/db_search_manifest/README.md)")
        if IGNORED_THREADS in got.err:
            raise SystemExit(f"{row_id}: NCBI ignores -num_threads, but the row is no `subject:` row "
                             "(`threads_contract`)")
    if reason is not None:
        if (directory / f"{row_id}.rc").exists():
            raise SystemExit(f"{row_id}: {reason}, but it has a {threads}-thread freeze in {directory}")
        return
    if got.written is not None and (found := xinclude.defects(got.written)):
        raise SystemExit(f"{row_id} at {threads} threads: {'; '.join(found)}")
    if got.pssms is not None and got.pssms.stray:
        raise SystemExit(f"{row_id} at {threads} threads: unexpected files {got.pssms.stray}")
    differing = [key for key, cell in side_cells(row, got).items() if row.get(key, "") != cell]
    if differing:
        raise SystemExit(f"{row_id}: NCBI's files at {threads} threads are not its 1-thread files ({differing}), "
                         "which check compares at every thread count")
    one_out = b"" if got.written is not None else (FROZEN / f"{row_id}.out").read_bytes()
    one_err = (FROZEN / f"{row_id}.err").read_bytes() if row["stderr_sha256"] else b""
    if (got.run.returncode, got.out, got.err) == (int(row["rc"]), one_out, one_err):
        for suffix in (".out", ".err", ".rc"):
            (directory / f"{row_id}{suffix}").unlink(missing_ok=True)
        if directory.is_dir() and not any(directory.iterdir()):
            directory.rmdir()
        print(f"{row_id}\tn{threads} = 1-thread freeze")
    else:
        directory.mkdir(exist_ok=True)
        (directory / f"{row_id}.out").write_bytes(got.out)
        err = directory / f"{row_id}.err"
        if got.err:
            err.write_bytes(got.err)
        else:
            err.unlink(missing_ok=True)
        (directory / f"{row_id}.rc").write_text(f"{got.run.returncode}\n")
        print(f"{row_id}\tn{threads}: rc={got.run.returncode}\tstdout={len(got.out)}\tstderr={len(got.err)}")
    thread_dirs.cache_clear()


def stray_thread_freezes(rows: list[dict[str, str]]) -> list[str]:
    """The files under FROZEN/n<N>/ that are no N-thread freeze (`freeze_threads`) of a manifest row without a
    1-thread contract (`threads_contract`): a name other than `<row_id>.out`, `.err` and `.rc`, a file of no
    manifest row (a row renamed or removed), of a row that keeps the 1-thread expectation, or of a freeze without
    its `.out` or `.rc`. `freeze_threads` writes none of them; `check` refuses to start with any, since it never
    reads them."""
    by_id = {row["row_id"]: row for row in rows}
    found = []
    for _, directory in sorted(thread_dirs(FROZEN).items()):
        names = {path.name for path in directory.iterdir()}
        for name in sorted(names):
            where = f"{directory.name}/{name}"
            row_id, _, suffix = name.rpartition(".")
            if not row_id or suffix not in ("out", "err", "rc") or not (directory / name).is_file():
                found.append(f"{where}: not a file <row_id>.out, .err or .rc")
            elif row_id not in by_id:
                found.append(f"{where}: no manifest row {row_id}")
            elif (reason := threads_contract(by_id[row_id])) is not None:
                found.append(f"{where}: {row_id} keeps the 1-thread expectation ({reason})")
            elif missing := [part for part in (".out", ".rc") if row_id + part not in names]:
                found.append(f"{where}: the freeze of {row_id} has no {' or '.join(missing)}")
    return found


def status_differs(observed: int, expected: int, library: bool) -> bool:
    """Whether a run's exit status is not the frozen one. `examples/library_command_line.rs` ends every
    failure with status 1: the library API's errors carry the command line's message, not its status."""
    return (observed != 0) != (expected != 0) if library else observed != expected


def check_row(row: dict[str, str], losat: Path, threads: int, env: dict[str, str],
              library: bool = False) -> tuple[str, str]:
    """The row's status (`same`, `rejection`, `differs`, `library-skip`, `library-input-error`, `device-skip`,
    `threads-skip`) and its detail. Standard output, standard error, the exit status and the PSSM files are
    compared byte for byte; an `ncbi` row's stdout, stderr and exit status with its freeze at the run's thread
    count, min(`threads`, online CPUs), where it has N-thread freezes (`freeze_threads`)."""
    files = xinclude.wants_files(row)
    pssm = xinclude.wants_pssm(row)
    # The library API refuses deltablast (`api::Program::parse`, line PS item PS13a), and a search's `-help` is
    # an error of the call with the text in it (`library_api.rs`): it has no output for it.
    # Its query is records or a PSSM file (`Inputs::new`, `Inputs::pssm`), never both: a row that gives
    # the command line `-query` and `-in_pssm` (the parser's exclusion) has no library call, nor has
    # a row that gives `-in_msa` with either of them, or the alignment's master options
    # (`xinclude.ALIGNMENT_OPTIONS`) without `-in_msa` (`Inputs::msa` is the library's alignment
    # query, line LIB item 1.6), nor a row that writes the search strategy file
    # (`-export_search_strategy`: the library writes none and refuses it, `api::search::STRATEGY_FILES`,
    # line RG item F1b-1), nor a row that reads one (`-import_search_strategy`: the library takes the strategy as bytes,
    # `api::search::API_OWNED`, `Search::read_strategy`, and refuses the option in an argv; line RG item X7-2b). A row
    # with a PHI-BLAST pattern (`-phi_pattern`) runs through the library's `Inputs::phi_pattern` (line PS item PS8b).
    # A row that sets NCBI's settings of the process for its formatter (`process_settings`: the run directory's
    # `.ncbirc` and FMTCFG file, `$NCBI`) is not a library call either: the API's contract
    # (LOSAT/src/api/mod.rs:78-86) does not name them among what a call reads of its process, and the library's
    # host, LOSAT Web, runs `-html` with an empty environment and a run directory of the files that the argv names
    # (docs/web/abi_v2.md §3), so no Web run has them.
    argv = search_argv(row)
    if library and (row["program"] == "deltablast" or "-help" in argv
                    or ("-query" in argv and "-in_pssm" in argv)
                    or ("-in_msa" in argv and ("-query" in argv or "-in_pssm" in argv))
                    or ("-in_msa" not in argv
                        and any(word in xinclude.ALIGNMENT_OPTIONS for word in argv))
                    or "-export_search_strategy" in argv
                    or "-import_search_strategy" in argv
                    or query_stdin(row) or process_settings(row)
                    or device_mode(row)):
        return "library-skip", ""
    # The failing devices (/dev/full, RLIMIT_FSIZE with SIGXFSZ ignored) are Linux's.
    if device_mode(row) and not sys.platform.startswith("linux"):
        return "device-skip", ""
    if WINDOWS and windows_cannot(row):
        return "device-skip", ""
    if (files or pssm) and query_stdin(row):
        raise SystemExit(f"{row['row_id']}: a row with files reads no query from standard input")
    # NCBI 2.17.0 and LOSAT run min(N, online CPUs) threads; a row whose NCBI bytes depend on that count has no
    # expectation at a count with no freeze.
    effective = min(threads, online_cpus())
    counts = thread_counts(frozen_id(row)) if row["kind"] == "ncbi" else []
    if effective > 1 and counts and effective not in counts:
        return "threads-skip", f"frozen at 1 and {','.join(map(str, counts))} threads, this run has {effective}"
    command = [str(losat), row["program"], *search_argv(row), "-num_threads", str(threads)]
    # An RPS row runs with BLASTDB the inflated database (`inflate_rps`), its files rows as any other.
    db_dir = inflate_rps(row["db"], rps_dir_token(row)) if rps_cell(row["db"]) is not None else None
    # Read before the run: the RPS row's directory is removed after it.
    list_paths = alias_list_paths(row, db_dir) if WINDOWS else {}

    def in_losat_words(ncbi: bytes) -> bytes:
        """NCBI's frozen bytes (standard output or error) in LOSAT's words (AGENTS.md rule 8,
        `losat_wording.losat_output_bytes`: standard error's posts of a binary archive's stream move with the
        archive's longer `ident`). A row that keeps the database's directory as `{db_dir}` is mapped with this
        run's directory in the token's place, as NCBI's run wrote it: the mapping re-wraps an ASN.1 text string
        by its length. On Windows the bytes are first put in Windows' form (`windows_text`)."""
        if WINDOWS:
            ncbi = windows_text(ncbi, list_paths, argv)
        words = losat_wording.losat_output_bytes
        if db_dir is not None and rps_dir_token(row):
            path = str(db_dir).encode()
            return words(ncbi.replace(b"{db_dir}", path)).replace(path, b"{db_dir}")
        if cwd_dir_token(row):
            path = str(row_cwd(row).resolve()).encode()
            return words(ncbi.replace(b"{cwd}", path)).replace(path, b"{cwd}")
        return words(ncbi)

    run_env = row_env(row, env) if db_dir is None else rps_env(row, env, db_dir)
    try:
        if files:
            written = xinclude.run_with_files(command, row["row_id"], row["outfmt"], cwd=row_cwd(row),
                                              env=run_env, timeout=TIMEOUT)
            run = written.run
        elif pssm:
            pssms = xinclude.run_with_pssm(command, row["row_id"], xinclude.files_kind(row), cwd=row_cwd(row),
                                           env=run_env, timeout=TIMEOUT)
            run = pssms.run
        elif device_mode(row):
            landed = (FROZEN / f"{frozen_id(row)}.out").read_bytes()
            run = run_on_device(row, command, run_env, growth=device_growth(row, landed, in_losat_words))
        else:
            run = run_search(command, row, cwd=row_cwd(row), env=run_env, timeout=TIMEOUT)
    finally:
        if db_dir is not None:
            shutil.rmtree(db_dir, ignore_errors=True)
    if db_dir is not None and rps_dir_token(row):
        run.stdout = run.stdout.replace(str(db_dir).encode(), b"{db_dir}")
        run.stderr = run.stderr.replace(str(db_dir).encode(), b"{db_dir}")
    if cwd_dir_token(row):
        cwd_bytes = str(row_cwd(row).resolve()).encode()
        run.stdout = run.stdout.replace(cwd_bytes, b"{cwd}")
        run.stderr = run.stderr.replace(cwd_bytes, b"{cwd}")
    if row["kind"] == "losat-rejection":
        # The library reads the whole query before it searches: a reader error ends the call before
        # the batch that the command line refuses, with the reader's message.
        if library and run.returncode != 0 and run.stdout == b"" \
                and run.stderr.startswith(losat_wording.QUERY_ERROR) and expected_text(row, library).encode() not in run.stderr:
            return "library-input-error", ""
        problems = []
        if status_differs(run.returncode, int(row["rc"]), library):
            problems.append(f"exit {run.returncode}, expected {row['rc']}")
        # Both paths write the same bytes before a refusal (the library writes to its writers as the
        # command line does, BLASTX's XML documents through `blast_xml::documents_may_refuse`, and
        # keeps what was written before an error, `api::run`): none for most rows; what NCBI wrote
        # before its failing step for the others, whose stdout cells hold NCBI's frozen stdout or a
        # near row's (blastx's `db.x2g.*` and the refusals after the outfmt 0-4 prolog that BLASTP,
        # PSIBLAST, RPSBLAST and TBLASTN write before their first batch, `ncbi-near:`: the prolog; the
        # refusals at a later query batch, as tblastn's `db.xs.tblastn.bat.*`: the reports of the
        # query batches before; psiblast's PSSM file and rounds rows, which the library skips).
        if files:
            if near_row_id(row):
                problems += rejection_side_problems(row, written, first_difference)
            else:
                # Outfmt 13 and 14: NCBI's master and side files of the row's command (`rejection_files`).
                problems += xinclude.problems(written, row, FROZEN, first_difference)
        elif row["stdout_bytes"]:
            out = expected_stdout(row)
            if sha256(out) != row["stdout_sha256"] or len(out) != int(row["stdout_bytes"]):
                problems.append("frozen .out does not match the manifest")
            expected_out, observed_out = in_losat_words(out), run.stdout
            if is_sam_outfmt(row["outfmt"]):
                expected_out, observed_out = strip_sam_cl(expected_out), strip_sam_cl(observed_out)
            if observed_out != expected_out:
                problems.append("stdout " + first_difference(expected_out, observed_out))
        elif run.stdout:
            problems.append(f"stdout is not empty ({len(run.stdout)} bytes)")
        if ncbi_stderr(row):
            err = (FROZEN / f"{row['row_id']}.err").read_bytes() if row["stderr_sha256"] else b""
            if (sha256(err) if err else "") != row["stderr_sha256"]:
                problems.append("frozen .err does not match the manifest")
            before = b"".join(run.stderr.splitlines(keepends=True)[:-1])
            expected_before, before = losat_wording.without_short_btd(in_losat_words(err), before)
            if before != expected_before:
                problems.append("stderr before the refusal " + first_difference(expected_before, before))
        expected = expected_text(row, library)
        if expected.encode() not in run.stderr:
            problems.append(f"stderr lacks {expected!r}: {run.stderr.decode(errors='replace').strip()[:150]!r}")
        if pssm and (pssms.files or pssms.stray):
            problems.append(f"a refused run wrote {[name for name, _ in pssms.files] + pssms.stray}")
        return ("differs", "; ".join(problems)) if problems else ("rejection", "")
    out = (FROZEN / f"{frozen_id(row)}.out").read_bytes()
    err_path = FROZEN / f"{frozen_id(row)}.err"
    err = err_path.read_bytes() if row["stderr_sha256"] else b""
    # The manifest's hashes are those of the 1-thread files (checked below); the bytes and the exit status that the
    # run must have are its thread count's freeze.
    expected_rc, threaded_out, threaded_err = (read_threads_freeze(frozen_id(row), effective)
                                               if effective in counts else (int(row["rc"]), out, err))
    counted = counted_row(row)
    problems = counted_problems(row) if counted else []
    expected_out_losat = in_losat_words(counted_stdout(row) if counted and not problems else threaded_out)
    expected_err_losat = in_losat_words(threaded_err)
    # A failed write where NCBI's run ends with exit status 0 (`losat_end`, RGCUT-1).
    expected_rc, expected_out_losat, expected_err_losat, write_failure_problem = losat_end(
        row, expected_rc, expected_out_losat, expected_err_losat)
    # LOSAT's one warning of a short taxdb.btd, also where standard error lands in the report.
    expected_err_losat, run.stderr = losat_wording.without_short_btd(expected_err_losat, run.stderr)
    if not files:
        expected_out_losat, run.stdout = losat_wording.without_short_btd(expected_out_losat, run.stdout)
    # The library reads the whole query before it searches: a reader error ends the call there,
    # with the command line's message of it, before the reports of the batches before it.
    if library and run.returncode != 0 and expected_rc != 0 and run.stdout == b"" \
            and run.stderr.startswith(losat_wording.QUERY_ERROR) and run.stderr in expected_err_losat:
        return "library-input-error", ""
    # A copy row's expectation is the cut of its frozen whole NCBI output (`copy_row_problems`).
    if copies_cell(row) is not None:
        problems += copy_row_problems(row)
    if write_failure_problem:
        problems.append(write_failure_problem)
    if files:
        problems += xinclude.problems(written, row, FROZEN, first_difference)
    elif sha256(out) != row["stdout_sha256"] or len(out) != int(row["stdout_bytes"]):
        problems.append("frozen .out does not match the manifest")
    if (sha256(err) if err else "") != row["stderr_sha256"] or err_path.exists() != bool(row["stderr_sha256"]):
        problems.append("frozen .err does not match the manifest")
    if status_differs(run.returncode, expected_rc, library):
        problems.append(f"exit {run.returncode}, expected {expected_rc}: {run.stderr.decode(errors='replace').strip()[:150]!r}")
    # A SAM row differs in the command line of the @PG line only (`strip_sam_cl`).
    if not files:
        expected_out, observed_out = (expected_out_losat, run.stdout)
        if is_sam_outfmt(row["outfmt"]):
            expected_out, observed_out = strip_sam_cl(expected_out_losat), strip_sam_cl(run.stdout)
        if observed_out != expected_out:
            problems.append("stdout " + first_difference(expected_out, observed_out))
    if run.stderr != expected_err_losat:
        problems.append("stderr " + first_difference(expected_err_losat, run.stderr))
    if pssm:
        problems += xinclude.pssm_problems(pssms, row, FROZEN, first_difference)
    if problems:
        return "differs", "; ".join(problems)
    return "same", ""


def check(args: argparse.Namespace) -> int:
    refuse_engine_ncbirc()
    home = tempfile.TemporaryDirectory(prefix="db_search_home_")
    # The environment the rows were frozen in (`freeze`), for every row.
    env = ncbi_env(clean_env(dict(os.environ), home.name))
    # Absolute, as a `cwd=` row runs in another directory (`row_cwd`).
    losat = args.losat.resolve()
    rows = read_manifest()[1]
    stray = stray_thread_freezes(rows)
    if stray:
        raise SystemExit(f"{len(stray)} files under {FROZEN} that are no N-thread freeze (stray_thread_freezes): "
                         + "; ".join(stray[:20]) + (" ..." if len(stray) > 20 else ""))
    lines, bad, skipped = [], 0, 0
    rows = [row for row in rows if selected(row, args)]
    # The rows with a `mem: N GiB` part after the others, in their order (`mem_gib`; the module's docstring).
    rows.sort(key=lambda row: mem_gib(row) is not None)
    for row in rows:
        status, detail = check_row(row, losat, args.threads, env, args.library)
        bad += status == "differs"
        skipped += status == "threads-skip"
        lines.append(f"{row['row_id']}\t{status}\t{detail}")
    text = "".join(line + "\n" for line in lines)
    sys.stdout.write(text)
    if args.out:
        args.out.write_text(text, encoding="utf-8")
    # `threads_skipped`: the rows that have no expectation at this run's thread count (`threads-skip`), so that a
    # run on fewer online CPUs than a freeze's N shows what it did not compare.
    print(f"# rows={len(lines)} differing={bad} threads={args.threads} threads_skipped={skipped}")
    return 1 if bad else 0


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--rows-dir", type=Path,
                        help="rows outside the harness, which CI does not run (a branch's rows before its code lands): a "
                             "directory with a file for each program as in db_search_manifest, its frozen bytes in frozen/")
    sub = parser.add_subparsers(dest="command", required=True)
    fz = sub.add_parser("freeze", help="run NCBI and write the frozen bytes and the manifest columns")
    fz.add_argument("--ncbi-bin", required=True)
    fz.add_argument("--program", choices=PROGRAMS, default="", help="only the rows of this program (default: all)")
    fz.add_argument("--only", default="")
    fz.add_argument("--threads", type=int, default=1,
                    help="N > 1: only the N-thread freezes of the selected rows (freeze_threads; the manifest stays)")
    fz.add_argument("--valgrind", default="",
                    help="the command before NCBI's for the rows frozen under valgrind (`ncbi-valgrind` in covers)")
    ck = sub.add_parser("check", help="compare LOSAT with the frozen bytes")
    ck.add_argument("--losat", type=Path, required=True)
    ck.add_argument("--threads", type=int, default=1)
    ck.add_argument("--program", choices=PROGRAMS, default="", help="only the rows of this program (default: all)")
    ck.add_argument("--only", default="")
    ck.add_argument("--outfmts", default="",
                    help="only the rows of these output formats, numbers separated by commas (default: all)")
    ck.add_argument("--mem-rows", choices=("all", "skip", "only"), default="all",
                    help="the rows with a `mem: N GiB` part of covers: after the others (all), none (skip) or only "
                         "them (only)")
    ck.add_argument("--out", type=Path)
    ck.add_argument("--library", action="store_true",
                    help="--losat is examples/library_command_line (the search through the library API)")
    pf = sub.add_parser("own-proof", help="the proof of the `ncbi-own` judge: plain `ncbi` rows run with new ids")
    pf.add_argument("--ncbi-bin", required=True)
    pf.add_argument("--program", choices=PROGRAMS, default="", help="only the rows of this program (default: all)")
    pf.add_argument("--only", default="")
    pf.add_argument("--rows", type=Path, help="a file of row ids: only these")
    pf.add_argument("--jobs", type=int, required=True)
    pf.add_argument("--out", required=True)
    args = parser.parse_args()
    if args.rows_dir:
        global MANIFEST, FROZEN
        MANIFEST, FROZEN = args.rows_dir.resolve(), args.rows_dir.resolve() / "frozen"
    no_core_dumps()
    return {"freeze": freeze, "check": check, "own-proof": own_proof}[args.command](args)


if __name__ == "__main__":
    # A detail shows a run's text, which the locale's encoding of a redirected output may not have (Windows).
    sys.stdout.reconfigure(errors="backslashreplace")
    sys.exit(main())
