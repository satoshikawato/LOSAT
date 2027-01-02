# LOSAT -db fixture rows, one file per program and row family files

`<program>.tsv` holds the rows of one program (`blastp blastn tblastn blastx tblastx psiblast deltablast rpsblast rpstblastn`; the `program`
column decides the file), but those of a row family with its own file: `<program>.<family>.tsv` holds the program's rows
`db.<family>.*` (the second word of the row id; for example `blastp.ldo.tsv`, the BLASTP rows `db.ldo.*`). Each row has
one file, decided by its `program` cell and its id. `LOSAT/tests/db_search_fixtures.py` is the one loader: `read_manifest`
reads the files in that program order, each program's file before its family files (by name), each in its own row order,
and refuses a row in another file than its own; `freeze` writes a row back to its file, and writes only the files
whose text it changed (`write_manifest`): freezes of rows of other files in one checkout keep each other's rows, and
where another run wrote such a file after the freeze read it, the freeze stops with an error and writes no manifest file.
Every file starts with the same header line, after its `# Rows ...` comment lines (a comment that describes rows of
several programs is repeated in each of their files); `read_manifest` refuses a comment line after the header line,
where a freeze would move it.
`LOSAT/tests/check_manifest_sizes.py` fails CI when a file passes 512 KiB: move a row family of it, its rows and their
`# Rows` comment lines, to its own file (the loader needs no change).
A `# Rows` line of `blastn`, `blastp`, `rpsblast`, `tblastn` or `tblastx` says what NCBI's own run writes. A row of these programs that such a
line, a covers cell or an older decision entry names may hold NCBI's run with other ids (`../db_search/README.md`, last two
sections), may have lost its `.reject` ending, or may be gone: #2579, #2700, #2709 and #2736 took out the rows that tested the same thing
as another one.

Columns: row_id, program, kind, db, query, extra_args, outfmt, rc, stdout_sha256, stdout_bytes, stderr_sha256, covers,
and for the rows of outfmt 13 and 14 and psiblast's PSSM files two more, files and side_sha256 (a row without them has
12 cells; `xinclude_fixtures.py` says what they mean).

- `kind ncbi`: stdout, stderr and exit status (rc) equal the frozen bytes of NCBI BLAST+ 2.17.0
  `PROGRAM -db ... -num_threads 1` (`LOSAT/tests/fixtures/db_search/<row_id>.out`, `.err` when stderr is not empty).
  Where NCBI's bytes or exit status at `-num_threads N` (N > 1) are not its 1-thread ones, the row also has an
  N-thread freeze, `LOSAT/tests/fixtures/db_search/n<N>/<row_id>.out`, `.err` (when stderr is not empty) and `.rc`
  (the exit status), with no manifest column: `check` at N threads compares stdout, stderr and the exit status with
  it, at the run's thread count min(N, online CPUs), which NCBI 2.17.0 and LOSAT both run (so a 4-CPU CI runner and a
  larger host compare with the same freeze); a check at another count than 1 or a frozen N is `threads-skip`.
  `db_search_fixtures.py freeze --threads N` writes them (three NCBI runs that must agree; the master, side and PSSM
  files must be the 1-thread ones) and removes them where NCBI's N-thread run is its 1-thread run; a plain `freeze`
  refreezes them. The rows of rpsblast and rpstblastn (NCBI's `-num_threads 1` output at every count), copy, device,
  valgrind and near rows and `-subject` searches (NCBI runs them on one thread) have none.
  Both freezes read NCBI's stdout and stderr with the source path of the Bioconda build of NCBI 2.17.0
  (`/opt/conda/conda-bld/blast_<n>/work/c++/`, as on ws) rewritten to the release tree's (`db_search_fixtures.release_tree`), so
  that a freeze with either build compares and writes the same bytes.
  Four rules of the N-thread freezes (`db_search_fixtures.py`, module docstring):
  - A covers part ` | ncbi-threads: 1` records a row where NCBI's run at `-num_threads N` ends by a signal or its
    three runs differ (an NCBI-defect exception that PD-LOSAT-NCBI-DEFECTS must list): the row keeps the 1-thread
    expectation at every count, `freeze --threads N` does not run it, and `check` refuses an `n<N>` file of it.
    Without the record, such a run (or a signal) makes `freeze --threads N` exit non-zero after the other rows, naming each such row and the exception (it leaves that row's `n<N>` files as they are).
  - A plain `freeze` (no `--threads`) refreezes the N-thread freezes of the rows it selects, each at its own N,
    which NCBI runs only with N online CPUs. If a selected `ncbi` row has an `n<N>` with N above the host's online
    CPUs, `freeze` stops before any run and writes nothing, and lists the rows: freeze them on a host with N CPUs,
    or leave them out with `--program` or `--only`.
  - `check` refuses to start (before any row) when `fixtures/db_search/n<N>/` holds a stray file: a file of no
    manifest row, of a row of the contract above (copy, near, device, valgrind, rps, `-subject`, `ncbi-threads: 1`,
    rejection), a file that is not `<row_id>.out`, `.err` or `.rc`, or a freeze without its `.out` or `.rc`.
  - `check`'s last line ends `threads_skipped=K`: the number of rows with no expectation at the run's thread count
    (`threads-skip`; a row with an `n4` freeze, checked with `--threads 4` on a host with 2 CPUs, is skipped, not run). A run that
    skips rows says so, and `ci_fast_regressions.py` prints them as `threads-skip` lines and in its summary.
- `kind ncbi` with `ncbi-near: ROW_ID` in covers (after a ` | `): the expectation is the frozen bytes and columns of the
  `ncbi` row ROW_ID, NCBI's run of a near input (the mask one letter shorter, in TBLASTN and TBLASTX the fewest bases
  after which every reading frame keeps a letter after its part, for exception 21 with the freed letters stored as `X`
  or `N`; for exception 3 the same volume with zero bytes after its last memory page; for exception 19 the hit list
  size 1073741798; for exception 27 the database with the short mask dropped and its bases stored as `N`; for
  exception 31 a PSSM file's gapped Lambda of 8e-9, in outfmt 7, which prints no Lambda; for exception 37 the letters
  of a DELTABLAST `-query_loc` range as a query of their own, in fields that read no query letter; for exception 39
  `-max_hsps 1` in outfmt 18 for a sequence with a definition line without a Seq-id; for exception #2724 the same
  queries in one query chunk), where NCBI's own
  run of the row reaches an approved NCBI defect (PD-LOSAT-NCBI-DEFECTS exceptions 13, 21, 3, 19, 27, 31, 35, 37, 39
  and #2724);
  `freeze` copies ROW_ID's columns, and for a row with PSSM files ROW_ID's `side_sha256` and frozen PSSM files under
  the row's own names, and runs nothing.
- `kind ncbi` with a part ` | ncbi-own: SIDE` of covers: the row's ids meet (two database records, or a query and a
  database record, have ids that match), where NCBI shows one sequence's title, length or letters for a hit of the
  other and LOSAT shows the sequence that was hit (`AGENTS.md` rule 3). The expectation is NCBI's run of the same
  search with ids that meet nothing, the old ids put back in its output (`ncbi_own.py`, whose docstring has the rules).
  SIDE says whose ids are new: `query`, `db` (the database's records or the `-subject` file's) or `both`. `freeze` makes
  the inputs with new ids (a database again with makeblastdb, from its own records), runs NCBI three times (as the row
  is, and with two sets of new ids, which must give one output) and freezes that output as for any `ncbi` row. `check`
  compares as for any `ncbi` row, on every machine, at every thread count with the 1-thread bytes.
  `freeze` stops with the reason where a row cannot be judged this way:
  - by its cells: outfmt 8, 9, 11, 12 and 19 to 21, strategy files, PSSM files with ids, a query that is no FASTA file on
    the side `query`, and on the side `db` id lists and a profile database;
  - by its inputs: a database whose ids cannot be read (volumes that share one id index, an alias file with an unknown
    key), or that makeblastdb does not write again byte for byte from its records; an accession without a type whose
    digits say its database (`CAD29850.1`); too few free ids of the same form; ids that still meet with the new ids
    (those of a side that keeps its ids, or a query file that is the `-subject` file too: give one of them as a copy),
    where one text as accession, name, `lcl` or PDB id counts as one id, whatever the types, and an id of another type
    (`gnl`, `gi`, `bbm`, ...) only with one of its own type;
  - by NCBI's runs: a message that names an id, two outputs that differ, and a run with new ids that ends with an error,
    writes a message that the plain run does not write, shows a hit of length 0, or says that it left one out: NCBI does
    not find a sequence by its own id there either, so its run is no expectation. A table with neither `length` nor `slen`
    runs once more with `slen` for each set of new ids: an error or a hit of length 0 there refuses the row, also where
    the old ids give the same. outfmt 15 and 18 can leave a hit out without saying so: freeze the same search in outfmt 5
    too, and mark the row `ncbi-own` only if that is not refused.
  The judge decides which sequence's id, title, length and letters a hit shows. Where the new ids also change which hits
  NCBI joins, or its statistics (NCBI joins neighbouring hits whose ids match; two queries with one id), the row is no
  `ncbi-own` row until the cause is read in NCBI's source: compare the new freeze with NCBI's plain output first.
  `db_search_fixtures.py own-proof --ncbi-bin DIR --jobs N --out FILE` proves the judge: it runs plain `ncbi` rows this way
  (`--program`, `--only`, `--rows FILE`) and compares with their frozen bytes, which must be the same where no id meets
  another (`apart`; `meet`: an id text occurs twice). It gives new ids to both sides where it can, else to the query or
  the database alone. No CI job runs it, since it needs NCBI BLAST+.
  `db_search_fixtures.py --rows-dir DIR freeze|check ...` takes the rows from DIR instead (a file for each program as here,
  its frozen bytes in DIR/frozen/): rows that CI must not run yet, because the code that they need is not on the branch.
- `kind ncbi` with a part ` | ncbi-changed: TEXT` of covers: NCBI's own run of the row writes other bytes because its
  lookup of a hit by id fails or finds another record, and the judge above refuses the row. The expectation is NCBI's
  run after the change that TEXT names, undone in its output: every database built in version 4 (each volume then
  has its own id index, so no volume without an accession table stops the lookup), with or without new ids; a
  database without an accession table built again with one; an alias file without its range or list; one id written in a form that NCBI finds; or new ids for a
  search that the judge does not take (outfmt 11 and 20, a strategy file, an id that `-show_gis` writes against the title). `NCBI's bytes without ...` as TEXT: only the
  line of standard error that it names is left out (LOSAT has read the sequence that NCBI's prefetch could not find). The
  same part is on a row of PHI-BLAST where a query without letters comes before another one: NCBI writes the later
  query's hits under the empty one, or leaves out the later query's report (`db.phi.msg.o.0`) or its error
  (`db.phi.msg.whole.7`), so the expectation is put together from the NCBI runs that TEXT names, with the numbers of the
  queries counted again and the head of outfmt 5 (its query is the file's first) from NCBI's run of the file as it is
  (`PD-LOSAT-NCBI-DEFECTS`). A
  `losat-rejection` row can have the part too, beside `ncbi-first: N bytes`: its standard output is then the first N bytes of
  that run. `freeze` keeps such a row's files and cells, `own-proof` and `freeze --threads N` leave it out, and `check` compares as for any
  `ncbi` row, at every thread count with the 1-thread bytes.
- `kind ncbi` with a part ` | ncbi-valgrind` of covers: the frozen bytes are NCBI's run under valgrind memcheck, where
  NCBI's native run reads past its buffers or uses uninitialised memory. Where those bytes reach the run, NCBI may crash
  or write bytes that the heap's layout decides, which the environment moves (for example one-hit gapped starts in
  `BlastGetStartForGappedAlignment`, PD-LOSAT-NCBI-DEFECTS exception 3; with `-db_hard_mask`, the traceback's
  `ALIGN_EX`); where the source shows that they cannot change the output (for example with `-db_hard_mask`,
  `Blast_HSPListsMerge`, `Blast_SemiGappedAlign` and reads past a block in the preliminary search; the organism report
  of `-outfmt 18`), the row is frozen under valgrind all the same. Each file's comment lines name its rows' sites. A row
  is `ncbi-valgrind` when memcheck (`valgrind -q`) reports an error in NCBI's run of it and valgrind's exit status,
  stdout, stderr and files are the frozen ones; a row whose memcheck run is clean stays native, even where valgrind's
  stdout differs (valgrind's floating point can change the last digit of a real number). A row with a memcheck error
  whose valgrind exit status, stdout, stderr or files are not the frozen ones (valgrind's run crashes there, or its
  floating point changes the bytes) stays native until its cause is read, and stays native where the reading shows that
  the bytes read cannot change NCBI's output (the rows `db.t5b.*` whose taxonomy database NCBI reads past its mapping,
  PD-LOSAT-NCBI-DEFECTS exception 14, where valgrind's run crashes; rows that valgrind's floating point alone changes);
  the file's comment lines name it. `freeze` runs an `ncbi-valgrind` row only with `--valgrind CMD` (for example
  `--valgrind "valgrind -q --log-file=/dev/null"`) and otherwise keeps its columns and files.
- `kind ncbi` with `ncbi-stack: unlimited` in covers: `freeze` runs NCBI with no stack limit, where its default 8 MiB
  stack overflows on a PSSM's values nested thousands of levels deep (PD-LOSAT-NCBI-DEFECTS exception 15); `check`
  runs LOSAT as for any row.
- `kind ncbi` with `device: MODE` in covers (Linux only; line RG item T6a fix 1; the rows `db.device.*` of
  `<program>.device.tsv`): the report goes to a device that fails, and the expectation is NCBI's exit status and
  stderr and the bytes that reached the device (`<row_id>.out`). MODE `stdout-full`: standard output is /dev/full;
  `out-full`: `-out /dev/full`; `fsize=N`: `-out` a temporary file under `RLIMIT_FSIZE` N, SIGXFSZ ignored (the
  write past N bytes fails with EFBIG); `check` gives LOSAT's file N plus the bytes that LOSAT's words add to NCBI's
  frozen bytes (`device_growth`: LOSAT's version statement moves the same point of the report that far). Inputs: each program's base search (blastn nslice, blastp prot_v5, tblastn
  tslice, blastx bslice, tblastx xslice; formats 0, 5-12, 15-18 where LOSAT dev and NCBI agree without a device; SAM
  only for blastn) with stdout-full, out-full and `fsize` of half the report (at most 100000) and of its size minus 1
  (where the report is at most 100001 bytes), and for outfmt 0 inside the last query footer, and just inside and 20
  bytes after the epilog's flushed line feeds; `dev_nw.fna` (a warning for an all-N query between two queries, also
  with BATCH_SIZE=1; outfmt 6, 7, 10); `dev_pblk.faa` (1000 copies of p3.faa's first record, 61,000 letters) against
  `-subject dev_psubj.faa` (prot_v5 as FASTA; outfmt 0, 5, 8, 9, 12 with `fsize` 100000); and outfmt 16 with
  `-subject` (`dev_nsubj.fna`, `dev_psubj.faa`; out-full and half). Frozen files stay at or below 100 KB.
  Fix 3 (2026-11-22) adds the modes `stdout-fsize=N` (standard output a file limited to N bytes, no `-out`),
  `stdout-stderr-fsize=N` (standard output and standard error one such file, `> file 2>&1`), `stderr-full`
  (standard error /dev/full), and `stdout-closed` / `stderr-closed` (a pipe whose reader closed: LOSAT only, NCBI is
  ended by SIGPIPE; the expectation is the `ncbi-near` row of the full device, PD-LOSAT-CLI-NONSEARCH-DIFFERENCES
  exception 5), and rows (`<program>.device.tsv`, psiblast, rpsblast and rpstblastn files new): psiblast
  `Search has CONVERGED!` limits (`paja`, `tk.faa` 2 rounds and `tk_o.faa` 3 rounds; outfmt 0, 6, 7) and its warnings
  on a failed standard error; rpsblast and rpstblastn on each device; tblastx and rpstblastn outfmt 6 at 4,096,
  8,191 and 8,192 bytes on a file and on standard output; the review's outfmt 0 exit transitions on standard output
  (`dev_nm.fna` against `of18/ns_ids` with `-task blastn`, `dev_pm.faa` against `of18/ps_ids`), each boundary on
  both sides; `dev_nw.fna`'s warning on a failed standard error and in one limited file with the report; a strategy
  file that LOSAT refuses on a device that fails at NCBI's prolog, in every program; and closed pipes for formats 0, 5, 6, 11 (and
  blastn's 17).
  Line RG item T8f (2026-11-28, R2 2026-11-29) adds the rows `db.device.*.apost.*` (out-full and deltablast's
  round-2 `Close`-only `fsize=80477`, outfmt 11, all nine search programs; `tests/db_search/apost`, README.md there)
  and `db.dl.apost.*` (`deltablast.tsv`): a query or subject title with a byte that the archive's stream replaces,
  whose 803.7 post the error archive holds where the archive's write throws (with a strategy, over two query batches,
  and over psiblast's and deltablast's queries and rounds, where an archive that was written drops it except in
  deltablast's PSSM rounds 2+, which omit messages and skip `ResetMessages`, keeping posts for a later archive or
  trailing error archive).
- `kind ncbi` with a part ` | ncbi-pident` of covers (a counted row): `nident` is the only column of the alignment in
  the row's table (outfmt 6, 7 or 10), and NCBI prints 0 for HSPs that its engine counted without their masked letters
  or not at all (`docs/product_decisions/PD-LOSAT-NCBI-DEFECTS.md` and its fragments, `nident` as the only column of the
  alignment). `<row_id>.out`, `.err` and the cells stay NCBI's run of the row. `<row_id>.pident.out` is NCBI's run of the
  row with `pident` as one more, last column (of a row that is also `ncbi-own`: NCBI's run with the new ids);
  the expectation of standard output is that file without the column, the
  rest is the row's own. `check` fails the row where the two outputs differ in anything but `nident`, `frames` and
  `sframe` of the rows in which NCBI's `nident` is 0, or not at all, and where `side_sha256` is not
  `.pident.out=<SHA-256>` of that file. `freeze` makes both runs and writes the cell. With ` | ncbi-pident but lines
  N[,N...]` those lines of standard output stay NCBI's: two Seq-ids meet there, and one of NCBI's two
  runs counts another record's letters.
- `kind ncbi` with `ncbi-copies: PATH [NAME=VALUE ...]` in covers (a copy row; up to a ` | ` or the end): the
  expectation is made from NCBI's run on the oracle query file PATH (relative to LOSAT/) in place of the row's query
  file. With unified P-values (`blastp -comp_based_stats 1u`, `2u`, `3u`) NCBI BLAST+ 2.17.0 adjusts a query's E-values
  with the values of the next query of its batch and, for a batch's last query, with bytes past its array that change
  from run to run; LOSAT uses the query's own (`PD-LOSAT-NCBI-DEFECTS #2724`). In PATH each query is followed by a copy
  of itself (its residues under an id that starts with `COPY`: `>COPY`, `>COPY2`), whose values are the query's own, so
  each original's report is NCBI's with its own values. The batches of the oracle run without the copies are those of
  LOSAT's run, and each ends with a copy (a batch takes queries while the sum of their lengths is below BATCH_SIZE,
  10000 for BLASTP; the query that brings it there ends it). The `NAME=VALUE` words set the oracle run's environment in
  place of the row's words of those names (BATCH_SIZE). Each batch of both runs is searched in one chunk: NCBI splits a
  batch of L residues into L / (CHUNK_SIZE - OVERLAP_CHUNK_SIZE) chunks when that is 2 or more (10000 and 100 by
  default, so from 19,800 residues), the copies would move the split, and the split can change the preliminary hits. The
  loader checks both files (`copy_oracle_problems`). `freeze` runs NCBI `-num_threads 1` on PATH (exit 0, or it stops),
  keeps the whole stdout unchanged as `<row_id>.copies.out`, writes its stderr without the copies' warnings as
  `<row_id>.err` (`cut_copies_stderr`: the warnings `Query_N TITLE: ...` of the original queries are counted again) and
  writes as `<row_id>.out` (and the row's cells; rc 0) the cut of the stdout by a fixed rule (`cut_copies`):
  - outfmt 6: the lines whose first field (the query id) starts with `COPY` are left out;
  - outfmt 7: each copy's block (its `# BLASTP 2.17.0+` line up to the next such line or the final line) is left out,
    and the final line `# BLAST processed N queries` gets N lowered by the number of copies;
  - outfmt 0: each copy's report (its `Query= COPY` line up to the next `Query= ` line or, for the last query, up to
    the final `  Database: ` block) is left out;
  - outfmt 5: each copy's `<Iteration>` element is left out, and the elements kept are numbered from 1 again
    (`<Iteration_iter-num>`, and the `Query_N` of `<Iteration_query-ID>` and of `<Iteration_message>`, a warning of the
    query);
  - any other outfmt, a custom field list, another program or kind: the loader refuses the row.

  Those numbers are the only bytes of NCBI's output that the cut rewrites. The report of a copy that ends a batch
  changes from run to run; a later `freeze` keeps the frozen `<row_id>.copies.out` when its cut is the new run's cut (so a
  freeze of an unchanged expectation leaves the files as they are).

  A hit list that fills does not limit a copy row (`-max_target_seqs`, `-num_descriptions` and `-num_alignments` are
  allowed). NCBI's composition-based redo takes the matches in the order of their queries and ends the remaining ones
  early (`BlastCompo_EarlyTermination`) only while the list of every query of the batch is full; the lists of the
  queries after the one in work are still empty. So in the oracle run no match of an original query is ended early,
  only the copy's matches can be, and the copy's report is cut out. LOSAT ends no match early with unified P-values,
  so the cut is its expectation also where a list fills. `freeze` prints the number of subjects of each query of the
  oracle output. `check` cuts `<row_id>.copies.out` again and fails the row when that is not `<row_id>.out`, then compares LOSAT's
  run of the row's own query file with `<row_id>.out` as for any `ncbi` row.
- `kind losat-rejection`: LOSAT exits with rc, stdout is empty, stderr contains the text after `expect: ` in covers
  (to a ` | ` or the end), in the library's run (`check --library`) the text after `library-expect: ` where covers has
  one: the library checks an argv before it knows the inputs (`api::validate`), so a refusal that comes from an input's
  word on the command line (NCBI's exclusion of `-phi_pattern` by `-in_msa`) is the library's message of the argv
  alone; the hash columns are empty. A refusal after reports that NCBI writes too has stdout
  cells: NCBI's stdout of the same command, or with `ncbi-near: ROW_ID` that of the `ncbi` row ROW_ID of the same
  outfmt (a near input that NCBI runs to its end, for example the copy row of the batches that LOSAT writes before it
  refuses, or line WQA D10's near input, whose refused batch NCBI's reader stops at), and with
  `ncbi-near: ROW_ID first N bytes` its first N bytes (line RG item T4b-f: where LOSAT refuses after the prolog
  that BLASTP, PSIBLAST, RPSBLAST and TBLASTN write before their first batch, the prolog of a search of the same
  database and outfmt; rows `db.pro.*` and `db.id.pro.*` are such searches with a query without hits). Where NCBI
  crashes on the row's own command,
  its stdout depends on where the crash cuts it: `freeze` stops on such a run, and the row takes a near row (or has
  empty stdout cells where LOSAT writes nothing before it refuses).
- `db`: path relative to LOSAT/ (an empty cell is `-db ""`; names separated by spaces are one `-db` argument;
  `subject:PATH` runs `-subject PATH` in place of `-db`, in any program: the rows of a subject set, such as psiblast's
  losat-rejection row of a subject set whose sequences all have no letters); `extra_args` is split like a shell line;
  `outfmt` is one argument; `stdout_sha256`, `stdout_bytes` and `stderr_sha256` are written by `freeze`.
- A row runs `LOSAT PROGRAM -db DB -query QUERY EXTRA_ARGS -outfmt OUTFMT` from `LOSAT/` (from `LOSAT/DIR` with
  `cwd=DIR`, below).
- `query`: a path relative to LOSAT/; `pssm-gz:PATH` or `pssm:PATH` is a PSSM query (`-in_pssm`), and a psiblast query `msa:PATH` is an alignment query (`-in_msa PATH`, line PS item PS6; the library API's `Inputs::msa`, line LIB item 1.6); `stdin:pipe:PATH`,
  `stdin:file:PATH` or `stdin:empty` is `-query -` with PATH's bytes through a pipe, the file PATH itself, or an empty pipe
  as standard input (`db_search_fixtures.query_stdin`; such a row has no PSSM or XInclude files and the library skips it).
  psiblast's `stdin-msa:pipe:PATH`, `stdin-msa:file:PATH` and `stdin-msa:empty` are the same with `-in_msa -`; `none:` gives no query argument
  at all (a row that tests an option that needs `-in_msa`, `-msa_master_idx` or `-ignore_msa_master` without it). A row with `-msa_master_idx` or `-ignore_msa_master` and no `-in_msa`, or with `-in_msa` and
  `-query` or `-in_pssm`, is `library-skip` (`xinclude_fixtures.ALIGNMENT_OPTIONS`); a row of `-in_msa PATH` runs through the library (`Inputs::msa`).

## Tokens of extra_args that are not arguments

- `NAME=VALUE` with NAME one of `db_search_fixtures.ENV_NAMES`: an environment variable of both programs (NCBI's run
  of `freeze` and LOSAT's of `check`). `BLASTDB=DIR` (the directory of a `taxdb.bti`) and `NCBI=DIR` (the directory of
  `$NCBI/.ncbirc` and of the formatter's `$NCBI/<name>`) are paths relative to LOSAT/; `BATCH_SIZE`, `CHUNK_SIZE`,
  `OVERLAP_CHUNK_SIZE`, `ARCHIVE_FORMAT`, `PRE_FETCH_SEQS_LIMIT`, `BL2SEQ_LEGACY`, `OLD_FSC`, `ADAPTIVE_CBS`, and the
  `-html` formatter's `FMTCFG` (the name of its configuration file in the run directory, default `.ncbirc`) and
  `NCBI_DONT_USE_NCBIRC` are values as they are (NCBI
  reference: `align_format_util.cpp:3383-3415`, `CAlignFormatUtil::InitConfig`). The caller's own variables of these
  names (and every NCBI* and BLAST*) are dropped first (`clean_env`).
- `cwd=DIR` (lower case: neither an argument nor a variable): the row runs in `LOSAT/DIR` in place of `LOSAT/`, in
  `freeze` and in `check`. DIR, relative to LOSAT/, holds the row's `.ncbirc` and the other files NCBI reads from its
  current directory (the file that FMTCFG names). The row's cells keep every path relative to LOSAT/; the programs get
  them relative to DIR (`os.path.relpath`): each name of the `db` cell, the PATH of `subject:PATH`, the query, and the
  values of `BLASTDB=` and `NCBI=`. So the argv's text is the same on every machine: NCBI writes the `-db` text into
  the `[LOCAL_ID] TOOL_URL` link (`db_name`), and an absolute path would put the checkout's path into the frozen bytes.
  Not taken: absolute paths (bytes of one machine), paths relative to DIR in the cells (every reader counts on paths
  relative to LOSAT/), a temporary directory with copies of the files (absolute paths again), a new column (a new
  header for every file and every reader). A `cwd=` row with a PSSM, alignment, standard-input or `none:` query, a
  `files` column or a path under `tests/` in extra_args (an argument that would not be rebased) is refused; an `rps-gz:`
  db cell is taken (its names are databases of the inflated directory, not paths). `freeze`
  and `check` refuse to start when `LOSAT/.ncbirc` exists (it would change every row).
- `path: {cwd}` in `covers` (after a ` | `, as `path: {db_dir}` is for inflated `rps-gz:` directories):
  the row's error or output names its run directory (`row_cwd`, resolved); `freeze` writes that path
  as `{cwd}`, and `check` replaces the current run directory with `{cwd}` before comparing.

## Who runs which rows

- `db_search_fixtures.py check` (and `freeze`): every row, the `cwd=` and `NAME=VALUE` rows included;
  `ci_fast_regressions.py` runs it for every program at 1 and 4 threads (at 4 with the 4-thread freezes where rows have
  them), and the `losat-gates` skill uses the same
  checkers.
- `db_search_fixtures.py check --library` (`examples/library_command_line`, the library API): `library-skip` for the
  rows of `-help`, those with both `-query` and `-in_pssm`, those with `-in_msa` and `-query` or
  `-in_pssm`, those with the alignment's master options and no `-in_msa`, those with `-export_search_strategy`, those
  with a standard-input query, and those with `cwd=` or a token of `PROCESS_SETTINGS` (FMTCFG, NCBI, NCBI_DONT_USE_NCBIRC): the API's contract
  (`LOSAT/src/api/mod.rs:78-86`) names what a call reads of its process, and these formatter settings are not among
  them; the library's host, LOSAT Web, runs `-html` with an empty environment and a run directory of the files that
  the argv names (`docs/web/abi_v2.md` §3), so no Web run has them.
- `check_wasm_threading.py`: a few rows by id, every psiblast row (`psiblast.html.tsv` included), blastx's rows of outfmt 5 and 13 to 16, and rpstblastn's rows of outfmt 5 and 13 to 16 (including its piped and regular-file standard-input query rows); no row of
  outfmt 0 to 4 or 18 (the `-html` rows) of the other blast programs (rpsblast has none there).
- The Rust tests that read this directory read named program files (`blastp.tsv`, `psiblast.tsv`, `blastx.tsv`,
  `tblastn.tsv`, `tblastx.tsv`) and select their own rows, never a family file such as `<program>.html.tsv`;
  `check_manifest_sizes.py` checks the size of every file.
