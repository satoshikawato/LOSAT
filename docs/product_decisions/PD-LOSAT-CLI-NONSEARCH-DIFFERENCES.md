# Product Decision: CLI behaviour outside the search results

New entries go into `PD-LOSAT-CLI-NONSEARCH-DIFFERENCES.d/<pull request number>.md`, one file per pull request ([README.md](README.md)); this file takes none.

- Decision ID: `PD-LOSAT-CLI-NONSEARCH-DIFFERENCES`
- Version: 1.56 (pending: the Owner's review of exception 14 and of exception 12's prefixes, line NW2's pull request)
- Date: 2026-10-02 (1.0); 1.1 the same day (exception 5, Session S07+++b); 1.2 the same day
  (the timing of a closed pipe, exceptions 3 and 5, Session S07+++b); 1.3 2026-10-03
  (exception 6, a standard output closed at the start, Session S08b); 1.4 2026-10-05 (NCBI
  C++ Toolkit words in an option's value, Session S08+b, plan DW-19); 1.5 2026-10-25
  (exception 7, a failed write to a side file of outfmt 13 or 14, recorded for the v0.2.0 release;
  Owner-delegated, standing instruction 2026-09-29, restated 2026-10-07); 1.6 2026-11-03
  (exception 8, a `-query` or `-subject` named `.gz`; the Owner asked for `.gz` inputs on
  2026-11-03, the form is Owner-delegated); 1.7 2026-11-04 (exception 8 also for `.bz2` and
  `.zst`, the Owner's ask of 2026-11-04); 1.8 2026-11-04 (exception 8: the inflated copy is
  made beside the input, the Owner's ask of 2026-11-04; the fallback to `TMPDIR` is
  Owner-delegated); 1.9 2026-11-08 (exception 8: a `.gz` file is read as makeblastdb's
  decompressor reads it, its trailer and header CRC not checked; line GZ); 1.10 2026-11-11
  (`losat rpsbproc` in the scope, exception 9, a failed write of rpsbproc's report; line PS,
  item PS16a, DECISIONS 27 of its task record; Owner-delegated, standing instruction
  2026-09-29, restated 2026-10-07); 1.11 2026-11-12 (`-logfile` and `-conffile` run on the command
  line as in NCBI, line RG item E1, after the Owner's ask of 2026-11-12 to add the features NCBI
  has and LOSAT lacked); 1.12 2026-11-13 (`-dryrun` runs on the command line as in NCBI, line RG
  item E1b, the same ask); 1.13 2026-11-13 (`losat blastdbcmd` and `losat dustmasker` in the
  scope, exception 10, a closed pipe; line RG, item K1, RG DECISIONS K1-8; Owner-delegated,
  standing instruction 2026-09-29, restated 2026-10-07); 1.14 2026-11-13 (exception 10:
  blastdbcmd's retrieval goes on after a failed write and its `-metadata` refuses one; line RG,
  item K1b, RG DECISIONS K1b-3; Owner-delegated, the same standing instruction); 1.15 2026-11-13
  (`-logfile`, `-conffile` and `-dryrun` run on the command line of `losat rpsbproc` as in NCBI's
  rpsbproc 0.5.1, line RG item E1c, the ask of 2026-11-12); 1.16 2026-11-13 (`losat segmasker`
  in the scope and in exception 10; line RG, item K2, RG DECISIONS K2-5; Owner-delegated, the
  same standing instruction); 1.17 2026-11-13 (`-help-full` runs in every program as `-help`, and
  the reader stops at a help flag as NCBI's; line RG item E2, the ask of 2026-11-12);
  1.18 2026-11-13 (`losat convert2blastmask` in the scope and in exception 10; line RG, item K3;
  Owner-delegated, the same standing instruction); 1.19 2026-11-13 (the full versions run in every
  program; a failed write of a version or help is dropped as NCBI's, and exception 10 covers a
  closed pipe there; line RG item E3, RG DECISIONS E3-1 to E3-4, Owner-delegated, the same
  standing instruction); 1.20 2026-11-14 (`-xmlhelp` runs on the command line of every program:
  NCBI's XML without the arguments that LOSAT refuses by name, exception 1; line RG item E2x,
  the Owner's choice of 2026-11-13, RG DECISIONS E2x-1); 1.21 2026-11-14 (the library API runs
  `-logfile`, `-conffile` and `-dryrun` as the command line does; line RG item E1w-2, RG DECISIONS
  E1w2-1 to E1w2-11, Owner-delegated, the same standing instruction); 1.22 2026-11-20 (exception
  11, BLASTN's progress bar on a terminal, recorded for the v0.2.0 release on the Owner's choice of
  2026-11-20; the Owner approved its text the same day, with no words: at 14:24 JST the Owner
  pressed "Ready for review" on pull request #1355, which its description named as the Owner's
  decision on the text; the bar is cleared at the end of each batch's search since this version,
  Owner-delegated, the same standing instruction); 1.23 2026-11-20 (exception 12:
  messages in LOSAT's words; the Owner's instruction of 2026-11-20, line NW, NW DECISIONS 1, 5, 6;
  exception 13: the SAM `@PG CL:` tag, recording `docs/decisions/OWNER_DECISIONS.md` entry 7 of
  2026-10-19, Owner-delegated, which said the difference goes into a product decision; found by
  line MAN's review); 1.24 2026-11-21 (`losat windowmasker` in the scope and in exception 10; line
  NP, item M5a; Owner-delegated, the same standing instruction); 1.25 2026-11-21 (exception 14:
  LOSAT's name and version where LOSAT states the running program's version, in the search outputs
  too, and LOSAT's error prefixes; the Owner's 「Q1=B Q2=B」 of 2026-11-21, line NW2, NW2
  DECISIONS 1; the forms, NW2 DECISIONS 2-4, Owner-delegated, the same standing instruction);
  1.26 2026-11-21 (every search call of the library API runs the application start at its
  beginning, as its tool calls and the command line do; line LIB item E1; Owner-delegated,
  standing instruction 2026-09-29, restated 2026-10-07); 1.27 2026-11-22 (exception 2: the memory
  LOSAT uses with more than 64 threads where NCBI's does not grow with `-num_threads`, recorded
  as a known difference for the v0.2.0 release on the Owner's choice of 2026-11-22, line EB,
  EB DECISIONS 55; the Owner approved its text the same day, with no words: at 22:55 JST the
  Owner pressed "Ready for review" on pull request #1484, which its description named as the
  Owner's decision on the text); 1.28 2026-11-23 (exception 10: blastdbcmd's `-metadata` reports
  a failed write as NCBI's serial stream does, no longer refused; line RG item KC-11b, RG
  DECISIONS KC-11b-1; Owner-delegated, standing instruction 2026-09-29, restated 2026-10-07);
  1.29 2026-11-24 (exception 1 keeps only `-xmlhelp`: argument errors and `-help`/`-h` are
  NCBI's, line RG item K4i-2b, RG DECISIONS K4i-2, K4i-2b-1 and K4i-2b-2; Owner-delegated,
  standing instruction 2026-09-29, restated 2026-10-07); 1.30 2026-11-24 (exception 3
  withdrawn: a failed write of outfmt 6, 7 or 10 aborts as NCBI's; exception 7
  withdrawn: a failed write of a side file of outfmt 13 or 14 ends as NCBI's; a failed write to
  standard error is NCBI's, the run goes on; exception 5 for every format of the search programs
  and for their standard error, its timing of 1.2 restated, the Owner's answer A to line RG's T6-Q1 of 2026-11-17; line RG item
  T6a, RG DECISIONS T6-1, T6-2 and T6-3 of 2026-11-17, Owner-delegated, the same standing
  instruction);
  1.31 2026-11-24 (`losat makeblastdb`'s
  log in the scope and in exception 10; the Owner's choice of 2026-11-24, `Q-KD-1=A`, line RG
  item KD; numbered after line RG item T6a's 1.30, first 1.30);
  1.32 2026-11-25 (`losat makembindex` in the scope and in exception 10; line RG item KD, RG
  DECISIONS KD-mbi-pipe-1; Owner-delegated, standing instruction 2026-09-29, restated 2026-10-07);
  1.33 2026-11-26 (`losat cleanup-blastdb-volumes.py` in the scope and in exception 14 for its
  `-version` line `cleanup-blastdb-volumes.py LOSAT 0.2.0` where NCBI prints `1.0`; line RG item
  D2c, RG DECISIONS D2c-1, D2c-2 and D2c-4; Owner-delegated, standing instruction 2026-09-29,
  restated 2026-10-07);
  1.34 2026-11-26 (exception 12: when an exception's message is empty, keep `<code>` as the message
  instead of leaving a blank error line, e.g. `GenCountsException::empty genome` -> `empty genome`;
  line NW-EMP, Owner instruction of 2026-11-26);
  1.35 2026-11-26 (`losat makeprofiledb` in the scope and in exception 10; line RG item KD,
  Owner-delegated, standing instruction 2026-09-29, restated 2026-10-07)
  1.36 2026-11-27 (exception 10: the tools end at NCBI's write that meets the closed pipe, through
  NCBI's stream of their output, so the lines NCBI wrote before that write are written; line RG
  item T8a, RG DECISIONS T8-1; Owner-delegated, the same standing instruction);
  1.37 2026-11-28 (exception 15, unused NCBI C++ Toolkit telemetry, diagnostic, error-handling,
  thread-stack, formatter-debug and object-manager environment variables ignored; Owner instruction
  of 2026-11-28);
  1.38 2026-11-29 (exception 9 withdrawn: a failed write of rpsbproc's report or standard error
  is NCBI's, the later writes dropped and the run going on to its exit status; rpsbproc's closed
  pipe, of its report, its standard error, its version and its help, in exception 10; makeblastdb's
  volume files at a closed pipe of its log as NCBI's, exception 10; line RG item T8b;
  Owner-delegated, the same standing instruction; exception 5's closed standard error also for
  blast_formatter, the Owner's answer Q-T8b-N2=A of 2026-11-28);
  1.39 2026-11-29 (exception 16, `SERIAL_VERIFY_DATA_READ`, `SERIAL_VERIFY_DATA_GET` and
  `SERIAL_VERIFY_DATA_WRITE` ignored; Owner instruction of 2026-11-28);
  1.40 2026-11-30 (exception 10: a `maskinfo_*` object that NCBI's buffer still holds at the serial
  stream's `Close` on a failed output is NCBI's; line WW item WW4f; the Owner's answer of 2026-11-30);
  1.41 2026-11-30, first 1.40 of 2026-11-27 (exception 10: makeprofiledb's database files at a
  closed pipe as NCBI's, and LMDB's lock files left where NCBI's ended process leaves them, makeblastdb's too, line RG item
  T8c; 2026-11-28, the tools' posts to a `-logfile` that is a closed pipe end them there, line RG
  item T8d; Owner-delegated, the same standing instruction; blastdb_aliastool and blastdbcheck named in
  exception 10 with their posts to a closed `-logfile` ending them there, the Owner's answer of
  2026-11-28 13:36 JST, verbatim 「Q-T8d-W=A」; the tools' messages to a standard error that is a
  closed pipe end them there too, line RG item T8c round 3, applying the Owner's rule of
  Q-T8d-W=A, Owner-delegated, the same standing instruction; blastdbcmd writes each `%d` or `%b`
  object at its end as NCBI's, its cost above dev accepted by the Owner, 2026-11-28 13:36 JST,
  verbatim 「Q-T8d-F=A」; makeblastdb's posts to a standard error that is a closed pipe end it there,
  line RG item T8c round 4, Owner-delegated, the same standing instruction; numbered after line RG
  item T8b's 1.38, exception 16's 1.39 and line WW's 1.40, first 1.38); 1.42 2026-12-01 (exception
  13 also for `blast_formatter -outfmt 17`, whose `@PG` line takes the `CL:` tag of the search
  programs' SAM; line RG item F3, review R-5B-1 M-4; Owner-delegated, the same standing instruction,
  recording `docs/decisions/OWNER_DECISIONS.md` entry 7 as 1.23 did);
  1.43 2026-12-01 (exception 2: with `-outfmt 11`, NCBI also puts the `-subject` thread warning and
  the reduced-threads warning in the archive's `messages`, and LOSAT does not; the Owner's answers of
  2026-12-01 21:54 JST, verbatim 「Q-PS-SUBTHR-ARCH=A」, and 2026-12-01 23:11 JST, verbatim
  「すべて推奨通り」 (question `Q-PS-REDUCED-ARCH`, option A, for the second warning); line PS;
  numbered after line RG item F3's 1.42);
  1.44 2026-11-30 (exception 12: a message body that names NCBI's C++ Toolkit reads in LOSAT's
  words, one table of NCBI's texts and LOSAT's; the Owner's answer Q-O3F-TAG = C of 2026-11-30;
  line RG-F3 item TAG-A; numbered after line PS's 1.43);
  1.45 2026-12-02, first 1.40 of 2026-11-29 (exception 5: the search programs and blast_formatter
  make each of NCBI's writes of the report as one write of the device, where NCBI makes it, and an
  object stream's write again at its close, so a closed pipe fails the write that NCBI's run is
  ended at; the timing of version 1.2 restated; line RG item T8e; Owner-delegated, the same
  standing instruction; blast_formatter's cost above dev accepted by the Owner, 2026-12-01 16:36
  JST, verbatim 「推奨通り」 to line RG's question Q-T8e-P4b, option A (task-clock +1.41 % with
  outfmt 8 and +2.19 % with outfmt 11); numbered after line RG-F3 item TAG-A's 1.44, first 1.40);
  1.46 2026-12-04 (exception 12: the messages that start with an NCBI C++ method's name
  (`CSeq_align::GetSeqRange(): Row is empty`) and the getters of NCBI's serial objects
  (`CSeq_id::GetGeneral(): Invalid choice selection: ...`) read in LOSAT's words, in the same
  table, and the test of the table also reads the standard streams that test manifests hold as
  hex or as text; the Owner's answer Q-O3F-TAG = C of 2026-11-30; line RG-F3 item TAG-B);
  1.47 2026-12-04 (exceptions 5 and 17: a failed write of the report of a search program or
  blast_formatter that NCBI BLAST+ 2.17.0 ends with exit code 0 ends LOSAT's run with `BLAST
  failed to write output`, exit code 6; the Owner's decision RGCUT-1 of 2026-12-04, verbatim
  「すべて推奨通り」 to line RG's question Q-RGCUT, option A; line RG-T);
  1.48 2026-12-05 (exception 17: a failed write of psiblast's and deltablast's ASCII PSSM file,
  `-out_ascii_pssm`, which NCBI writes through an `ofstream` it never checks, ends LOSAT's run
  with `BLAST failed to write output`, exit code 6; the same decision RGCUT-1; line RG-T item
  W2d; numbered after 1.47);
  1.49 2026-12-05 (exception 12: the messages that start with an NCBI C++ class's name
  (`CFastaReader: `, `CObjectOStream: `) read in LOSAT's words, in the same table, LOSAT Web's
  scan of a FASTA input included, and the test of the table also reads the `*.exception`
  freezes, the messages of the standard outputs and merged streams, and the streams that the
  manifests without columns of streams and the other text freezes hold; the Owner's answer
  Q-O3F-TAG = C of 2026-11-30; line RG-F3 item TAG-C);
  1.50 2026-12-04 (exceptions 9 and 10: a failed write that is no closed pipe, of a tool's output, of
  a file that it writes by its name or of its `-logfile`, ends a run that NCBI's tool ends with exit
  status 0 with `BLAST failed to write output`, exit status 6; the Owner's decision RGCUT-1 of
  2026-12-04 13:2x JST, verbatim 「すべて推奨通り」 (question Q-RGCUT, option A: a failed run ends with
  an exit status other than 0, the failure's form is not matched to NCBI's); line RG-T item W2a;
  and a closed pipe of their outputs or messages, which ended them with exit status 0, ends so too
  (exception 10 lists the paths not yet so; the Owner's answer of 2026-12-04 16:38 JST, verbatim
  「Q-RGT-PIPE=A」, which replaces the exit status 0 of the Owner's choice Q-KD-1=A of 2026-11-24);
  numbered after line RG-T item W2d's 1.48 and line RG-F3's 1.49, pull request #1923);
  1.51 2026-12-05 (exception 10 and the NCBI C++ Toolkit words: a program's version and help
  texts (`-version`, the full versions, `-help`, `-help-full`, `-h`, `-xmlhelp`), the top level's
  help and version and the names that `--install-shims` made, written to a full disk or to a pipe
  whose reader has closed it, end with `BLAST failed to write output`, exit status 6, where they
  ended with exit status 0; the Owner's decision RGCUT-1 of 2026-12-04 (Q-RGCUT=A) and answer
  「Q-RGT-PIPE=A」 of 2026-12-04 16:38 JST, as in 1.50; line RG-T item W2f; numbered after line RG-T
  item W2a's 1.50)
  1.52 2026-12-05 (exceptions 9 and 10: the paths that version 1.50 left at exit status 0 end so
  too: a closed pipe of blastdbcmd's `-metadata`, of makeblastdb's log and posts, of makembindex's
  outputs, of makeprofiledb's own log and standard output and of rpsbproc's report and standard
  error; a failed write of makeblastdb's log and of the files of its build, of makembindex's
  outputs, of makeprofiledb's own log and standard output, and of blastdbcmd's `-metadata` that
  NCBI ends with exit status 0; a binary GI list of blastdb_aliastool that does not open
  (`<gi_file_in>.bgl`); a volume file of makeblastdb or makeprofiledb left under its
  numbered name by a failed rename; the Owner's decision RGCUT-1 (Q-RGCUT=A) and answer
  Q-RGT-PIPE=A of 2026-12-04, as in 1.50; line RG-T items W2b and W2e; numbered after line RG-T
  item W2f's 1.51)
  1.53 2026-12-05 (exceptions 7 and 17: a failed write of a side file of `-outfmt 13` or `14`, of
  the file of `-export_search_strategy`, and of an object's text that NCBI's object manager writes
  to its failed diagnostic stream, which NCBI BLAST+ 2.17.0 ends with exit code 0 (by the signal at
  a closed pipe), ends LOSAT's run with exit code 6; exception 17 also says that a closed pipe ends
  NCBI's run by the signal; the same decision RGCUT-1; line RG-T item W2c; numbered after 1.52)
  1.54 2026-12-05 (exception 12: NCBI's object frames in its serial errors (`Frame type=
  eFrameClassMember, Member name= taxid` reads `In member taxid`), the texts of the C++ library
  (`basic_ios::clear: iostream error` reads `output stream error`) and `Self-reference in
  CSeqMap` read in LOSAT's words, in the same table, also where a refusal of LOSAT's quotes NCBI's
  message, and the test of the table holds no list of texts still in NCBI's words and also reads
  the frozen files without an extension; the Owner's answer Q-O3F-TAG = C of 2026-11-30; line RG-F3 item
  TAG-D; numbered after line RG-T items W2b and W2e's 1.52 (pull request #1934) and line RG-T item W2c's
  1.53 (pull request #1931));
  1.56 2026-12-05 (exception 17: a failed write of psiblast's and deltablast's ASN.1 PSSM file,
  `-out_pssm` (of one round, of every round with `-save_each_pssm`, and of `-save_pssm_after_last_round`),
  which NCBI BLAST+ 2.17.0 ends with exit code 0 after its serial stream's post of the write fault, ends
  LOSAT's run, after the same post, with `BLAST failed to write output`, exit code 6, on the command
  line, in the library and in LOSAT Web alike; an `-out_pssm` or `-out_ascii_pssm` file that is the
  standard output, the standard error or the `-out` file runs as NCBI's, where LOSAT refused it; the
  Owner's decision RGCUT-1 of 2026-12-04, as in 1.47, and the Owner's answer of 2026-12-05 20:0x JST,
  verbatim 「Q-WQA3=A」, whose option text read 「閉じた WQA 線を 1 本だけ再開し、#1896 → #1897（失敗時は
  exit 6 に直す）→ #1898 の順に仕上げる」; line WQA item D48, pull request #1897; numbered after line
  RG-T item W2i's 1.55)
- Status: Accepted by the maintainer on 2026-10-02, in Session S07+++ (E2g), on the items
  that the BLASTN inventory (`docs/evidence/losat_web_e2g/INVENTORY.tsv`, moved to a release
  asset on 2026-10-23: [ARCHIVED.md](../evidence/losat_web_e2g/ARCHIVED.md); actions `S08` and
  `OPEN`) left for a maintainer decision. Plan decision DW-13 in
  [`docs/losat_web_gui_plan.md`](../losat_web_gui_plan.md).

## Scope

The command-line behaviour of every LOSAT program (BLASTN, BLASTP, TBLASTN, TBLASTX,
BLASTX, since version 1.10 `losat rpsbproc`, NCBI's rpsbproc 0.5.1, whose report takes the
place of a search result, since version 1.13 `losat blastdbcmd` and `losat dustmasker`, and
since version 1.16 `losat segmasker`, since version 1.18 `losat convert2blastmask` and since
version 1.24 `losat windowmasker`, whose outputs do, since version 1.31 the log of `losat
makeblastdb`, since version 1.32 `losat makembindex`, since version 1.33 `losat cleanup-blastdb-volumes.py`, and since version 1.35 `losat makeprofiledb`) that is not part of a search result: argument parsing, help text, thread
warnings, since version 1.27 the memory used with more than 64 threads, output-write failures, memory exhaustion and, since version 1.22, BLASTN's progress
bar on a terminal, and since version 1.25 the statement of the running program's version in every
output, search results included (exception 14). Search results, their outfmt
0/6/7 bytes, warnings and errors raised after argument parsing, and exit codes of
those errors remain under the root [`AGENTS.md`](../../AGENTS.md) bit-perfect rule, apart from that
version statement and the words of exceptions 12 and 14.

## Approved exceptions

Each exception is narrow. Nothing outside the listed behaviour may differ from NCBI
BLAST+.

1. **`-xmlhelp`.** `-xmlhelp` (since version 1.20) prints NCBI BLAST+ 2.17.0's XML of the
   program's arguments without the arguments that LOSAT refuses by name and the dependencies that
   name them: the definitions of the arguments that LOSAT runs are NCBI's (the Owner's choice of
   2026-11-13, RG DECISIONS E2x-1). LOSAT Web's ABI v1, which is frozen, keeps the argument
   texts it had ([`docs/web/abi_v1.md`](../web/abi_v1.md) §3). Up to version 1.28 this exception
   also covered LOSAT's own argument errors (exit status 2) and help texts. Since version 1.29
   (line RG item K4i-2b) the programs read their arguments with NCBI's argument reader: an
   argument error prints NCBI's usage and posts (the second post without NCBI's
   `(CArgException::eX) ` part, exception 12) and exits with status 1, and `-help`, `-help-full`
   and `-h` print NCBI's texts in LOSAT's words (exceptions 12 and 14). Errors that NCBI raises
   after parsing the arguments (`BLAST query/options error: ...`, input errors such as a missing
   `-subject`, engine errors) are not covered and must match NCBI.
2. **Thread count with `-subject`.** LOSAT searches with the requested `-num_threads`.
   NCBI reduces a local-subject search to one thread and prints
   `'num_threads' is currently ignored when 'subject' is specified.`, and above the CPU
   count `Number of threads was reduced to N to match the number of available CPUs`
   (`blast_args.cpp:3203-3236`). LOSAT prints neither warning. Since version 1.43: with
   `-outfmt 11`, NCBI also puts each of the two warnings in the archive's `messages`, and LOSAT
   does not (the Owner, 2026-12-01 21:54 JST, verbatim 「Q-PS-SUBTHR-ARCH=A」, for the first, and
   2026-12-01 23:11 JST, verbatim 「すべて推奨通り」 to question `Q-PS-REDUCED-ARCH`, for the
   second). Every other byte of
   stdout and stderr must equal NCBI's (BLASTN's progress bar on a terminal: exception 11).
   Since version 1.27: with more than 64 threads, LOSAT can use more memory than NCBI in the
   searches where NCBI's memory does not grow with `-num_threads`, such as those with
   `-subject`, which NCBI runs on one thread: measured for v0.2.0 (development build
   `ff07c6a7d` against NCBI BLAST+ 2.17.0 on 64 logical CPUs), LOSAT's median peak resident
   memory was up to 1.21 times NCBI's at 96 threads and up to 1.44 times at 128 threads
   (TBLASTN with `-subject`; also BLASTX, BLASTN and BLASTP with `-subject` and TBLASTN with a
   database of one sequence, but not TBLASTX or `blastn-short` with `-subject`), while LOSAT
   finished 8 to 69 times sooner; the Owner accepted this difference for v0.2.0 on 2026-11-22.
3. **Write failure in tabular output.** When writing outfmt 6 or 7 fails (for example
   `-out /dev/full` or a closed pipe), NCBI aborts; LOSAT reports the write error and
   exits with a non-zero code. For outfmt 0 LOSAT must follow NCBI
   (`BLAST failed to write output: <msg>`, exit code 6 `BLAST_OUTPUT_ERROR`,
   `blast_app_util.hpp:242-254`); this is ported program by program (BLASTN in S07+++b).
   Version 1.30: withdrawn. Every program's report stream fails where NCBI's does
   (`report::ostream::ReportStream`, line RG item T6a): a failed write of outfmt 6, 7 or 10
   aborts with libstdc++'s `terminate called after throwing an instance of
   'std::__ios_failure'` text, as NCBI's (the destructor of `CBlastTabularInfo` flushes the failed
   stream, `tabular.cpp:160-163`). A closed pipe is exception 5.
4. **Memory exhaustion.** LOSAT aborts when an allocation fails. NCBI catches the
   allocation failure and prints `BLAST ran out of memory`, exit code 4
   (`BLAST_OUT_OF_MEMORY`, `blast_app_util.hpp:216-235,255-258`).
5. **Closed pipe** (outfmt 0 in version 1.1, accepted by the maintainer on 2026-10-02 in
   Session S07+++b; every format in version 1.30). NCBI keeps the C runtime's default action for SIGPIPE, so a write to
   a pipe whose reader has closed ends it by the signal (exit status 141 from the shell,
   no message), in every format. The Rust runtime ignores SIGPIPE; restoring it needs a
   native `signal` call that the project's pure-Rust runtime boundary check rejects. LOSAT
   reports the failed outfmt 0 write as NCBI reports other outfmt 0 write failures:
   `BLAST failed to write output`, exit code 6 (outfmt 6/7: exception 3, withdrawn in 1.30).
   Version 1.2: whether a write to a pipe fails depends on when the reader closes it. When
   LOSAT's writes have completed before the reader closes (for example a short outfmt 6 or
   7 report read by `head -c 100`), LOSAT exits with code 0, where NCBI, which writes later
   (at its flushes), is ended by SIGPIPE (141). This timing is part of exceptions 3 and 5
   (round-3 audit of Session S07+++b; exception 3 withdrawn in 1.30, the timing restated below).
   Version 1.30: every format of the search programs (the Owner's answer A to line RG's
   question T6-Q1, 2026-11-17: no crate and no native call; RG DECISIONS T6-3). A write to a
   closed pipe (`EPIPE`; the Rust runtime ignores SIGPIPE) is a failed write of the report's
   stream like any other (`report::ostream::ReportStream`, line RG item T6a), and the run ends as
   NCBI's run ends when that format's write to its standard output fails, where NCBI is ended by
   SIGPIPE (141, no text): outfmt 0 to 4 and 18 with `BLAST failed to write output`, exit code 6
   (outfmt 0 to 4 abort, exit status 134, where the flush at the end of the alignments fails:
   its 802.4 post's `cerr` flushes the failed `cout`, when `cerr` itself has not failed; after a
   standard error that could not be written, the post flushes nothing, is not written, and the
   next write to the failed `cout` ends the run with exit code 6, as in NCBI 2.17.0's outfmt 0
   and 3 on a size-limited standard output, line RG item T8b fix 1); outfmt 5, 8, 9, 11, 12, 15 and 16 (whose
   failures post, and each post's `cerr` flushes the failed `cout`) and outfmt 6, 7 and 10 with
   libstdc++'s `terminate` text and an abort (exit status 134); SAM (17) with `BLAST failed to
   write output`, exit code 6 (exception 17; exit code 0 before version 1.47). A pipe that only
   the writes after the formatter reach (`~CBlastFormat`'s flush and the exit's), which NCBI
   does not report on a failed device, ends with `BLAST failed to write output`, exit code 6,
   since version 1.47 (exception 17; exit code 0 before).
   The timing of version 1.2, as it happens since version 1.45 (line RG item T8e): a write to the
   pipe fails only when it comes after the reader has closed, in LOSAT as in NCBI, and LOSAT makes
   each of NCBI's writes of the report to standard output where NCBI's stream makes it, as one
   write of the same bytes, in every format (standard output's buffer of `st_blksize` bytes, 4,096
   on a pipe, written when it fills and at each flush; an object of outfmt 8, 9, 11, 12, 15 and
   16, which NCBI's object stream inserts in pieces of at most 4,096 bytes, is written a block at
   a time, as NCBI's pieces write it). In a `-out` file (NCBI's file buffer of 8,191 bytes) the
   same holds for outfmt 5, 8, 9, 11, 12, 15, 16 and 17, for outfmt 6 and 7 with their default
   fields and for each side file of outfmt 13 and 14, and for blast_formatter's outfmt 5, 8, 9,
   11, 12, 15 and 16 and side files: the archive of outfmt 11, the Seq-align documents of outfmt
   8, 9 and 12, the report of outfmt 15 and 16 and each side file of outfmt 13 and 14 are inserted
   piece by piece as NCBI's object stream inserts them, and a tabular row field by field and
   delimiter by delimiter as NCBI's `CBlastTabularInfo::Print` inserts it, so that the file's
   buffer writes where NCBI's does (the writes around LOSAT's own program and version words differ
   from NCBI's by the length of those words). The text formats 0 to 4 (and `-html`), outfmt 10
   and other fields of outfmt 6 and 7 write the same bytes to a `-out` file in writes whose sizes
   can differ from NCBI's (until line RG item T8s). So the first write that meets the closed pipe is the one that ends NCBI's run, and LOSAT ends there as
   described above. A report whose writes all land before the reader closes ends with code 0 in
   LOSAT as in NCBI.
   When the reader closes while the run goes on, which write comes first after the close depends
   on how the two processes run (`head -c 0` on a one-query BLASTN outfmt 0 report, 40 runs each:
   LOSAT 0 in 3 and code 6 in 37, before version 1.45 0 in 2 and code 6 in 38; NCBI 2.17.0 141 in
   40 of 40; line RG items T6a, review 2 N1, 2026-11-18, and T8e, 2026-11-28). Until version 1.45
   LOSAT kept up to 8,192 bytes of NCBI's writes before it made them together.
   A closed pipe on standard error (version 1.30) is a failed write of standard error, which
   NCBI's run survives: NCBI's `cerr` that cannot write (`2>/dev/full`) takes no later message,
   and the run goes on to the end of its report and its exit code (0 for a search that ends
   well; NCBI 2.17.0 observed, line RG item T6a, review 2 D2). LOSAT does the same where NCBI
   is ended by SIGPIPE at its first message (exit status 141 from the shell): the report is
   whole and the messages are lost.
   Version 1.38: `losat blast_formatter` too (the Owner, 2026-11-28 13:36 JST, verbatim:
   「Q-T8b-N2=A」, line RG's question Q-T8b-N2, option A: add blast_formatter to this sentence, no
   code change). Its report goes through the search programs' stream (line RG item T8b). NCBI
   2.17.0's blast_formatter keeps SIGPIPE's default action only until it sets up the subjects of
   the archive's first object, before formatting it: `s_InitializeSubject`
   (blast_formatter.cpp:398) makes the GenBank loader's `CId2Reader` (blast_formatter.cpp:317),
   whose connection set-up sets SIGPIPE to `SIG_IGN` (ncbi_socket.c:866-873; seen in gdb). On a
   closed standard error NCBI is therefore ended by SIGPIPE (exit status 141 from the shell, no
   report) only at a message posted before that: a message of the archive's first object, posted
   as the object is read (the archive's `messages`, `CRemoteBlast::LoadFromArchive`,
   remote_blast.cpp:1667-1699, or the reader's message on a bad character of the text; no `-out`
   file is made), or a warning on the formatting options, posted as that object's formatting
   starts (`-max_target_seqs` below 5, `-sorthits` with `-outfmt` above 4,
   blast_args.cpp:2970-2977; the `-out` file is made, empty). A later object's messages find
   SIGPIPE ignored: NCBI writes the whole report and ends as LOSAT does. Where NCBI is ended,
   LOSAT writes the whole report and ends as NCBI's run ends with a full standard error: exit
   code 0, or 6 where a failed write ends the run (a one-object archive whose report fails only
   at the stream's close posts 802.4, which is dropped, and NCBI exits 0, also on a full standard
   output; LOSAT exits 6 there since version 1.47, exception 17); in the tabular formats (6, 7,
   10, 20) a failed write aborts, exit status 134, as
   NCBI's does with a full standard error (line RG item T8b merge 3). NCBI 2.17.0 observed, line RG item T8b, review 2 N1 and N2, fix 3.
   Since version 1.50, a failed write to blast_formatter's `-logfile` (the file or device that takes
   its messages, also a closed pipe) ends a run that would end with exit code 0 with `BLAST failed
   to write output`, exit code 6, as the tools' `-logfile` does (exception 10): the Owner's
   decision RGCUT-1 of 2026-12-04 13:2x JST, verbatim 「すべて推奨通り」 to line RG's question
   Q-RGCUT, option A (a failed run ends with an exit status other than 0), which is later than the
   Owner's Q-T8b-N2=A of 2026-11-28 above and applies to the program as to the others, with no
   switch of its own; a run that posts nothing to a failing `-logfile`, and a failing standard error
   without `-logfile`, end as above. The search programs' own `-logfile` is not yet so: a failed
   write there ends with exit code 0, as NCBI's does (line RG-T item W2i).
6. **Standard output closed at the start** (version 1.3, accepted by the maintainer on
   2026-10-03 in Session S08b, plan DW-17). When a program starts with its standard output
   closed (`>&-`), NCBI's first write to `cout` fails: outfmt 0 reports `BLAST failed to
   write output`, exit code 6; outfmt 6 and 7 end on an uncaught `std::ios_base::failure`
   (abort, exit status 134). Before `main`, the Rust runtime opens `/dev/null` on a closed
   standard descriptor, so LOSAT cannot tell it from a `/dev/null` that the caller opened
   for reading and writing (Python's `subprocess.DEVNULL`, Node's `stdio: 'ignore'`); a
   check before `main` needs a native function that the pure-Rust runtime boundary check
   rejects, and a Linux check of `/proc/self/fdinfo/1` failed such callers (Session S08,
   audit (c) round 2, N2). LOSAT writes the report to that `/dev/null` and exits as the
   search ends (0 when it succeeds), in every program and format; the report is discarded
   either way. Evidence `docs/evidence/losat_web_e2b/closed_stdout/`: BLASTN, TBLASTX,
   BLASTP, TBLASTN and BLASTX in outfmt 0, 6 and 7 (LOSAT exit 0 without stderr in all
   15; NCBI exit 6 in the 5 outfmt 0 runs and 134 in the 10 others).
7. **Write failure in a side file of outfmt 13 or 14** (version 1.5, recorded 2026-10-25;
   the behaviour is older: it is the decision numbered 35 S2 in the outfmt line's decision
   record, which is not in this repository, and is quoted in the code comment at
   `LOSAT/src/report/blast_xml2/framing.rs:104-111`). `-outfmt 13` and `-outfmt 14` write one
   side file per report (`<base>_<n>.json`, `<base>_<n>.xml`) and a master file at `-out`
   that lists them (BLASTN, BLASTP, TBLASTN, TBLASTX and BLASTX). When a write to a side file
   fails after the file was opened (a full disk; `-out` next to a link to `/dev/full`), LOSAT
   stops the run with the message and the exit status of a failed outfmt 0 write
   (`BLAST failed to write output`, exit code 6): the side files written before stay and the
   master file stays empty. NCBI's `BlastXML2_FormatReport(data, file_name)`
   (`algo/blast/format/blastxml2_format.cpp:767-778`) opens the file and writes the object
   through `CObjectOStreamXml` without checking the stream afterwards; the NCBI behaviour
   recorded in the code comment is that it reports the failed flush on the error stream and
   goes on, writes the remaining side files and the master file, and exits with 0 (TBLASTX:
   an empty master file, also exit 0). That NCBI behaviour was observed, not derived from the
   source above, and its observation record is outside the repository. A side file that
   cannot be opened is not part of this exception: LOSAT gives NCBI's
   `Command line argument error: Cannot open output file`, exit code 1
   (`framing.rs:94`, from `blastxml2_format.cpp:773-774`). All five programs make the same
   error from the same function (`side_file_write_error`, `framing.rs:111`; call sites
   `framing.rs:353`, `LOSAT/src/algorithm/blastx/blast_xml.rs:428`). The only test in the
   repository is BLASTX's `a_side_file_write_error_at_the_release_is_the_write_error`
   (`LOSAT/src/algorithm/blastx/blast_xml.rs:1029`, Linux, `/dev/full`), which checks exit 6,
   the message and the empty master file. A successful run is identical to NCBI's; this is
   an error path, so no search result differs. Release-notes sentence: If a side file of
   `-outfmt 13` or `14` cannot be written, LOSAT stops with `BLAST failed to write output`
   (exit status 6), where NCBI BLAST+ 2.17.0 reports it on standard error and continues with
   exit status 0.
   Version 1.30: withdrawn. A side file is written as NCBI's object stream and `CNcbiOfstream`
   write it (`report::ostream::write_side_file`, line RG item T6a; NCBI 2.17.0 probed on Linux,
   RG survey T6 D8): a write that fails inside the document is the buffer's write fault, posted
   as `Error: (802.5) [<program>] CObjectOStream: error at byte <N>: stack is empty: write
   fault` (`N`: the bytes the object stream had put into its buffer), and the run stops there
   with exit code 0 (`CATCH_ALL` swallows that `CIOException`; no later report and no master
   file); a failure of the file's last flush alone posts NCBI's chain of `cannot close output
   stream` and the run goes on. The earlier text above recorded an observation that the probe
   does not repeat (NCBI does not write the remaining side files).
   Since version 1.53 both end LOSAT's run with exit code 6 (exception 17): the write fault
   after its post, with `BLAST failed to write output`, and the failed last flush at the end of
   the run.

8. **A `-query` or `-subject` whose name ends in `.gz`, `.bz2` or `.zst`** (version 1.6,
   2026-11-03, `.gz`; version 1.7, 2026-11-04, `.bz2` and `.zst`; version 1.8, 2026-11-04, the
   copy beside the input; line GZ, DECISIONS 1, 3, 5, 8, 9 and 12). LOSAT inflates the file
   through gzip, bzip2 or zstd before reading it (into an unnamed temporary file beside the
   input, in its directory, or under `TMPDIR` when that directory refuses the file or has no
   room for it; the copy is then read exactly as the plain file would be: the same records,
   messages and line numbers), concatenated members, streams and
   frames (bgzip, pbzip2, pzstd) included; the name alone decides, in any case, as it does for
   NCBI's `makeblastdb -in` (`makeblastdb.cpp:1037-1039`), and `-` is read as it comes. A `.gz`
   file is read as makeblastdb's decompressor reads it (version 1.9): neither a member's trailer
   (CRC-32 and length) nor its header CRC is checked, a trailer cut short reads as the whole
   member, and a file that does not start with a gzip header is read as a zlib stream (the rules
   are listed under `-input_type` in `PD-LOSAT-DATABASE-SEARCH`). NCBI's
   search programs open the file as text (`CNcbiIfstream`) and stop at its first line:
   `BLAST query error: CFastaReader: Near line 1, there's a line that doesn't look like
   plausible data, but it's not marked as defline or comment.`, exit code 1. A file that is
   not what its name says, or is cut short (for `.gz`: where makeblastdb's decompressor fails
   too), stops LOSAT before the search, with
   `Error: -query: 'x.fa.gz' is named .gz but is not gzip data (...); LOSAT reads a file named
   .gz through gzip` (`.bz2` / bzip2, `.zst` / zstd alike; exit code 1; outfmt 11 writes the
   error archive it writes for a file that does not open). A plain file, or a compressed file
   read through `-query -`, is unchanged, so no search result that NCBI can produce differs.
   The decoders are pure Rust (flate2's zlib-rs, a port of zlib's inflate, bzip2's
   libbz2-rs-sys, ruzstd). Tests:
   `LOSAT/tests/cli_smoke.rs` (`compressed_query_and_subject_read_as_the_plain_files` and the
   tests after it), `LOSAT/src/blastinput/compressed.rs` and
   `LOSAT/src/blastinput/input_files.rs`.

9. **Write failure in rpsbproc's report** (version 1.10, 2026-11-11, Owner-delegated; line PS,
   item PS16a). NCBI's rpsbproc 0.5.1 writes its report to `cout` or the `-o` file through
   iostreams (`RpsbProc/src/rpsbproc_main.cpp:727-917`) and never checks the stream: when a
   write fails (a full disk, `-o /dev/full`), the stream sets its bad bit, the later writes
   are dropped, the progress lines go on, and the run exits with 0; a write to a pipe whose
   reader has closed ends it by SIGPIPE (exit status 141 from the shell, no message;
   exception 5). LOSAT stops at the first failed write of the report (a closed pipe is such a
   write) with `rpsbproc failed to write output: <error>` on standard error and exit code 4,
   rpsbproc's own code for its output file (`e_OutputFileOpenError`, main:91-101), as NCBI's
   search programs use their output-error code 6 for a failed report write (`BLAST failed to
   write output`; exception 3, which had LOSAT's search programs do so in every format, is
   withdrawn in 1.30). As in
   exception 5 (version 1.2), a closed pipe that LOSAT's completed writes never reach ends
   with exit code 0. Nothing is written to standard error after the failure (no progress
   line). A failed write to standard error (its reader has closed: NCBI's rpsbproc ends by
   SIGPIPE, exit status 141 from the shell, PS16a review oracle M1) ends LOSAT at once with exit
   code 4 and no message; so does a failed write of rpsbproc's help (its text, or since version
   1.20 its `-xmlhelp` XML) or version, after the message above. A successful run is identical to NCBI's. The function is `rpsbproc::run`
   (`LOSAT/src/rpsbproc/mod.rs`, `Report`). Release-notes sentence: If `losat rpsbproc` cannot
   write its report, it stops with `rpsbproc failed to write output` (exit status 4), where
   NCBI's rpsbproc 0.5.1 drops the writes and continues with exit status 0.
   Version 1.38: withdrawn. rpsbproc's report goes through NCBI's stream
   (`report::ostream::ReportStream` in the tools' mode, line RG item T8b): a failed write that is
   not a closed pipe (`-o /dev/full`, standard output on `/dev/full`, a file at its size limit)
   leaves the stream bad, the later writes are dropped, the progress lines go on and the run ends
   with its own exit status (0 for a run that reads its input to the end), as NCBI's; a full
   standard error drops its texts, as NCBI's `cerr` does (NCBI rpsbproc 0.5.1, both builds, 82 runs
   on ws, 2026-11-27, the same bytes and exit status in each). A closed pipe is exception 10.
   Version 1.50: such a run that NCBI's rpsbproc ends with exit status 0 ends with `BLAST failed to
   write output` on standard error and exit status 6 (exception 10, version 1.50); since version
   1.52 so does a closed pipe of its report or standard error (exception 10).
10. **Closed pipe in blastdbcmd's, dustmasker's, segmasker's, windowmasker's, convert2blastmask's and blastdbcheck's output,
   in makeblastdb's log, in makembindex's `-show_filters`, `-stat` and index outputs that are named pipes, in makeprofiledb's log and
   standard output, in rpsbproc's report and standard error, in the messages of those tools and of blastdb_aliastool
   and blastdbcheck to a `-logfile` or a standard error that is the closed pipe, and in every program's version and help**
   (version 1.13, 2026-11-13, Owner-delegated; line RG, item K1, RG DECISIONS K1-8; version 1.14
   the same day, item K1b, K1b-3 and K1b-5; version 1.16 the same day, segmasker, item K2, K2-5;
   version 1.18 the same day, convert2blastmask, item K3; version 1.24, 2026-11-21, windowmasker,
   line NP item M5a; version 1.31, 2026-11-24, makeblastdb's log, the Owner's choice, line
   RG item KD; version 1.32, 2026-11-25, makembindex, Owner-delegated, line RG item KD; version 1.35, 2026-11-26,
   makeprofiledb, Owner-delegated, line RG item KD; version 1.38, 2026-11-29, rpsbproc, Owner-delegated, line RG
   item T8b; version 1.41 (first 1.40), 2026-11-27, the files makeprofiledb leaves, Owner-delegated, line RG item T8c, and
   2026-11-28, the tools' posts to a closed `-logfile`, Owner-delegated, line RG item T8d; blastdb_aliastool and
   blastdbcheck, the Owner's answer Q-T8d-W=A of 2026-11-28; the tools' messages to a closed standard error,
   Owner-delegated, line RG item T8c round 3). A write of NCBI's blastdbcmd 2.17.0,
   dustmasker 1.0.0, segmasker 1.0.0, windowmasker 1.0.0 or convert2blastmask 2.17.0 to a pipe whose
   reader has closed ends the program by SIGPIPE outside Windows (exit status 141 from the
   shell, no message; exception 5). LOSAT's runtime ignores SIGPIPE (exception 5), so LOSAT
   sees the failed write and ends the program at once, in every mode and format: nothing more is
   read, written or reported, as in NCBI's ended process. Since version 1.50 the run then ends as
   the search programs end at a closed pipe, with `BLAST failed to write output` on standard error
   (none where the standard error is the closed pipe) and exit status 6, whatever the program
   would have ended with after that write (an error in the arguments keeps exit status 1); before,
   it ended with exit status 0 and no message. So does blastdb_aliastool at a write of its standard output that meets the closed pipe (the text of `-seqid_file_info`, a list written to `-seqid_file_out /dev/stdout`). The Owner, 2026-12-04 16:38 JST, answered line
   RG-T's question Q-RGT-PIPE with 「Q-RGT-PIPE=A」, choosing the option 「道具も 0 以外で終える（検索と同じ
   exit 6「BLAST failed to write output」）。例外 10 の終了コードの文を書き換える。」 (the tools also end with an
   exit status other than 0, exit status 6 and `BLAST failed to write output` as the searches;
   rewrite the exit-status sentence of exception 10). Since version 1.52 (line RG-T items W2b and
   W2e) so do blastdbcmd's `-metadata`, makeblastdb's log, makembindex's `-show_filters`, `-stat`
   and index outputs, makeprofiledb's own log and standard output, rpsbproc's report and standard
   error, and the posts of every tool, makeblastdb's and rpsbproc's included (makeblastdb's posts
   of a `.ncbirc` or `-conffile` at its start too), to a `-logfile` or a standard error that is the
   closed pipe: where a paragraph below tells that such a run ends with exit status 0 and no
   message, it ends there, after the same bytes and files, with `BLAST failed to write output`
   (none where the standard error is the closed pipe) and exit status 6. The version and help
   texts end so too since version 1.51 (line RG-T item W2f), as told below.
   Since version 1.36 (line RG item T8a) the output goes through NCBI's stream (its buffer, its
   insertions and flushes), so LOSAT meets the closed pipe at NCBI's write that meets it: at the
   flush of a `-out` file's buffer when it fills or is flushed, or, as NCBI's `cerr` is tied to
   `cout`, at the writes of the standard output's buffer before a line of diagnostics. The lines
   NCBI wrote before that write are written and none after (with `2>&1` the lines come between
   the output's writes where NCBI's do); before, LOSAT flushed its output before each line and
   ended there, without the lines NCBI wrote before its fatal write.
   Since version 1.19 (line RG item E3, RG DECISIONS E3-3) the same holds for the version, help
   and argument-error texts of every other program (rpsbproc's since version 1.38): a closed pipe
   drops the text and the program ends with its exit status (0 for a version or a help), where
   NCBI's is ended by SIGPIPE; a full disk is dropped as NCBI drops it. Since version 1.51 (line
   RG-T item W2f; RGCUT-1 and Q-RGT-PIPE=A, the Owner, 2026-12-04) a version or help text that
   cannot be written, at a closed pipe or on a full disk, ends the program with `BLAST failed to
   write output` on standard error and exit status 6, in every program (`cli::print`; the top
   level's help and version and the names that `--install-shims` made too) but
   `cleanup-blastdb-volumes.py`, which ends as NCBI's script does (exit status 120); an argument error's
   text is still dropped, and the program ends with exit status 1.
   On Windows, where NCBI's write fails without a signal, a closed pipe is a failed write like
   a full disk. A failed write that is not a closed pipe (`-out /dev/full`) is NCBI's: where
   NCBI writes to the `ostream` itself (dustmasker's `interval`, `acclist` and `fasta`,
   segmasker's `interval` and `fasta`, windowmasker's `interval` and `fasta`, convert2blastmask's `interval`,
   blastdbcmd's retrieval, `-info`, `-list`, `-tax_info`) the later writes are dropped and the
   run goes on to its end with its exit status (0, or the error of a later input or entry, such
   as blastdbcmd's `Skipped` of an id that is not found, exit status 1); where NCBI writes
   through its serial stream, which reports a failed write (dustmasker's `seqloc_*` and
   `maskinfo_*`: exit status 3, 0 or 134 by the case; segmasker's: 1 or 134, the local official
   release with `-out /dev/full`; windowmasker's: 3 for `seqloc_*`, 134 for `maskinfo_*`, NCBI
   2.17.0 with `-out /dev/full` on ws, 2026-11-21; convert2blastmask's `maskinfo_*`), LOSAT refuses it (exit
   status 1). Since version 1.40 (line WW item WW4f) a `maskinfo_*` object that NCBI's buffer of
   the output still holds at the serial stream's `Close` is NCBI's: the `Close` posts its failed
   flush (four posts) and the run goes on to its end, exit status 0 or the error of the input that
   follows (NCBI 2.17.0 on /dev/full, ws, 2026-11-29: an -out file below 8,191 bytes; standard
   output below its buffer, 4,096 bytes on /dev/full and in a library or LOSAT Web run, 4,097 for
   ASN.1 text). A larger object fails a write of NCBI's serial buffer before the `Close` and NCBI
   aborts (exit status 134): LOSAT refuses it, also where the input then fails. The Owner,
   2026-11-30 20:05 JST, answered line WW's report of 20:03 JST, which offered this text as the
   recommended wording of exception 10 for version 1.40, with 「推奨通り」 (as recommended).
   Since version 1.50 (the Owner's decision RGCUT-1 of 2026-12-04, Q-RGCUT=A: a failed run ends
   with an exit status other than 0) a run that NCBI's tool ends with exit status 0 after such a
   failed write (the later writes dropped, or a `maskinfo_*` object's `Close` that posts its
   failed flush) ends, after the same bytes and texts, with `BLAST failed to write output` on
   standard error (also where `-logfile` takes the run's messages) and exit status 6, in each of
   these tools and in rpsbproc (exception 9); so does a failed write of a file that
   blastdb_aliastool writes by its name (`-seqid_file_out`, `-gi_file_out`, its alias files and
   those of makeprofiledb) or of the run's posts to the file of `-logfile`. A run that ends with
   another exit status keeps it, and a closed pipe ends as above (exit status 6). Since version
   1.52 (line RG-T items W2b and W2e) so do makeblastdb's log (`-logfile`, standard output) and the
   files of its build that do not open or whose write fails (a volume file, a GI-mask file, the
   metadata file), makembindex's index files and `-stat` file, makeprofiledb's own log and
   standard output, blastdbcmd's `-metadata` where NCBI's run ends with exit status 0 (below), the
   binary GI list of blastdb_aliastool's `-gi_file_in` that does not open (`<gi_file_in>.bgl`, its
   name without `-gi_file_out`, a file that exists without write permission: the reader opens a
   `-gi_file_out` itself and refuses one it cannot open), and a volume file of makeblastdb or
   makeprofiledb whose rename from its numbered name fails, which NCBI leaves under that name
   without a message (it does not test the rename, `CDirEntry::Rename`).
   blastdbcheck's report (its standard output, or the file of
   `-logfile`) is covered as the tools above: a failed write of it ends a run that ended with exit
   status 0 with `BLAST failed to write output`, exit status 6 (a run that ends with another exit
   status keeps it), and a closed pipe on it ends the run so at once (line RG-T item W2a, review
   round 1; before, both ended with exit status 0).
   blastdbcmd's `-metadata` is not refused since version 1.28: its serial stream, its buffer
   and the stream under it (the `-out` file's `ofstream`, or `cout`) are NCBI's, so a failed write gives
   NCBI's lines, file bytes and exit status (6 when the flush of the part of the document that the buffers
   still hold fails, else 0; 300 runs of NCBI 2.17.0 on a full device and under file size limits,
   `tests/blastdbcmd_metadata_failures.rs`). Since version 1.52 a run that NCBI ends with exit
   status 0 there ends, after the same lines and file bytes, with `BLAST failed to write output`
   and exit status 6 (RGCUT-1, above), and a closed pipe that NCBI's writes reach ends as above. A
   run whose writes all succeed is identical to NCBI's; so is a closed pipe that NCBI's writes never
   reach (a short output read by `head -c 100`).
   Since version 1.31 the same holds for makeblastdb's log, on the standard output or on a
   `-logfile` that is a pipe. The Owner, 2026-11-24 12:44 JST, answered line RG item KD's question
   Q-KD-1 with 「Q-AGVI-CAP=A Q-FM-R2=B Q-D23=A Q-KD-1=A Q-MIXIDX=C Q-GBHELP=A Q-DL-TIE=B
   Q-DL-QLOC=B Q-PS7c-SPOUGE=B Q-PS10e=A」, choosing the option 「閉じたパイプへの最初のログ書き込み失敗で即停止し、ファイルを作らず
   exit 0（PD 例外 10 に `makeblastdb` を追記）」 (stop at the first failed write of the log to the
   closed pipe, make no files, exit status 0; name makeblastdb in exception 10). Every line of
   NCBI's log ends with a flush (`endl`), and the first one that meets the closed pipe ends
   makeblastdb 2.17.0 by SIGPIPE; LOSAT ends the build at the end of that line with exit status 0
   and no message, and nothing more is read, written, removed or reported (no `EndBuild`, no
   close of the writer, no message of `~CBuildDatabase`, no metadata file). A reader that is gone
   when the program starts meets the first line of the log, which the constructor of the build
   writes after it has created the output directory and before `DeleteBlastDb`: the output
   directory is made and nothing else, and an existing database of the name stays as it was (NCBI
   2.17.0, nucleotide and protein, versions 4 and 5, probes of 2026-11-24). A reader that closes
   during the build ends it at a later line, and the files written before that line stay, as
   NCBI's ended process leaves its own. At a line of `EndBuild`, after the close (the reader
   closed at the line "Adding sequences from FASTA"), both leave the volume files without the
   metadata file, the same bytes. At the line "Adding sequences from FASTA" itself, before the
   close, both leave the files of the volume that is still open and LMDB's data files. Since
   version 1.38 (line RG item T8b) they hold the same bytes: the database's file buffers drop
   what they still hold when the closed pipe ends the build (`writedb::ofstream::end_at_closed_pipe`),
   as NCBI's ended process loses what its file streams hold (NCBI 2.17.0, 2026-11-27: empty
   files for a few short sequences, nucleotide and protein, versions 4 and 5; for a volume cut by
   `-max_file_sz` the same 32,976 header bytes and sequence file). Before, LOSAT's volume files
   held what its writer had passed on (every sequence but the last). NCBI's ended process also
   leaves LMDB's lock files (`.ndb-lock`, `.ntf-lock`), which no destructor removes; since version
   1.41 (line RG item T8c) LOSAT's run leaves them too (`writedb::mdb::Env`), where before its
   writer removed them as it does after an error (PD-LOSAT-DATABASE-SEARCH). A build that LOSAT
   refuses at its end (mask data whose order NCBI takes from memory addresses) removes its files
   when the closed pipe meets the first line of `EndBuild`, so that LOSAT leaves no database it
   refuses. With `-logfile` naming a file nothing goes to the standard output, and the build runs
   to its end in both. On Windows the log's write fails without a signal and the build goes on, as
   NCBI's does.
   Since version 1.32 the same holds for `losat makembindex` (probes against NCBI BLAST+ 2.17.0
   makembindex, 2026-11-25). A normal `makembindex` build writes progress (`creating ...`, `done`,
   `removed (empty)`) only to standard error and nothing to standard output, so a closed standard-output
   pipe finishes the full index with exit status 0 in both NCBI and LOSAT. `-show_filters` writes
   filter descriptions to standard output (`mkindex_app.cpp:236-240`): on a closed pipe outside
   Windows, NCBI 2.17.0 is ended by SIGPIPE (141) and LOSAT exits with status 0 and no extra
   message (earlier warnings on standard error stay; a missing database fails with exit status 3
   before writing; `/dev/full` exits with status 0 in NCBI and, since version 1.52, with `BLAST
   failed to write output` and status 6 in LOSAT, exception 9). `-stat` flushes each non-empty word
   count line (`dbindex_factory.cpp:1408-1436`), and `.NN.idx` writes 8 KiB blocks after the
   44-byte header (`dbindex_factory.cpp:1604-1634`). Index outputs (`.NN.idx`, `.map`, `.shd`)
   also write through `Ostream`: when `-stat` meets a closed pipe outside Windows (such as `-stat
   /dev/stdout` with standard output closed, or a pipe whose reader closes mid-run), NCBI 2.17.0 is
   ended by SIGPIPE at that line, leaving the current `.NN.idx` incomplete and writing no `done`,
   no `.map`, no `.shd`, and no later index or database volumes; LOSAT flushes `-stat` at each
   8 KiB `.NN.idx` block boundary, so it stops in the same 8 KiB block with exit status 0 and no
   message, leaving the same incomplete `.NN.idx` bytes (the 44-byte header followed by the
   complete 8 KiB blocks, for both regular files and named pipes) and the same files as NCBI. When
   an index output (`.NN.idx`, `.map`, or `.shd`) is a named pipe whose reader closes early outside
   Windows, NCBI 2.17.0 is ended by SIGPIPE and LOSAT stops at once with exit status 0 and no
   message, leaving the same files and `-stat` progress as NCBI. When a volume has no
   indexed words (so `-stat` receives no write), the index completes with exit status 0 in both;
   when `-stat` hits a non-pipe write failure (`/dev/full`, or a closed pipe on Windows), the
   index completes with exit status 0 in NCBI and, since version 1.52, ends after it with `BLAST
   failed to write output` and exit status 6 in LOSAT (exception 9).
   Since version 1.35 the same holds for `losat makeprofiledb` (probes against official NCBI
   BLAST+ 2.17.0 makeprofiledb, 2026-11-26). A fresh `-dbtype rps` build writes nothing to
   standard output and finishes with exit status 0 on a closed standard-output pipe in both NCBI
   and LOSAT. For `-dbtype delta`, exclusion lines are written without `endl` to `m_LogFile`
   (`cout` by default or with `-logfile -`, 4,096-byte pipe buffer; `OfStream` with
   `-logfile /dev/stdout`, 8,191-byte put area, `makeprofiledb.cpp:1804-1816`): exclusion text
   within the stream buffer stays buffered while every volume is built (all 14 files, exit status
   0 in both NCBI and LOSAT), whereas exclusion text that overflows
   the buffer hits the closed pipe before any volume is created (0 files; NCBI SIGPIPE 141,
   LOSAT exit status 0). Because `cerr` is tied to `cout`, any diagnostic posted to `cerr` (no
   `-logfile`, `-logfile -`, or an unopenable file) flushes buffered `cout` bytes first
   (`makeprofiledb::work::post_diag`, `ncbi_app::Diag::is_cerr`); when that flush meets a closed
   pipe outside Windows, NCBI 2.17.0 is ended by SIGPIPE (141) before writing the diagnostic and
   without running `~CMakeProfileDBApp`, and LOSAT stops there with exit status 0, no further
   stderr output, and the same files left on disk (empty `cout` writes nothing, and `-logfile`
   naming a file is not tied to `cout`). Overwriting an existing database of the same name deletes the old
   database (`s_DeleteMakeprofileDb`) and then writes `Deleted existing BLAST database with
   identical name.` with `endl` to `m_LogFile` (standard output unless `-logfile` names a file,
   `makeprofiledb.cpp:1331-1333`): when that stream is a closed pipe outside Windows (stdout,
   `-logfile -`, `-logfile /dev/stdout`, or a closed named pipe), NCBI 2.17.0 is ended by
   SIGPIPE (141) before building any new volume, and LOSAT stops at once with exit status 0 and
   no message. When `CWriteDB` writes an `ib=...,n4sz=...` line to `cout`
   (`writedb_convert.cpp:464-466`) on a closed standard-output pipe (even with `-logfile`), NCBI
   2.17.0 is ended by SIGPIPE inside `AddSequence` without closing the writer, flushing buffered
   `-logfile` bytes, or running `~CMakeProfileDBApp`, and LOSAT stops there with exit status 0,
   no message, and the `-logfile` file's buffered bytes lost as NCBI's are. A `-logfile` naming
   a regular file completes with exit status 0 in both; non-pipe write failures (`/dev/full`)
   complete with exit status 0 in NCBI and, since version 1.52, end with `BLAST failed to write
   output` and exit status 6 in LOSAT (exception 9).
   Since version 1.41 (line RG item T8c; NCBI makeprofiledb 2.17.0, 2026-11-27, cases of
   `-dbtype rps` and `delta`, one volume and three, each run 3 times with the same result) the
   files left where makeprofiledb ends at a closed pipe hold NCBI's bytes. NCBI's ended process
   runs no destructor, and its file streams (`std::ofstream`, an 8,191-byte buffer) lose what
   they hold: `.rps` and `.freq` hold their header, the rows of each profile added and the offset
   of each but the last (`makeprofiledb.cpp:755-768,1029-1060,1170-1181`), and nothing when the
   end comes before the volume's first profile is published (the header still held); `.aux` and
   the volume's `.phr` and `.psq` hold what their buffers passed on when a write did not fit, not
   what they still held; `.loo` and `.pin` are empty; LMDB's data and lock files of the volume being built stay; the complete volumes before
   it stay as they are, `.pog` included (no `~CMakeProfileDBApp`). LOSAT writes the RPS files
   through NCBI's stream, NCBI's writes in NCBI's order (`makeprofiledb::rps_files::RpsVolume`,
   `writedb::ofstream::OfStream`), and each closed-pipe end of makeprofiledb
   (`makeprofiledb::work::RunError::closed_pipe`) drops what the database's file buffers hold and
   leaves LMDB's lock files (`writedb::ofstream::end_at_closed_pipe`). Before, LOSAT's RPS files
   wrote everything they had at their end (all of `.aux`, the last offset, the header of a volume
   with no profile), its volume files their held bytes, and its writer removed LMDB's lock files.
   Since version 1.38 the same holds for `losat rpsbproc` (line RG item T8b; NCBI's rpsbproc
   0.5.1, both builds, on ws, 2026-11-27). NCBI writes its report through an `ostream` with no
   exception mask (`RpsbProc/src/rpsbproc_main.cpp:727-917`), each line ending with `endl`, and
   writes its banner, progress lines and `End processing Query` lines to `cerr`, which is tied to
   `cout`. A write of the report (to standard output, or to `-o /dev/stdout`) that meets a closed
   pipe ends NCBI by SIGPIPE, and so does a write to a standard error whose reader has closed it
   (at the banner, before `-o` is opened). LOSAT's report goes through NCBI's stream
   (`report::ostream::ReportStream` in the tools' mode: one write for each of NCBI's, the tie
   before a text on standard error, NCBI's writes made before a post to the `-logfile` file), and
   LOSAT ends at that write with exit status 0 and no message: the texts NCBI wrote before it are
   written, and nothing after (a reader closed before the start gets nothing, the banner is on
   standard error; no `-o` file is made when standard error is the closed pipe). With `-q` the
   banner is still written. A post to the `-logfile` file (`-logfile /dev/stdout` or a named
   pipe) whose reader has closed it ends NCBI by SIGPIPE at that post as well, and LOSAT ends
   there with exit status 0 and no message (the post's write is NCBI's, which ignores its result
   on any other failure: a full disk runs on); the search programs' `-logfile` is unchanged
   (line RG item T8b fix 1, NCBI's rpsbproc 0.5.1 on ws, 2026-11-27). The version, `-help` and
   `-xmlhelp` texts on a closed pipe or a full disk end with `BLAST failed to write output` and exit
   status 6 (since version 1.51; before, with exit status 0), an argument error with exit status 1,
   as in the other programs.
   Since version 1.41 the same holds for a post of blastdbcmd, dustmasker, segmasker,
   windowmasker, convert2blastmask, makembindex and makeprofiledb to the file of `-logfile`
   (line RG item T8d; NCBI BLAST+ 2.17.0, the local official release, 2026-11-28: the 1,236
   cases of LOSAT's fixtures of those programs and of blastdb_aliastool and blastdbcheck whose
   NCBI run writes a message, each with `-logfile /dev/stdout` on a standard output whose reader
   closed it before the start and with `-logfile /dev/stderr` on such a standard error). NCBI's
   handler of that file writes each post at once and does not look at the result
   (`corelib/ncbidiag.cpp:6683-6697`), so the first post that meets the closed pipe ends NCBI by
   SIGPIPE: 2,421 of the 2,472 runs. That post can be a message of the configuration's load (a
   malformed or missing `-conffile`, or a malformed `.ncbirc`, which LOSAT reads once there, as
   NCBI with `BLAST_USAGE_REPORT=false`: exception 15), or a warning or an error of the run. LOSAT ends at that post with exit status 0 and no message
   (`ncbi_app::Diag::write_log_file`; windowmasker's posts of its id lists and of its counts end
   it before any output, `windowmasker::work::closed_post`). The output NCBI flushed before the
   post is written: blastdbcmd's lines (`endl`), each `%d` or `%b` object at the end of its object
   stream (`CObjectOStream::Close` flushes the output, `serial/objostr.cpp:327-355`), the FASTA
   formatter's records at its end, where an error leaves it (`~CFastaOstream`,
   `objmgr/util/sequence.cpp:2722-2725`; `blastdbcmd::retrieve::Output::asn_text`, `end_fasta`);
   what NCBI's buffers still held is lost, as NCBI's ended process loses it (blastdbcmd's FASTA
   records before an id that is not found, for one). Those flushes also put blastdbcmd's output
   and the posts of a `-logfile` on the same pipe in NCBI's order. Before, LOSAT dropped the post
   and ran on to its end and exit status (1, 2, 3 or 255 by the case, the output written in
   full), and wrote a `%d` or `%b` object only when its buffer filled; a write for each object costs
   time above dev's on small objects (`-entry all -outfmt %d` of 25,000 sequences to a pipe: 25,000
   writes as NCBI's, 0.11 s where dev took 0.06 s and NCBI 0.13 s), which the Owner accepted on
   2026-11-28 13:36 JST, verbatim 「Q-T8d-F=A」 (line RG's question Q-T8d-F, option A: keep a write
   for each object, NCBI's flush points). An argument error keeps its usage and exit
   status 1 (version 1.19), whether the reader or `Run` throws it (makeprofiledb's `-in` that
   cannot be opened, blastdbcmd's `Command line argument error` of an `-out` it cannot open;
   `ncbi_app::Diag::argument_error`). windowmasker with `-infmt seqids` registers NCBI's GenBank loader
   first (`app/winmasker/win_mask_app.cpp:144-147`), whose connection library ignores SIGPIPE from
   there on (`connect/ncbi_socket.c:866-873`): its error post and its output fail as on a full
   disk, and the run ends with exit status 1 as NCBI's does (a `maskinfo_*` object on the closed
   standard output is a failed write of the serial stream, which LOSAT refuses, as above); before,
   LOSAT ended that run with exit status 0 where the object met the closed pipe.
   The same holds for blastdb_aliastool and blastdbcheck (the Owner, 2026-11-28 13:36 JST,
   verbatim 「Q-T8d-W=A」, line RG's question Q-T8d-W, option A: name them in this exception, stop
   at the post to a `-logfile` that is a closed pipe with exit status 0 and write no file after
   it; line RG item T8c round 3). NCBI's are ended by SIGPIPE at their first post in each of the
   268 runs of blastdb_aliastool and the 4 of blastdbcheck above. blastdb_aliastool's conversion of
   a GI list (`-gi_file_in`, and the `-gilist` of an alias that is text) writes the binary list
   through NCBI's file stream, one write for each of NCBI's words (`writedb::binary_list::write_gi_list`,
   `writedb::ofstream::OfStream`), and posts before the stream closes, so the post that ends the
   run leaves the list file as NCBI's ended process leaves it (empty for a list under 8,192
   bytes) and no alias file after it (`blastdb_aliastool::work::convert_gi_list`); an alias file
   written before its post stays. blastdbcheck ends at the post (`blastdbcheck::volume::Stop::Closed`).
   Before, LOSAT dropped the post and ran on to its end, exit status and files (1, 2 or 255 by
   the case). blast_formatter's `-logfile` and standard error are exception 5 (Q-T8b-N2=A); a failed write to its
   `-logfile` ends it with exit status 6 since version 1.50 (exception 5, RGCUT-1).
   Since version 1.41 the same holds for the messages of those tools (blastdbcmd, dustmasker,
   segmasker, windowmasker, convert2blastmask, makembindex, makeprofiledb, blastdb_aliastool and
   blastdbcheck) to a standard error whose reader has closed it, without `-logfile` (line RG item
   T8c round 3; Owner-delegated, the same standing instruction: the Owner's rule of Q-T8d-W=A
   applied to the same posts where they go to the standard error, one rule for the class; the
   option rejected is to run on and lose the messages, as before). NCBI's diagnostics handler
   writes each post to `cerr` at once (`corelib/ncbidiag.cpp:6695-6696`), and so do the
   exception reports of segmasker and convert2blastmask (`cerr << e.what()`,
   `app/segmasker/segmasker.cpp:245-246`, `app/convert2blastmask/convert2blastmask.cpp:229-230`)
   and makembindex's progress (`creating ...`, `algo/blast/dbindex/makeindex/mkindex_app.cpp:360-367`),
   so the first such write that meets the closed pipe ends NCBI by SIGPIPE: 1,244 of 1,249 runs
   (NCBI BLAST+ 2.17.0, the local official release, 2026-11-28: the 1,236 cases above and 13 of
   blastdbcheck's fixtures whose NCBI run writes to the standard error, each with a standard
   error whose reader closed it before the start and no `-logfile`; the others are windowmasker
   with `-infmt seqids`, whose GenBank loader ignores SIGPIPE as above, blastdbcheck that writes
   nothing there, and blastdbcmd's `-outfmt "%m11 %m99"`, which reports nothing). That write can
   be the configuration load's message of a malformed `.ncbirc` (exception 15), or the first
   progress line of makembindex, before its index file is made. LOSAT ends at that write with
   exit status 0 and no message (`ncbi_app::Diag::write_stderr`): the output
   written before it stays and nothing after it is written or made (makembindex no index, where
   before it wrote the whole index). An argument error keeps its usage and exit status 1
   (version 1.19, `ncbi_app::Diag::refuse`). Before, LOSAT lost the messages and ran on to its
   end and exit status. The search programs and blast_formatter are not changed (exception 5).
   Since version 1.41 the same holds for makeblastdb without `-logfile` (line RG item T8c round 4;
   Owner-delegated, the same standing instruction, the Owner's rule of Q-T8d-W=A applied as above;
   the option rejected is to run on, as before). NCBI's makeblastdb writes each post to `cerr` at
   once, so its first post there ends it by SIGPIPE: 55 of the 61 runs of line RG item T8c's probe
   (NCBI BLAST+ 2.17.0, the local official release, 2026-11-30; a standard error whose reader
   closed it before the start, no `-logfile`; posts of the configuration, the reader's argument
   errors, the build's checks before and after the log's head, `-max_file_sz`, `-taxid_map`,
   `-mask_data`, the inputs' checks, the FASTA reader, the serializer's posts of a title, the
   end's error, `~CBuildDatabase`'s messages, `-input_type blastdb` and `asn1_txt`; the other 6
   post nothing there). LOSAT ends at that post with exit status 0 and no message
   (`writedb::makeblastdb::Posts`, `writedb::build_db::stop_at_closed_pipe`): the files written
   before it stay as NCBI's ended process leaves them, the bytes its file streams still held lost
   (`writedb::ofstream::end_at_closed_pipe`), and nothing is written after it. The serializer's
   post of a title comes before the sequence before it is written, as NCBI's
   `ExtractBioseqDeflines` serializes the definition lines before `AddSequence` publishes the
   previous sequence (`objtools/blast/seqdb_writer/build_db.cpp:473-485`,
   `objtools/blast/seqdb_writer/writedb_impl.cpp:158-161`). An argument error keeps its exit
   status 1 (version 1.19; a `-taxid_map` or `-logfile` that is not accessible among them), and
   so does a refusal of LOSAT's own whose message meets the closed pipe, as `ncbi_app::Diag::refuse`
   keeps it for the other tools (`writedb::makeblastdb::finish`, `is_losat_error`; Owner-delegated,
   standing instruction 2026-09-29, restated 2026-10-07, line RG item T8c; the option rejected is
   exit status 0 for it, which would report a build that LOSAT refused as a success). Before, LOSAT
   lost the posts and ran on (the probe's runs of LOSAT before the change): after a post that did
   not end its run (a malformed `.ncbirc`, a `-mask_data` file that does not exist, letters of the
   other molecule type or letters that are not residues, an accession warning with `-parse_seqids`,
   a title that is not ASCII) it made a whole database where NCBI's makes none, or more of one than
   NCBI's ended process leaves where the post comes later in the input or in a later volume; after
   an error it ended with that error's exit status (1, 2 or 255), and a second `-in` file that is
   not FASTA left 3 files of the build where NCBI's leaves none.
   Functions: `ncbi_app::files::OutputFile` (one stream of `-out` for each program, the searches'
   `report::ostream::ReportStream` without an exception mask; `ends_like_sigpipe`), `ncbi_app::Diag`
   (the tie before a text), `report::run_files::OpenFiles::finish_streams` (the end of the
   streams after the run), `ncbi_app::files::Ostream` (makembindex's index outputs), `dustmasker::work::run`
   (`Failure::ClosedPipe`), `segmasker::work::run_masks` (`Failure::ClosedPipe`), `windowmasker::work`
   (`Failure::ClosedPipe`), `convert2blastmask::work::run_masks`
   (`Failure::ClosedPipe`), `blastdbcmd::retrieve::process` (`Stop::ClosedPipe`, `Run::post`),
   `blastdbcmd/metadata.rs` (`writedb::metadata::write_metadata`, `writedb::cout`),
   `taxonomy.rs`, `list.rs` and `mod.rs`; `writedb::build_db::endl` (`WriteDbError::ClosedPipe`)
   and `writedb::makeblastdb::CoutLog` for makeblastdb's log (`writedb::ofstream::end_at_closed_pipe`
   for its volume files, `writedb::mdb::Env` for LMDB's lock files); `makembindex::work::run`
   (`Failure::ClosedPipe`), `dbindex::factory::make_index` (`Stop::ClosedPipe`) and
   `dbindex::format::SuperHeader::save` for makembindex; `makeprofiledb::work::run`
   (`RunError::ClosedPipe`, `post_diag`, `ncbi_app::Diag::is_cerr`, `writedb::cout::cout`,
   `writedb::ofstream::end_at_closed_pipe` (`RunError::closed_pipe`),
   `makeprofiledb::rps_files::RpsVolume`,
   `writedb::writer::WriteDb::add_sequence_with_cout`,
   `writedb::writer::WriteDb::close_with_cout`, `post_writer`) for makeprofiledb;
   `rpsbproc::Report`, `rpsbproc::write_stderr_bytes` and `rpsbproc::closed_end` for rpsbproc;
   `ncbi_app::Diag::write_log_file`, `ApplicationStart::config_load` and
   `windowmasker::work::start_genbank_loader` (`OutputFile::ignore_sigpipe`) for the posts to
   `-logfile`; `ncbi_app::Diag::write_stderr`,
   `blastdb_aliastool::work::convert_gi_list`, `writedb::binary_list::write_gi_list`,
   `blastdbcheck::volume::Stop::Closed`, `dbindex::factory::make_index` and `makembindex::work` for the posts and
   messages of blastdb_aliastool, blastdbcheck and the standard error.
   Tests: `tests/tool_logfile_closed_pipe.rs`;
   `tests/makeblastdb_closed_pipe.rs` (`a_closed_pipe_at_the_first_line_makes_no_file`,
   `an_old_database_of_the_name_is_left_as_it_was`, `logfile_builds_with_the_pipe_closed`,
   `a_logfile_that_is_the_closed_pipe_makes_no_file`,
   `a_reader_gone_before_the_sequences_leaves_the_volume_empty`), `writedb/tests.rs`
   (`a_closed_pipe_ends_the_build_at_its_line`), `tests/makembindex_closed_pipe.rs`
   (`normal_index_builds_complete_with_a_closed_stdout_pipe`,
   `show_filters_ends_silently_and_help_and_version_end_with_6_on_a_closed_pipe`,
   `stat_on_a_closed_pipe_stops_at_once`, `stat_pipe_closed_after_first_line_stops_at_once`,
   `volume_and_idmap_named_fifos_stop_at_once`,
   `volume_fifo_matches_ncbi_partial_bytes_and_stat_progress`), `makembindex/tests.rs`
   (`show_filters_on_a_closed_pipe_ends_silently`), `dbindex/format_tests.rs`
   (`super_header_save_tells_a_closed_pipe_from_a_failed_write`),
   `tests/makeprofiledb_closed_pipe.rs` (`fresh_build_completes_with_a_closed_stdout_pipe`,
   `overwrite_on_closed_stdout_pipe_stops_after_deleting_existing_db`,
   `overwrite_with_regular_logfile_or_dev_full_completes`,
   `writer_cout_on_closed_stdout_pipe_stops_without_cleanup_even_with_logfile`,
   `help_version_and_dryrun_on_closed_stdout_pipe`,
   `delta_buffered_exclusion_completes_on_closed_stdout_pipe`,
   `delta_exclusion_overflow_matches_ncbi_buffer_boundaries`,
   `delta_overwrite_plus_exclusion_stops_at_delete_line`,
   `delta_writer_closed_pipe_does_not_flush_regular_logfile`,
   `delta_buffered_exclusion_before_error_on_closed_stdout_pipe`,
   `cerr_tie_matches_ncbi_combined_stream_order`,
   `delta_cerr_tie_stops_at_ncbi_point_on_closed_stdout_pipe`,
   `delta_regular_logfile_has_no_cerr_tie_and_matches_ncbi`,
   `a_closed_pipe_leaves_ncbis_bytes_where_the_run_ends`), `makeprofiledb/work_tests.rs`
   (`cout_log_buffers_exclusion_lines_until_flush_or_overflow`,
   `post_diag_flushes_cout_only_for_cerr_and_respects_empty_and_suppressed_posts`),
   `tests/rpsbproc_fixtures.rs` (`rpsbproc_gives_ncbis_bytes_on_failed_and_closed_streams`, the
   `device` rows of `tests/fixtures/rpsbproc/CASES.tsv`, and
   `rpsbproc_drops_an_argument_error_it_cannot_write`). Release-notes sentence: When the reader of `losat
   blastdbcmd`'s, `losat dustmasker`'s, `losat segmasker`'s, `losat windowmasker`'s or `losat convert2blastmask`'s output, of `losat makeblastdb`'s log, of `losat makembindex`'s `-show_filters`, `-stat`, or index outputs that are named pipes, of `losat makeprofiledb`'s log or writer output, or of `losat rpsbproc`'s report or standard error closes the pipe early, LOSAT stops at once with
   exit status 0, where NCBI's programs are ended by SIGPIPE (141).
11. **BLASTN's progress bar on a terminal** (version 1.22, 2026-11-20, recorded for the v0.2.0
   release on the Owner's choice of 2026-11-20; the Owner approved this text the same day, with no
   words: at 14:24 JST the Owner pressed "Ready for review" on pull request #1355, which its
   description named as the Owner's decision on the text). `losat blastn` on the command line draws
   a progress bar on its standard error while it searches a query batch with `-num_threads` 2 or
   more against two subjects or more (the records of `-subject`, or the sequences of `-db`); the
   serial WASI command runs on one thread and draws none. The bar is one line, redrawn in place: a
   spinner, the elapsed time, a bar of 40 columns and the number of subjects traced over the number
   of subjects (`19/33`). When the traceback of the batch ends, or fails, the bar is cleared before
   anything else is written (the batch's report, or an error): its line is blanked and the cursor
   goes back to the start of that line, so nothing of the bar stays on the terminal and what
   follows appears where it would appear without the bar. NCBI's blastn writes nothing to its
   standard error while it searches its query batches (`blastn_app.cpp:277-279`). The bar is drawn
   only when the standard error is a terminal (a pseudo-terminal too, such as the one of `script`)
   and, outside Windows, `TERM` is set and is not `dumb` (the check of the `indicatif` crate:
   `console::Term::is_term` and `console::is_dumb`); a standard error sent to a file or a pipe
   receives no byte of it. A failed write of the bar is ignored. The bytes of the standard output,
   the `-out` file and the exit status are the same with and without the bar. The library API (and
   pylosat), the Web engine and the other programs draw no bar: only the command line's
   `blastn::run` sets `BlastnArgs::progress_bar` (`LOSAT/src/algorithm/blastn/args.rs:798`,
   `blast_engine/run.rs:8018`); the library and the Web engine search through `run_local` and
   `run_local_database`, which leave it off, and ABI v1 sets it off (`LOSAT/src/web_api.rs:364`).
   The bar is made by `batch_progress_bar` (`blast_engine/subject_env.rs:49-57`: the standard error
   as its target, `ProgressFinish::AndClear` as its end, which also clears a bar dropped
   unfinished), moves on by one for each subject traced
   (`blast_engine/traceback_subject.rs:292-294` and `418-420`) and is finished at
   `blast_engine/run.rs:13533-13535`. Tests: `the_end_of_a_batch_clears_the_bar` and
   `a_search_that_stops_with_an_error_clears_the_bar` (`blast_engine/subject_env.rs`) draw the bar
   on a terminal kept in memory and check that nothing of it stays; no test runs it on a real
   terminal. Up to version 1.21 (LOSAT v0.1.0 and dev before this version) the finished bar stayed
   on the terminal, one line per query batch. Release-notes sentence: On a terminal, `losat blastn`
   with `-num_threads` 2 or more and two subjects or more shows a progress bar on the standard
   error while it searches, where NCBI BLAST+ 2.17.0 shows none; the bar is cleared when the search
   of each query batch ends, and a standard error sent to a file or a pipe gets none of it.

12. **Messages in LOSAT's words** (version 1.23, 2026-11-20; version 1.44, 2026-11-30, the names of
   NCBI's C++ Toolkit in the message bodies). The Owner, 2026-11-20 (verbatim):
   「てかメッセージとかで「BLAST+のマニュアルを参照してください」とかNCBIの文言がそのまま出てきてるやつ、全部LOSATに直しといて」;
   the prefixes stayed (the Owner's 「すべて推奨通り」 to keeping `BLAST query/options error:` and its
   siblings, the same day) until the Owner's 「Q1=B Q2=B」 of 2026-11-21 (exception 14). Where NCBI's messages name NCBI's product or show the internals of
   NCBI's C++ Toolkit, LOSAT's say it in LOSAT's words, in standard error, in the library's and the
   Web engine's errors and in an archive's messages (`Blast4-error.message`):
   - the footer of the query, input, filtering, scoring, formatting, strategy, archive and
     `blastdbcmd` taxonomy errors, `Please refer to the BLAST+ user manual.`, reads
     `Please refer to the LOSAT user manual.`;
   - an exception report (`CException::what()`, NCBI's `NCBI C++ Exception:` and one
     `T0 "<NCBI's build tree>/<file>", line <n>: Error: (<class>::<code>) <function>() - <message>`
     line for each exception of the chain) keeps the messages only: the first after the text
     before the report, each further one on its own line with NCBI's indentation; a post of an
     exception (`Error: (<class>::<code>) <message>`) drops the class and code, and inside a line
     (`Application's initialization failed (<class>::<code>) <message>`) they become `: `, as does a
     report glued to the text before it (NCBI's `<message>NCBI C++ Exception:` posts, which
     read `<message>: <message>`); when an exception's message is empty (since version 1.34,
     e.g. `GenCountsException::empty genome`), `<code>` is kept as the message so the error line is
     not blank (`Error: empty genome`, `Application's execution failed: empty genome`);
     `(m_Pos = <n>)` reads `(position <n>)`;
   - LOSAT's refusals say `the option -logfile` where they said `the NCBI C++ Toolkit option
     -logfile`, and LOSAT Web's notices no longer call the running program BLAST+.
   NCBI's diagnostic codes such as `(106.15)`, every error condition, exit status and search
   result stay NCBI's, and so do the message bodies, except that since version 1.44 (the Owner,
   2026-11-30, verbatim: 「Q-O3F-TAG：C」, the option 「C 関数名を含む本文も LOSAT の言葉に書き直す
   （`CSeq_align::GetSeqRange(): Row is empty` など）」) a body that names NCBI's C++ Toolkit (a
   class, a function or method, a member, an enumerator, or a text of the C++ library) says it in
   LOSAT's words: one table, `INTERNAL_NAMES` in `LOSAT/src/wording.rs`, holds each NCBI text and
   LOSAT's (`[Error in x_Finalize()] Exception: ` reads
   `[Error while ending a taxonomy database query] Exception: `, `Empty CBlastQueryVector` reads
   `Empty sequence list`, `Failed s_BlastXMLAddIteration Q(0/1` reads
   `Cannot write a query to the XML report`; since version 1.46 a message that starts with the
   name of an NCBI C++ method names the data or the step instead:
   `CSeq_align::GetSeqRange(): Row is empty` reads `Seq-align range: Row is empty`; since
   version 1.49 one that starts with the name of an NCBI C++ class does too:
   `CFastaReader: Near line 4, ...` reads `FASTA input: Near line 4, ...`, `CObjectOStream: error
   at byte 884: stack is empty: write fault` reads `Output stream: error at byte 884: stack is
   empty: write fault`, and `CMemoryFile: Cannot memory map file '<path>'` reads `Cannot memory
   map file '<path>'`, in LOSAT Web's check of a FASTA input as on the command line), and the
   comparisons apply it to NCBI's freezes as well. Two pieces of the input that a message quotes
   stay as they are: the gap modifier's value or name that a FASTA reader's warning quotes from a
   gap line (after `Unknown gap-type: `, `Unknown linkage-evidence: ` or `Unknown gap modifier
   name(s): `, up to the end of the line), and the string on the line after `Bad char [0x..] in
   string at line N` (or `byte N`) when it holds that byte. Since version 1.46 the getters of NCBI's
   serial objects also leave their names out, by one rule of `LOSAT/src/wording.rs`
   (`serial_getter`) for every getter whose class spells the ASN.1 type (and, for a member, whose
   method spells the member):
   `CSeq_id::GetGeneral(): Invalid choice selection: NCBI-Seqloc::Seq-id.local` reads
   `Invalid choice selection: NCBI-Seqloc::Seq-id.local (expected general)`, and
   `CSeq_inst::GetLength(): Attempt to get unassigned member NCBI-Sequence::Seq-inst.length`
   reads `Attempt to get unassigned member NCBI-Sequence::Seq-inst.length`. Since version 1.54
   the object frames of NCBI's serial errors and the texts of the C++ library read in LOSAT's
   words too: a frame says what the error was in, with the frame's type or member
   (` Frame type= eFrameClassMember, Member name= taxid` reads ` In member taxid`,
   ` Frame type= eFrameNamed, Object type= BlastOutput2` reads ` In type BlastOutput2`, and a
   frame without one, ` Frame type= eFrameArrayElement`, reads ` In an element`);
   `basic_ios::clear: iostream error` reads `output stream error`, and the C++ runtime's report
   of such an error that nothing caught, `terminate called after throwing an instance of
   'std::__ios_failure'` with `  what():  basic_ios::clear: iostream error` on the next line,
   reads `Stopped on an error that was not caught: output stream error` on one line;
   `basic_filebuf::xsgetn error reading the file: Is a directory` reads `error reading the file:
   Is a directory`; `std::bad_alloc` reads `Memory allocation failed`; a string's or a list's
   length past the library's maximum (`basic_string::_M_create`, `vector::reserve`) reads
   `String allocation: length above the maximum` or `List allocation: length above the maximum`;
   a position past a string's end, `basic_string::substr: __pos (which is 4) > this->size()
   (which is 2)`, reads `Substring: position (which is 4) > the string's length (which is 2)`;
   and `Self-reference in CSeqMap` reads `Self-reference in the sequence's segments`. A test of
   `LOSAT/src/wording_tests.rs` (`frozen_messages_name_no_internals_of_ncbis_toolkit`) fails on
   any such name in the frozen files it reads: every line of a standard
   error, an exception's report or a log (`*.err`, `*.stderr`, a name with `stderr`,
   `*.exception`, `*.log`, and a file without an extension whose first line is a post); the
   lines of a standard output or a merged stream (`*.stdout`, `*.merged`, and any other file
   without an extension, such as the bytes of NCBI's runs that a manifest names by hash), in
   LOSAT's words as the comparisons map them, that name an error or a warning
   (`Error: `, `error: `, `Warning: `, `warning: `), that start as a post without a severity
   does, with a name and `: ` or `::` (a FASTA reader's warning `FASTA-Reader: ...`,
   `Critical: ...`), or that start with LOSAT's text for an NCBI text of the table (a FASTA
   reader's warning `FASTA input: ...`, NCBI's `CFastaReader: ...`), since
   their other lines are the report's (an archive's strings, which hold the type `CFastaReader`
   of NCBI's user object after spaces, and sequence letters in lower and upper case, which the
   test cannot tell from a name), so that there it does not read the lines that continue a
   message of several lines (the object frames) nor a post without a severity that follows other
   text on its line (makembindex's `creating <file>...`); the message strings of
   an archive or a report (`*.out`, `*.asn`, `*.xml`); and the standard streams of NCBI's runs
   that a test manifest (`*.tsv`) or another text freeze (`*.txt`) holds: as hex (columns
   `*_hex`) or as text (columns `stdout` and `stderr`, and `error` and `<program>_error` for
   NCBI's error message) where its first row names such columns, and otherwise each field that
   holds an escaped line end (`\n`), as a stream of NCBI's messages ends. It does not read a
   line that holds a zero byte (binary data, such as a binary archive's), the lines that only
   NCBI's programs write, where LOSAT refuses the run or reads no network (NCBI's stack trace of
   an abort, its abort on an NCBI exception that nothing caught, its fatal post, its network
   reader's posts), the other fields of
   those files (names, command lines, counts, definition lines), the other text of a `*.txt`
   file (inputs, reports written with `-out`), and the table's own samples
   (`LOSAT/tests/fixtures/wording/samples.tsv` and `output_samples.tsv`), which are no run of
   NCBI's. The
   names that NCBI's ASN.1 specifications define (`Seq-align`, `Seq-inst.length`,
   `Blast4-request`) are words of the data formats and stay. Since version 1.25 the error
   category prefixes, the version
   statement of the search results, `-version`, `-help` and `-xmlhelp` follow exception 14. LOSAT's refusals that name
   `NCBI BLAST+` speak of NCBI's program and stay; where a refusal of LOSAT's quotes NCBI's message (an exception's
   message, a database error), the quote reads in LOSAT's words (`wording::quoted_ncbi_message`) and the refusal's other
   words and the path, id or value it names stay as they are; a test of LOSAT's source fails on a new call that takes
   NCBI's message as text without it (`from_utf8_lossy` of an exception's `get_msg()` or of a database error's text)
   outside its list of messages that no refusal quotes unmapped. One producer: `LOSAT/src/wording.rs`
   (`USER_MANUAL_FOOTER`, `INTERNAL_NAMES`; `losat_text`, which `ncbi_exception::NcbiException` applies to the
   report it builds as NCBI's, as do its posts, `post_line_in`). The comparisons with NCBI's
   freezes apply the same function to the freeze (`losat_output_bytes`; AGENTS.md rule 8).
   Release-notes sentence: Error messages refer to the LOSAT user manual and no longer show NCBI's
   C++ exception reports (source paths, class names), and the texts of `INTERNAL_NAMES` give the
   names of NCBI's C++ Toolkit in LOSAT's words (`Empty CBlastQueryVector` reads `Empty sequence
   list`, `CSeq_align::GetSeqRange(): Row is empty` reads `Seq-align range: Row is empty`,
   `basic_ios::clear: iostream error` reads `output stream error`); the
   `BLAST ... error:` prefixes and exit statuses are unchanged.

14. **LOSAT's name and version, and LOSAT's error prefixes** (version 1.25, 2026-11-21). The Owner,
   2026-11-21, on a LOSAT Web screenshot whose failed run kept an outfmt 0 output that starts
   `BLASTP 2.17.0+` under `Run 1 failed: BLAST engine error: ...` (verbatim, as session
   losat-baselines-58 recorded it): 「エラーメッセージにBLASTP 2.17.0+ とか書いてあるけどなんで？LOSATでしょ？…LOSAT全体から駆逐すべきでは？」,
   then 「Q1=B Q2=B」: Q1 B, the first line of the outputs names LOSAT (no longer the same bytes as
   NCBI's), and Q2 B, the `BLAST ... error:` prefixes in LOSAT's words. The forms
   (Owner-delegated, NW2 DECISIONS 2-4):
   - Wherever LOSAT states the running program's version it states LOSAT and LOSAT's version
     (the crate's, `0.2.0` in v0.2.0). After a program's name: `BLASTP (LOSAT 0.2.0)` where NCBI
     writes `BLASTP 2.17.0+`: outfmt 0's first line, outfmt 7's `# BLASTP (LOSAT 0.2.0)`, outfmt 5's
     `BlastOutput_version`, outfmt 13 and 15's JSON `version`, outfmt 14 and 16's `<version>`, the
     XML that rpsbproc reads and its `SESSION` line, and the descriptions of NCBI's frozen `-help`
     and `-xmlhelp` texts (`Protein-Protein BLAST (LOSAT 0.2.0)`); the program's name stays first,
     so a reader that takes the first word as the program (Biopython's outfmt 7 reader) still reads
     it. Alone: `LOSAT 0.2.0` where NCBI writes `2.17.0+` alone: an archive's (outfmt 11) and a
     search strategy's `ident`, SAM's `@PG VN:`, the first line of `-version`
     (`blastn: LOSAT 0.2.0`; dustmasker, segmasker, rpsbproc and `cleanup-blastdb-volumes.py` too, where NCBI's state their own
     `1.0.0`, `0.5.1` and `1.0`) and the program's version in `-version-full-xml` and `-version-full-json`,
     blastdbcmd's `version LOSAT 0.2.0`. rpsbproc's banner reads
     `Post-RPSBLAST Processing Utility (LOSAT 0.2.0)` (NCBI's `v0.5.1`). The program's `<version>`
     in `-xmlhelp` holds LOSAT's version number, `0.2.0`, as `-version-full-xml`'s numbers do
     (NCBI's `2.17.0`; dustmasker's and segmasker's `1.0.0`, rpsbproc's `0.5.1`).
   - The structure of the XML and JSON outputs stays NCBI's: element and member names, their order
     and nesting, the DOCTYPE (`-//NCBI//NCBI BlastOutput/EN`, `NCBI_BlastOutput.dtd`),
     `xmlns="http://www.ncbi.nlm.nih.gov"` and `xs:schemaLocation` (`NCBI_BlastOutput2.xsd`), which
     name the format's definition, not the program that ran (Biopython's `Bio.Blast` parser checks
     them).
   - The prefixes: `LOSAT query/options error:`, `LOSAT engine error:`, `LOSAT database error:`,
     `LOSAT database creation error:` (makeblastdb), `LOSAT options error:` and
     `LOSAT query error:`, where NCBI writes `BLAST query/options error:`, `BLAST engine error:`,
     `BLAST Database error:`, `BLAST Database creation error:`, `BLAST options error:` and
     `BLAST query error:`; the same length, so an archive's wrapped message keeps NCBI's wraps.
   - Kept: the `Reference:` citations, `BLAST` as the name of the method or the format
     (`# BLAST processed 2 queries`, `BLAST database`), sentences about NCBI's program
     (`output compatible with blast 2.17.0`, `NCBI BLAST+ 2.17.0 aborts`), NCBI's diagnostic codes,
     message bodies (also `BLAST failed to write output`, `BLAST ran out of memory`) and exit
     statuses, and every other byte of the outputs.
   One producer: `LOSAT/src/wording.rs` (`LOSAT_VERSION`, `REPORT_VERSION`, `ERROR_PREFIXES`); NCBI's
   frozen `-help` and `-xmlhelp` texts are printed through its mapping. The comparisons with
   NCBI's freezes apply the same mapping to the freeze (`losat_output_bytes`; AGENTS.md rule 8;
   `python3 -I LOSAT/tests/losat_wording.py map-output <file>` for an ad-hoc comparison).
   Release-notes sentence: Outputs name LOSAT and its version where NCBI BLAST+ names its own
   (`BLASTP (LOSAT 0.2.0)` in place of `BLASTP 2.17.0+`, `-version` prints `blastn: LOSAT 0.2.0`),
   and error messages start with `LOSAT engine error:` and the other `LOSAT ... error:` prefixes in
   place of NCBI's `BLAST ... error:`; every other byte of the search results is unchanged.

13. **SAM `@PG CL:`** (version 1.23, 2026-11-20, Owner-delegated, recording the decision of
   2026-10-19, `docs/decisions/OWNER_DECISIONS.md` entry 7; version 1.42, 2026-12-01,
   `blast_formatter`). BLASTN `-outfmt 17` and `blast_formatter -outfmt 17` write in the
   `CL:` tag of the `@PG` line the command line LOSAT was run with, each argument (the program
   name first) followed by one space, as NCBI's `GetCmdlineArgs` writes its own
   (`LOSAT/src/cli.rs` `command_line_bytes`); a library call, which has no command line, writes no
   `CL:` tag (`LOSAT/src/report/sam.rs` `SamDocument::finish`). The rest of the document is NCBI's
   byte for byte; the fixture comparisons leave out this tag only (`strip_sam_cl` of
   `LOSAT/tests/db_search_fixtures.py`, `LOSAT/tests/outfmt17_blastn.rs`).

15. **Unused NCBI C++ Toolkit environment variables** (version 1.37, 2026-11-28, Owner instruction
   of 2026-11-28, `docs/decisions/OWNER_DECISIONS.md` entry of 2026-11-28). LOSAT ignores four
   groups of NCBI C++ Toolkit environment variables that correspond to telemetry, C++ diagnostic
   logging/stack traces, formatter debug prints, or C++ object-manager cache tuning with no
   functional counterpart in LOSAT:
   - **`BLAST_USAGE_REPORT`**, **`NCBI_CONFIG__BLAST__BLAST_USAGE_REPORT`**, and **`[BLAST]
     BLAST_USAGE_REPORT`** in `.ncbirc` / `.ini` (any value): LOSAT sends no usage telemetry and
     does not emulate NCBI's `CBlastUsageReport` pre-`AppMain` `.ncbirc` read. Every LOSAT program
     reads `.ncbirc` once at configuration load with the post-argument registry search path,
     matching NCBI BLAST+ 2.17.0 with `BLAST_USAGE_REPORT=false` (so a malformed `.ncbirc` posts
     once rather than twice, and non-Boolean values are ignored rather than refused).
   - **`DIAG_*`** and **`ABORT_ON_THROW`**, **`DEBUG_STACK_TRACE_LEVEL`**,
     **`EXCEPTION_STACK_TRACE_LEVEL`**, **`NCBI_ABORT_ON_COBJECT_THROW`**,
     **`NCBI_ABORT_ON_NULL`**, **`LOG_TRUNCATE`**, **`LOG_NOCREATE`**, **`LOG_PERFLOGGING`**,
     **`THREAD_STACK_SIZE`**: ignored rather than refused at startup. Unsupported entries inside
     registry files (such as `[DEBUG] DIAG_POST_LEVEL` in `.ncbirc` / `.ini`), unknown
     `NCBI_CONFIG_*` variables (such as `NCBI_CONFIG__DEBUG__DIAG_POST_LEVEL`), and
     `OBJECTS_PACK_TEXTID` / `OBJECTS_PACK_GENERAL` remain refused.
   - **`GETURL_DEBUG`**: ignored; HTML runs do not print `REGISTRY: <path>` on standard error.
   - **`OBJMGR_*`**: ignored; LOSAT unconditionally uses NCBI's default object-manager cache
     bounds (`10` unlocked blobs / `10` autoreleased sequences).
   Release-notes sentence: LOSAT ignores unused NCBI C++ Toolkit environment variables for usage
   reporting (`BLAST_USAGE_REPORT`), C++ diagnostic/error-handling/thread-stack settings
   (`DIAG_*`, `ABORT_ON_THROW`, `THREAD_STACK_SIZE`, etc.), HTML URL-debug tracing
   (`GETURL_DEBUG`), and C++ object-manager cache tuning (`OBJMGR_*`); `.ncbirc` is read once at
   configuration load, matching NCBI BLAST+ with `BLAST_USAGE_REPORT=false`.

16. **Ignored `SERIAL_VERIFY_DATA_*` environment variables** (version 1.39, 2026-11-29, Owner
   instruction of 2026-11-28, `docs/decisions/OWNER_DECISIONS.md` entry of 2026-11-28). LOSAT
   ignores the NCBI C++ Toolkit serial data-check environment variables
   **`SERIAL_VERIFY_DATA_READ`**, **`SERIAL_VERIFY_DATA_GET`**, and
   **`SERIAL_VERIFY_DATA_WRITE`** at any value (`NO`, `NEVER`, `DEFVALUE`, `DEFVALUE_ALWAYS`,
   `ALWAYS`, `YES`, etc.) rather than refusing runs when those variables would alter NCBI BLAST+
   2.17.0's handling of missing mandatory ASN.1/XML members, unassigned member access, NULL list
   elements, or BLAST XML (`-outfmt 5`) output. Every LOSAT program always applies NCBI BLAST+
   2.17.0's default serial data checks.
   Release-notes sentence: LOSAT ignores the NCBI C++ Toolkit serial data-check environment
   variables (`SERIAL_VERIFY_DATA_READ`, `SERIAL_VERIFY_DATA_GET`, and `SERIAL_VERIFY_DATA_WRITE`)
   at any value and always applies NCBI BLAST+'s default ASN.1/XML checks.

17. **A failed write of the report that NCBI ends with exit code 0** (version 1.47, 2026-12-04; version 1.48, 2026-12-05,
   adds the ASCII PSSM file; version 1.53, 2026-12-05, adds the side files of outfmt 13 and 14,
   the strategy file and the object manager's failed write; version 1.56, 2026-12-05, adds the
   ASN.1 PSSM file of `-out_pssm`; the Owner's decision RGCUT-1 of 2026-12-04 13:2x JST, verbatim 「すべて推奨通り」 to line RG's
   question Q-RGCUT, option A: LOSAT no longer matches the way NCBI fails, and on a failure it
   ends with an exit code other than 0, writes no silently different output and does not panic;
   line RG-T). NCBI BLAST+ 2.17.0's search programs and blast_formatter end with exit code 0
   where a write of the report to its device (a full disk, a file at its size limit; a closed
   pipe ends NCBI's run by the signal instead, exit code 141 in a shell) fails unreported or
   after a post that the run goes on from: SAM's records (`-outfmt
   17`, whose writer drops its write errors), the bytes that NCBI's stream holds to the end of
   the formatter or to the exit (`~CBlastFormat`'s flush, the exit's), and the failed flush of
   an object stream's `Close` that posts 802.4 and goes on (such as `-outfmt 11` and
   blast_formatter's `-outfmt 8`, `9` and `12` of an archive whose report fits NCBI's buffer).
   LOSAT writes the same bytes to the device and NCBI's messages, then checks the report's
   stream once at the end of the run (`report::ostream::Core::end`): where a write of the device
   failed, the run ends with `BLAST failed to write output`, exit code 6 (NCBI's text and code
   of a failed write, `cli::NativeError::write_failure`). A run that ends with an error of its
   own keeps that error. Since version 1.48 the same holds for the ASCII PSSM file of psiblast
   and deltablast (`-out_ascii_pssm`, of one round and of every round): NCBI writes it through
   an `ofstream` that it never checks (NCBI 2.17.0 ends with exit code 0 with the file on
   `/dev/full`: frozen row `dashm.psiblast.asciifull.f20` of `f1c2_cases.tsv` up to version 1.47,
   whose form is now an arm of the test `an_unwritable_pssm_file_of_in_pssm_stops_before_round_1`),
   LOSAT writes the same bytes at the same points, goes on
   with the rounds and the other files, and ends the run, after its reports, with `BLAST failed
   to write output`, exit code 6, for a file that cannot be opened or written; a stop error of
   the run comes first (line RG-T item W2d). Since version 1.53 (line RG-T item W2c) the same
   holds for the other files of a search and for the object manager's failed write:
   - A side file of `-outfmt 13` or `14` (exception 7). A write that fails inside the document
     posts NCBI's `Error: (802.5) [<program>] CObjectOStream: error at byte <N>: stack is empty:
     write fault` (in LOSAT's words `Output stream: error at byte <N>: ...`, exception 12), and
     NCBI's run stops there with exit code 0 (`CATCH_ALL`); LOSAT's stops at the same point
     after that post, with `BLAST failed to write output`, exit code 6
     (`cli::NativeError::write_failure_after`). A failure of the file's last flush alone posts
     NCBI's chain of `cannot close output stream` and NCBI's run goes on to exit code 0; LOSAT's
     goes on in the same way, notes the failure on the run's report stream, and ends the run,
     after its reports, with `BLAST failed to write output`, exit code 6 (`Core::end`). The
     write fault is noted there too, so that a run whose error leaves it out (such as blastx's
     and rpstblastn's side files, held to the end of a run that ends without a message at a
     database header record that is cut short) ends with that text, exit code 6.
   - The file of `-export_search_strategy`, a file or `-` (the standard output). A write that
     fails while a request is written (a request that NCBI's buffer cannot hold) posts NCBI's
     write fault, and NCBI's run stops there with exit code 0 (`CATCH_ALL`; frozen row
     `big.blastp.f6.full` of `f1c1_cases.tsv`: no report, the post alone); LOSAT's stops at the
     same point after that post (`report::ostream::StrategyWriteFault`). A failure of the file's
     `Close` alone posts NCBI's chain of `cannot close output stream`, and NCBI's run goes on to
     exit code 0; LOSAT's goes on in the same way. A closed pipe on `-` ends NCBI's run by the
     signal. LOSAT writes the same bytes and NCBI's posts in its words (exception 12), and ends
     the run with `BLAST failed to write output`, exit code 6, where the write fault stopped it
     or after the search (`report::archive::strategy::end_run`, once per run, also in LOSAT
     Web's runs). With
     `-outfmt 11`, the error archive that NCBI writes after the strategy's write fault holds
     that message too (`{ code 2, message "BLAST failed to write output" }`, after NCBI's
     messages); where NCBI writes its whole archive (the failed `Close`), an error archive of
     that message alone follows it. A strategy written into the report's own stream (`-` with
     the report on the standard output) fails with the report (`Core::end`).
   - The object manager's write of an object's ASN.1 text to NCBI's failed diagnostic stream:
     once one of its messages has left the main thread's diagnostic stream failed, an empty
     location of a later annotation of a PSSM query, a subject or an ASN.1 input makes NCBI's
     object manager write the object's text to the failed stream, and its `CATCH_ALL` ends the run
     there with nothing more and exit code 0 (`objmgr::annot_index::End::FailedWrite`; the
     cases f33, k04, k07, k08, k09, k13, k16, k17 and w1 of the object manager's survey, and
     makeblastdb's D3c-6 x48 and x51). LOSAT's run, cut at the same point with NCBI's messages
     before it, ends as a failed write, exit code 6; its text is the line feed that NCBI's
     `CATCH_ALL` writes after a failed stream (`cli::catch_all_text`), and in `-outfmt 11` the
     error archive holds NCBI's messages and that line feed's empty message.
   - The ASN.1 PSSM file of psiblast and deltablast (`-out_pssm`: one round, every round of
     `-save_each_pssm`, `-save_pssm_after_last_round`; since version 1.56, line WQA item D48, with
     the Owner's answer 「Q-WQA3=A」 of 2026-12-05, whose option text asked 「失敗時は exit 6 に直す」).
     NCBI saves a PSSM through a serial object stream on a file that it opens anew at each save.
     A file that cannot be opened (a missing folder; `/dev/stdout.1` of `-save_each_pssm -out_pssm
     /dev/stdout`) or written (`/dev/full`) makes that stream post `Error: (802.5) [<program>]
     CObjectOStream: error at byte <N>: stack is empty: write fault` (in LOSAT's words
     `Output stream: error at byte <N>: ...`, exception 12) at its first write of its buffer, or,
     where the failing write falls inside the hex of the query's letters, `error at line <N>:
     PssmWithParameters.pssm.query.seq.inst.seq-data.ncbistdaa: write fault` (line 65 for
     `pol.faa` into a missing folder, line 167 for a 6,077-letter query on `/dev/full`), and
     NCBI's run ends there with exit code 0 (`CATCH_ALL`), after the report so far: psiblast's
     after the first query's report without its epilog, or round 1's report, and deltablast's with
     `-save_each_pssm`, which saves before round 1, before any report. NCBI 2.17.0's bytes, frozen in the rows
     `db.ps.asn.nodir.7` (`-out_pssm` into a missing folder, byte 4093) and `db.ps.it.nodir.6`
     (`-num_iterations 3 -out_pssm` into one, byte 4093) of
     `LOSAT/tests/db_search_manifest/psiblast.tsv`, whose runner adds `-out_ascii_pssm` to these
     rows (NCBI's PSSM then holds its diagnostics, a longer text), and read from NCBI's runs for the
     cases that `LOSAT/tests/psiblast_pssm_files.rs` pins: the same two commands without
     `-out_ascii_pssm` (byte 4089), psiblast on `/dev/full` (byte 12105), and deltablast's
     (byte 4094; 12118 on `/dev/full`).
     LOSAT writes the same report bytes and the same post, makes no file for a name that cannot be
     opened, and ends there with `BLAST failed to write output`, exit code 6
     (`cli::NativeError::write_failure_after`, `report::ostream::write_object_file`), on the
     command line, in the library and in LOSAT Web alike. Where only the file's last flush fails,
     NCBI posts its chain of `cannot close output stream` and goes on to exit code 0; LOSAT's
     command line goes on in the same way and ends the run, after its reports, with `BLAST failed to
     write output`, exit code 6, and a library call or a LOSAT Web run ends there with that chain
     (`Core::end`). A run that ends with an error of its own keeps that error. The PSSM file may
     now also be the standard output, the standard error or the `-out` file (psiblast's `-out_pssm`
     and `-out_ascii_pssm`), as NCBI writes it, each save among the report's writes; LOSAT refused
     these before.
   A run whose writes all succeed is identical to NCBI's.
   Release-notes sentence: A failed write of the report (a full disk, a file size limit, a closed
   pipe) now ends with an error in SAM output, and in the other formats when only the end of the
   report failed. Before, these ended with exit status 0. psiblast and deltablast end with an
   error too when the ASCII PSSM file (`-out_ascii_pssm`) cannot be written, every search
   program when a side file of `-outfmt 13` or `14` or the strategy file of
   `-export_search_strategy` cannot be written, and a run that NCBI's object manager cuts at a
   failed write of a message. psiblast and deltablast end with an error too when the PSSM file
   `-out_pssm` cannot be opened or written (NCBI ends with exit status 0 after its message), and
   they now run, as NCBI does, with a PSSM file that is the standard output, the standard error
   or the `-out` file.

## Decided handling that is not an exception

- **File names that are not UTF-8** (`-query`, `-subject`, `-out`): LOSAT rejects them
  with an explicit "not supported by LOSAT" error instead of printing them differently
  (NCBI prints the raw bytes). BLASTN in S07+++b; the other programs in their sessions;
  `losat rpsbproc`'s `-i`, `-o` and `-d` before it writes anything (line PS, item PS16a).
- **`.ncbirc`**: LOSAT rejects, with an explicit error, an NCBI configuration file that
  NCBI would read and that sets a key changing the program's output (for BLASTN, for
  example `[BLAST] LONG_SEQID`; the list comes from the NCBI source). A `.ncbirc` that
  only sets keys without an output effect (such as `BLASTDB`) is accepted. BLASTN in
  S07+++b.
- **NCBI C++ Toolkit words** (`-version`, `-version-full*`, `-dryrun`, `-logfile`,
  `-conffile`, `-xmlhelp`, `-help-full`; decisions D9 and D14 of
  `docs/evidence/losat_web_e2e/AUTHORITY.md` §M): LOSAT rejects them with the explicit
  "not supported by LOSAT's <PROGRAM>" error, in an option's place and, since version 1.4
  (accepted by the maintainer on 2026-10-05 in Session S08+b, plan DW-19), also in an
  option's value (`-out -version`), where NCBI's argv pre-pass (`ncbiapp.cpp:926-1001`)
  acts on them up to `--` (it prints the version and exits 0, drops `-dryrun`, or takes
  the next word as the log or configuration file). BLASTN, BLASTP, TBLASTN, TBLASTX and the
  adapter's `validate` (S08+a). A last `--` changes nothing, as in NCBI
  (`ncbiargs.cpp:2866-2872`); a word after it is an argument error, NCBI's.
  Since version 1.11 `-logfile` and `-conffile` are no longer refused on the command line of
  BLASTN, BLASTP, BLASTX, TBLASTN, TBLASTX, PSIBLAST and RPSBLAST (and `-conffile` of
  makeblastdb and blastdbcmd): they run as in NCBI (`README.md`, NCBI C++ Toolkit options).
  The library API (until version 1.21) and the Web engine (until line RG item E1w-3a) refused them.
  BLASTX refuses the other words by name, as the other programs do. Since version 1.12 `-dryrun` is no longer refused on
  the command line of those seven programs, makeblastdb and blastdbcmd: the arguments are read
  and checked, then nothing runs, exit status 0, as NCBI's default `DryRun`
  (`ncbiapp.cpp:705-707`, 292-296). An argument error is reported as without `-dryrun`
  (NCBI's). Until version 1.28 the parser's refusals of an NCBI option that LOSAT does not run, or
  of a value form it does not read, stayed with `-dryrun` (LOSAT had no definition to check them as
  NCBI does; line RG DECISIONS E1b-2); since version 1.29 LOSAT's refusals of such an option, and
  of a value that is not UTF-8, come after NCBI's reader and after the dry run's end, so a dry run
  of such a command line ends with exit status 0 as NCBI's does (line RG DECISIONS K4i-2b-2 (1));
  `losat rpsbproc`, whose dry run reads its arguments, refuses them first. The refusals of registry
  and environment settings stay (for example `[DEBUG] DIAG_POST_LEVEL` in a registry file makes
  NCBI write `DryRun`'s message; DECISIONS E1b-6; the `DIAG_*` environment variables themselves are
  ignored since version 1.37, exception 15). The library API
  refused it until version 1.21, and the Web engine until line RG item E1w-3a. Since line RG item
  E1w-3a the Web engine (ABI v2: BLASTN, BLASTP, BLASTX, TBLASTN and TBLASTX) runs `-logfile`,
  `-conffile` and `-dryrun` as the command line does: every `validate` and `run` makes NCBI's
  application start, the file of `-conffile` is a file that the page gives the engine, the `-logfile`
  file comes back as a file of the run, and a `-dryrun` run reads no record and writes no output (a
  `-logfile` name with a directory, refused until line WQA's sweep D11 of 2026-11-20, is read as the command line on Linux reads it where the name's directories exist). Since version 1.21 the library API (and
  pylosat) runs `-logfile`, `-conffile` and `-dryrun` as the command line does (line RG item
  E1w-2): every search or tool call runs the application start at its beginning (since version
  1.26, line LIB item E1; until then a search call ran it when its arguments had one of them or
  where it read NCBI's settings); the `-logfile` file gets what the command line writes there, the registry
  and environment settings that the command line refuses are the call's error, and a `-dryrun`
  call reads no record and searches nothing (an empty report per format, no `-out` file). The
  library's tools print the versions to their output. Since version 1.15 `losat rpsbproc` runs the three on the command
  line too: `-logfile` takes rpsbproc's diagnostics (its `LOG_POST_X` messages and the reports
  of an exception; its own `cerr` lines stay on the standard error), `-conffile` is loaded in
  place of `rpsbproc.ini`, and `-dryrun` runs rpsbproc's own `DryRun` after its `Init`
  (`rpsbproc_main.cpp:924-932`: the input, output and data files are opened and loaded, then
  `Dryrun passed, ...` or `Dryrun failed, error subcode = N`, exit status N). LOSAT's refusals in
  that start (a file name, a registry or environment setting) stay with `-dryrun`; those of what
  only the run reads (the XML input, the archive) do not apply, as NCBI's `DryRun` reads no
  archive (line RG DECISIONS E1c-2). Since version 1.17 `-help-full` is no longer refused: every
  program writes its `-help` text, as NCBI's programs write the bytes of `-help`
  (`ncbiapp.cpp:685-697`; NCBI's makeblastdb adds its hidden `-randomize`). Since version 1.29 the
  texts of `-help`, `-help-full` and `-h` are NCBI BLAST+ 2.17.0's frozen texts in LOSAT's words
  (exceptions 12 and 14), and makeblastdb's `-help-full` lists the hidden `-randomize` as NCBI's
  does. The reader stops at `-h`, `-help` and `-help-full` as
  NCBI's (`ncbiargs.cpp:2840-2852`): an argument after one is not read. `-xmlhelp` (in an option's
  place) and the full versions stay refused, in makeblastdb too (line RG item E2); since version
  1.20 `-xmlhelp` is not refused on the command line (exception 1): it stops the reader as `-help`
  does and prints NCBI's XML without the arguments refused by name (`ncbiapp.cpp:685-690`,
  `ncbiargs.cpp:3870-3950`), and the library API and the Web engine refuse it, in every program
  (line RG item E2x). The library API
  answers `-help-full` as `-help` (the help text in its error), and the Web app and ABI v1's BLASTX
  and TBLASTN refuse it with their other help words. Since version 1.19 the full versions are no
  longer refused: every program prints `-version-full`, `-version-full-xml` and
  `-version-full-json` where NCBI's application reads them (`ncbiapp.cpp:980-997`, before `--`, in
  an option's value too, before the configuration and the arguments), in NCBI's forms
  (`version.cpp:728-884`) with NCBI's first line and the application's version, and LOSAT's
  package as in `-version`: the text's `Package:` line names LOSAT, the XML and JSON package is
  `LOSAT` with its version, and the values that NCBI's build writes about itself
  (`Package-Config`'s configure line, `Build-Signature`, the build dates and revisions,
  `Stable-Components-Version`, `Production-Version`, `Built-As`, rpsbproc's toolkit component)
  are not written; the keys NCBI writes whenever there is a package stay, empty (line RG
  DECISIONS E3-1). The library API and the Web engine refuse the versions, `-version` too, but
  in blastdbcmd, dustmasker, segmasker, windowmasker, convert2blastmask, makembindex and blast_formatter, whose library runs print them as
  their `-version` (E3-2), and, since version 1.21, makeblastdb, whose library run prints them
  to its output (line RG DECISIONS E1w2-6). A failed write of a program's
  version, help or argument error (`-version > /dev/full`) is dropped, as NCBI's `cout` drops it
  (exit status 0 for a version or a help), where LOSAT's earlier write panicked (exit status
  134); a closed pipe there is exception 10 (rpsbproc's since version 1.38, which withdraws
  exception 9; E3-3). Since version 1.51 a failed write of a version or a help ends with `BLAST
  failed to write output` and exit status 6, at a closed pipe too (exception 10).
- **FASTA input that NCBI's `CFastaReader` reads differently**: the explicit rejections
  stay (TD-12) until a dedicated session before S17 ports the `CFastaReader` functions
  on the path, together with the adapter's index scan (plan §10).

## Closed earlier items (accepted as recorded)

- The V-PERF judgements of E1a, E1b and E1c (no regression: the alternating 12-sample
  measurements gave ×0.989 to ×1.008 where the 3-sample runs had exceeded +5%).
- The two CLI behaviour differences of E1c: write failures are reported instead of
  being ignored with exit code 0 (item 3 above governs the exit code); the order of
  LOSAT's own diagnostic stderr lines (not NCBI output).
