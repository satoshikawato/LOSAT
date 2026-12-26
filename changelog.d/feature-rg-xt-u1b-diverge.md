- In `blastn`, `blastp`, `psiblast`, `blastx`, `tblastn` and `tblastx`, when a call writes several
  `-outfmt`s from one run, each format's report is now what that format's command line alone
  writes, also where one search for all formats used to refuse or fail the call. This covers the
  Rust library's `losat::api::run` and `losat::api::run_collect`, `pylosat`, and LOSAT Web (which
  writes a run's own `-outfmt` alongside `0`, `6`, `7` and `11`). One-format calls and the command
  line do not change. For example, in LOSAT Web, a `blastn` search with `-dbsize` over a database
  list that keeps no sequence now writes the tables and `-outfmt 0`; only `-outfmt 11` holds its
  refusal. A library or `pylosat` call still fails when a format fails on its own command line,
  with that format's message. A LOSAT Web run fails only when its own `-outfmt` fails; another
  format that fails shows its own message, and the others are written. A call takes no more
  searches than before where one search serves every format; each format it cannot serve costs one
  more search of the same inputs. A call that fails can cost such searches too before it reports.
- In `tblastn` (also on the command line), when a query batch ends the run with an error after its
  alignments read database titles, NCBI BLAST+'s messages about those titles (such as its
  `(803.7)` error about a byte it replaced in a title) are now written with that batch's other
  messages before the error, where NCBI BLAST+ 2.17.0 writes them, and the batches after it write
  none. Previously, they came after the messages of the last reported query.
