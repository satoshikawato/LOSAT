- In `blastn`, `blastp`, `psiblast`, `blastx`, `tblastn` and `tblastx`, when a call writes several
  `-outfmt`s from one run, each format's report is now, except in rare cases (below), what that
  format's command line alone writes, also where one search for all formats used to refuse or fail
  the call. This covers the Rust library's `losat::api::run` and `losat::api::run_collect`,
  `pylosat`, and LOSAT Web (which writes a run's own `-outfmt` alongside `0`, `6`, `7` and `11`).
  For example, in LOSAT Web, a `blastn -outfmt 6` search with `-dbsize` over a database list that
  keeps no sequence now writes the tables and `-outfmt 0`; only `-outfmt 11` holds its refusal.
  Before this version, a `tblastx` call of `-outfmt 8`, `9`, `11` or `12` beside `5`, `6`, `7`,
  `10`, `18` or `20` over databases that use one sequence ID for sequences of different lengths
  (for example two assemblies that both have a `contig_1`) could write wrong subject positions for
  minus-strand matches in the `8`, `9`, `11` or `12` report; those positions are now what that
  format's command line writes. Before this version, a `psiblast` call with several rounds and
  `-outfmt 8` or `9` beside other formats could leave out the later queries of the `8` or `9`
  report, without a message, when LOSAT refused `-outfmt 0`, `6` and `7` for a sequence that a later
  round found; the report is now whole. Except in the rare cases below, a library or `pylosat` call
  still fails when a format fails on its own command line, with that format's message. A LOSAT Web
  run fails only when its own `-outfmt` fails; another format that fails shows its own message, and
  the others are written. A call takes no more searches than before where one search serves every
  format; each format it cannot serve costs one more search of the same inputs. A call that fails
  can cost such searches too before it reports. In rare cases, as before this version, a call of
  several formats can still succeed and write a format whose own command line stops with an error,
  or write a format with other bytes than its own command line writes (such as another identity
  percentage, or an ID with or without its version). For example, in `blastn`, `blastx`, `tblastn`
  and `tblastx`, when the call's first format is `-outfmt 8`, `9`, `11` or `12`, several version 5
  databases are searched together (a `-db` list or an alias database), and one of them was made
  without an accession table (`makeblastdb` without `-parse_seqids`), a later `-outfmt 5`, `6`, `7`,
  `10`, `18` or `20` whose own command line stops with
  `LOSAT database error: DB contains no accession info.` can still be written. To be sure of a
  format's report, run that format alone on the command line.
- In `tblastn` (also on the command line), when a query batch ends the run with an error after its
  alignments read database titles, NCBI BLAST+'s messages about those titles (such as its
  `(803.7)` error about a byte it replaced in a title) are now written with that batch's other
  messages before the error, where NCBI BLAST+ 2.17.0 writes them, and the batches after it write
  none. Previously, they came after the messages of the last reported query.
