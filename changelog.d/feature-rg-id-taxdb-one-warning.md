- With a `taxdb.btd` that is shorter than `taxdb.bti` says (a broken or mixed taxonomy download),
  the database searches, `blast_formatter`, `blastdbcmd`, `blastdbcheck`, `dustmasker`,
  `segmasker`, `windowmasker` and `makembindex` print one warning that says what to do, instead of
  NCBI's `[blastp] Error: ` text once for each lookup. The report is unchanged. Most runs that
  LOSAT refused over such a file are now written with NCBI's report. In the BLAST archive of
  `psiblast` and `deltablast` (`-outfmt 11`) the messages hold that one warning in place of NCBI's.
  `makembindex` writes NCBI's own messages about a damaged taxonomy database with their severity in
  front, as NCBI does (`Error: Error: Tax database file has wrong magic number.`).
