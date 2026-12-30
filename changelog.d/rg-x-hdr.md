- `losat blastn`, `blastp`, `blastx`, `tblastn` and `tblastx` against a database (`-db`): when the
  database's files are not already in memory, the step that reads the descriptions of the subjects
  a search found can take less time: 3 to 4 times less for `blastp -task blastp-fast` with 1,000 and
  3,000 queries against swissprot (`-max_target_seqs 20`, 1 and 8 threads). The reports do not
  change.
