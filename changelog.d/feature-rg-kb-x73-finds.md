- `blastx`, `rpstblastn` and `tblastn` with `-parse_deflines` now write NCBI BLAST+ 2.17.0's report
  where a query has the id of a reported database sequence and NCBI cannot look that id up in the
  database (such as `gnl|PIG|x001`): NCBI takes the query's own record and never makes the lookup.
  LOSAT refused the pairwise and query-anchored formats (`-outfmt 0` to `4`) for such a run, and
  `blastx` and `tblastn` wrote NCBI's tables with a warning (`Error pre-fetching sequence data`)
  that NCBI does not write. The tables and other formats of `rpstblastn` for such a query are still
  refused.
  Where another query batch reports the same sequence without having its id (`BATCH_SIZE=1`), LOSAT
  now writes that batch's report up to the place where NCBI stops, and ends with NCBI's error and
  exit status 255. `blastp`, `psiblast`, `deltablast`, `blastn` and `tblastx` already did this.
  Where the run ends in this way at another sequence, before a later query batch that also reports
  the first one, `tblastn` and `blastp` refused the whole run; they now write NCBI's report up to
  that end.
- `blastx`, `rpstblastn` and `tblastn` no longer refuse a reported database sequence that has a tax
  id and the id of a query because the taxonomy database (`taxdb.bti`, `taxdb.btd`) is damaged: NCBI
  takes the query's record and reads no taxonomy for it, as `blastp`, `blastn` and `tblastx` already
  did.
