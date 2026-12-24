- A `-logfile` naming a file that the run would read only after an error that stops it first is now
  the run's log, as in NCBI BLAST+: a search whose `-outfmt` is out of range, `blastn` with `-db`,
  a taxid list (`-taxids`, `-taxidlist` or their negative forms) and `-window_masker_taxid`, and
  `blastdbcmd` stopped on a version 4 database by the id `gnl|BL_ORD_ID|0` (with `-entry_batch`
  without `-get_dups`, or where that id comes first) make that log, or open the file that is there
  to append, and write NCBI's error where NCBI writes it (into the log in `tblastx`, `rpsblast`,
  `rpstblastn` and `blastdbcmd`, on the standard error in the other searches), with NCBI's exit
  status. Before, LOSAT refused such a `-logfile` (for example `taxdb.bti`,
  `taxonomy4blast.sqlite3` or a file of the database) with exit status 1.
