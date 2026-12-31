- `makeprofiledb` and `blastdbcheck` no longer empty an input whose name as written is that of `-logfile`
  where NCBI's path rules read the name as another file (`-logfile link/../b.smp` with `link` a symbolic
  link, or `-in ' s.lst' -logfile ' s.lst'`): the run is refused before the log is opened, as
  `makeblastdb`'s was. All three also refuse an input that is named by a spelling of `-logfile` that only
  NCBI's argument reader takes, such as `-logfile-file FILE`: `makeblastdb -in q.fa -logfile-file q.fa`
  wrote its log into `q.fa` and built a wrong database with exit status 0. NCBI BLAST+ 2.17.0 writes into
  the input in each case.
- `makeblastdb` sends its warnings and errors where NCBI's does when `-logfile` is spelled
  `-logfile-file FILE` (the standard error; the log goes to FILE) or is the value of another option
  (`-title -logfile`). It went by the log's option, so `-in w.fa -logfile-file ' w.fa'` put them into
  the input. With `-logfile-file FILE`, a run that ends before the log is opened (a missing input
  database, no usable name or title) leaves no empty FILE, and the error for an empty name reads as
  NCBI's. `-logfile FILE` with an ordinary name works as before.
