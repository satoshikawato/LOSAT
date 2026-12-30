- `makeprofiledb` and `blastdbcheck` no longer empty an input whose name as written is that of `-logfile`
  where NCBI's path rules read the name as another file (`-logfile link/../b.smp` with `link` a symbolic
  link, or `-in ' s.lst' -logfile ' s.lst'`): the run is refused before the log is opened, as
  `makeblastdb`'s was. NCBI BLAST+ 2.17.0 empties the input.
