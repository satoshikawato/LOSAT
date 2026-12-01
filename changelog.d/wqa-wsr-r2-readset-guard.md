- Test tooling: a read-set guard (`LOSAT/tests/readset_guard.py`, run in CI under strace) checks that the files a run
  opens to read are the files its `-logfile` refuses, for 40 command lines of every program over a corpus with v4 and
  v5 databases, an alias, a taxdb, lists, counts, a strategy and an archive. A read the refusal misses lets `-logfile`
  write into an input; a refusal of a file the run never opens stops a command NCBI BLAST+ runs. The findings of open
  items are listed per row, so each fix flips its rows. No product change.
