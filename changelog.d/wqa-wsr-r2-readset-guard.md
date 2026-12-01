- Test tooling: a read-set guard (`LOSAT/tests/readset_guard.py`, run in CI under strace) checks that the files a run
  opens to read are the files its `-logfile` refuses, for 51 command lines of 20 programs over a corpus with v4 and v5
  databases, an alias, a domain database, a taxdb, a taxonomy database, lists, counts, profiles, a strategy and
  archives. It also names, as `-logfile`, each path a run looks for and does not find. A read the refusal misses lets
  `-logfile` write into an input; a refusal of a file the run never opens stops a command NCBI BLAST+ runs. The
  findings of open items are listed per row, so each fix flips its rows. No product change.
