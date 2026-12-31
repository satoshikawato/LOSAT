- `cargo test --all-features` and a binary built with `--all-features` no longer need
  `LOSAT_BLASTX_WORKER_LOG`: without it `blastx`, and every search with more than one thread, ended in a
  panic. The variable still names the file of the diagnostic feature `blastx-worker-probe`; a file that
  cannot be written gives one line on standard error, and the search goes on. The default build has none of
  this code.
