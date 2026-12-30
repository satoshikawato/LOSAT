- Rust library and pylosat, `psiblast` over several queries: when the ASCII PSSM file of one query cannot be
  written, `run_batches` (Python: `Search.batches`, and `Search.run` without a report) searches the later
  queries too and writes their files, and gives the error after the last batch, as the command line does.
  Before, it stopped at that query; with `run_batches` and `Search.batches` the hits of that query were lost.
