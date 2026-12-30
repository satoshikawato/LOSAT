- tests: the frozen-output checks (`db_search_fixtures.py`, `blastn_regression_fixtures.py`, `fasta_input_fixtures.py`)
  keep `LOSAT_BLASTX_WORKER_LOG`, so a `losat` built with `--all-features` writes its worker record in these runs.
  LOSAT's output does not change.
