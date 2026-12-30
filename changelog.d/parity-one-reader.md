- tests: the frozen-output checks (`db_search_fixtures.py`, `blastn_regression_fixtures.py`, `fasta_input_fixtures.py`)
  now run a `losat` built with `--all-features` when `LOSAT_BLASTX_WORKER_LOG` names a file. Before, they removed the
  variable and that build's searches that use its worker probe ended with exit status 101. LOSAT's output does not
  change.
