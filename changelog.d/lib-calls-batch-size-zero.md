- Library: where an environment variable leaves a query batch no letters (`BATCH_SIZE=0` with `tblastx`,
  `CHUNK_SIZE=1000` with `blastn`), `run_batches` and pylosat's `batches` now end with the error
  `Empty sequence list`, as the command line and `run_collect` do. Before, they searched all queries.
