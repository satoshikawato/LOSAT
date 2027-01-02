- Library: with the environment variable `BATCH_SIZE=0`, `run_batches` with `tblastx` (and pylosat's `batches`) now
  ends with the error `Empty sequence list`, as `losat tblastx` and `run_collect` do. Before, it searched all queries.
