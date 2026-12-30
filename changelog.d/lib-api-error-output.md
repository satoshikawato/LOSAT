- Python (`pylosat`): a failing call now keeps what it wrote before the failure. Every exception
  (`LosatError`, `ArgumentError`, `InputError`, `SearchError`) carries `diagnostics_bytes` (what
  the command line writes to its standard error before the error, except where the manual lists
  otherwise, such as an `InputError` that comes after what the command line writes or refuses
  first, and an error of the query batch size from the environment, which `Search.run` without reports and
  `Search.batches` give without the run's warnings that the command line writes before it; a
  failing step of `Search.batches` carries what its own batch wrote, so that the call's is
  `b"".join(b.diagnostics_bytes for b in seen) + error.diagnostics_bytes`; for a tool, its whole
  standard error), `output_bytes` (a tool's standard output, such as the records that
  `blastdbcmd -entry_batch` found before it ends with exit status 1 on an ID it does not find)
  and `reports` (for `Search.run` with reports, one `(outfmt, bytes)` per requested format: the
  reports of the query batches before a failure in a later batch, as the command line writes them
  to its standard output before it ends, and `b""` for a format whose search did not start).
  Before, these bytes were dropped; `message_bytes` is unchanged, and a `KeyboardInterrupt`
  between batches carries nothing.
- Rust library (`losat::api`): `run_collect_written` and `run_batches_written` are `run_collect`
  and `run_batches` whose error is `Failed`: the error, the bytes written to each requested report
  and the diagnostics written before it, as `run`'s writers hold them (`run_batches_written`'s
  error of the query batch size from the environment comes without the run's warnings that `run`
  writes before it). `Batches::failed_diagnostics` gives what a failing batch wrote before its
  error. `run_collect` and `run_batches` are unchanged.
