- Rust library (`losat::api`): a program can stop a running search from another thread, inside a
  query batch too. `Inputs::stop(&signal)` gives a search a `StopSignal`; after
  `StopSignal::stop()` the call (`run`, `run_to_file`, `run_collect`, `run_batches`) returns
  `Error::Stopped` in place of a result, and the same `Search` can be used again.
  `Queries::stop(&signal)` does the same for a call of a `Session`, which stays open. Before, a
  search could be left only between two query batches of `run_batches`.
