- ci: a pull request that changes only documents or LOSAT Web no longer builds and runs the Rust tests that
  read none of its files, and `fast output regressions` counts only the pull request's own files, not those
  merged into dev since it was opened. Runs on dev and main are unchanged. LOSAT itself does not change.
