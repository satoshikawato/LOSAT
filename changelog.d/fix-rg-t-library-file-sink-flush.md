- The search entry's internal file sink (`OutputSink::File`, which LOSAT's own tests use; the
  command line, `losat::api` and LOSAT Web write through other sinks) now ends a run with "BLAST
  failed to write output" when a write of its file fails, also when only the file's last write
  at the end of the run fails; before, such a run returned Ok. Outputs do not change.
