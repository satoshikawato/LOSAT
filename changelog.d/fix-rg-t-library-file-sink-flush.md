- The search entry's internal file sink (`OutputSink::File`, used only by LOSAT's own tests; the
  command line, `losat::api` and LOSAT Web write through other sinks, so users see no change) now
  ends a run whose file cannot be written with "BLAST failed to write output", as `run_to_file`
  does. Before, such a run returned the device's error, or Ok where only the file's last write at
  the end of the run failed.
