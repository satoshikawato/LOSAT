- LOSAT Web: "Run LOSAT" of the Tools pages (Format Archive, makeblastdb, Masking, WindowMasker) has the same
  Cancel beside "Starting…" as a search. A file on a network share that does not answer and that the check of a tool's
  options reads (the sequences of Masking and of WindowMasker's Mask, a `-conffile` file) kept every search and tool
  waiting until the page was reloaded. Now they run once that file is removed from the page, or a start that waits
  for it is cancelled, also those that were started before.
- Web engine (npm package `losat`): `engine.validateTool` takes a `signal` that ends the check. When the check has not
  answered a second later, its worker ends with it; a run that waited behind it goes to the next worker.
