- `tblastn` searches of four or more query batches that run side by side on several threads use less
  memory against many subjects: they keep the subjects' translations only for a window of consecutive
  subjects (512, or more when the subjects are short) instead of for the whole search. The output is
  the same. A genome of a few long sequences and many short ones, at enough threads, keeps all its
  translations as before.
  `LOSAT_X_TBNPAGES=0` keeps every translation to the end of the search
  ([diagnostics](docs/agents/diagnostics.md)).
