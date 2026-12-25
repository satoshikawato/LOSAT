- `tblastn`, `tblastx` and `blastx` (its direct seed loop) on x86-64 CPUs with AVX2 and POPCNT: the
  lookup scan lists the candidate words of a block eight at a time with one store, instead of one
  store per word; one protein searched against the human genome takes about 2 % fewer cycles. The
  output is the same. `LOSAT_X_LISTSTEP=0` lists a word at a time
  ([diagnostics](docs/agents/diagnostics.md)).
