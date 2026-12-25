- `tblastn`, `tblastx` and `blastx` (its direct seed loop) on x86-64 CPUs with AVX2 and POPCNT, for the
  lookup tables of word size 3 that they scan on presence bytes (not tblastx's sparser tables, which
  take the branch-free scan, and not the compressed tables of larger word sizes, such as those of
  `-task tblastn-fast`): the lookup scan's copy of each candidate word's hits keeps its place in the
  candidate list and in the offset array as pointers through each block of words, instead of making it
  again from counts for every word; one protein searched against the human genome takes about 4 % fewer
  cycles. The output is the same. `LOSAT_X_COPYHOLD=0` copies as before
  ([diagnostics](docs/agents/diagnostics.md)).
