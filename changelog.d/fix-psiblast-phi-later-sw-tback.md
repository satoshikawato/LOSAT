- `psiblast -phi_pattern` with more than one round (`-num_iterations` other than 1) now takes
  `-use_sw_tback` in the rounds after the first, like NCBI BLAST+ 2.17.0: those rounds redo their
  alignments with Smith-Waterman traceback and write NCBI's bytes (round 1, the pattern search,
  takes none, as in NCBI BLAST+). Before, a build with debug assertions stopped with an internal
  error and a release build refused the search without saying why.
