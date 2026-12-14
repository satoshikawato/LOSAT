- `blastp` with composition-based statistics on more than one thread (with or without
  `-use_sw_tback`): where a redone match's E-value is not a number (NaN), the parallel redo could
  stop with an internal error or leave out a match that the one-thread search keeps; it now redoes
  that match where the one-thread search does, so the output is the same at every thread count.
  No input is known to give such an E-value.
