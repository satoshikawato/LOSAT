- `blastp` on more than one thread, with composition-based statistics (with or without
  `-use_sw_tback`) or with `-comp_based_stats 0 -use_sw_tback`: where a redone match's E-value is
  not a number (NaN), the parallel redo could stop with an internal error or report other matches
  than the one-thread search; it now redoes each such match where the one-thread search does, so
  the output is the same at every thread count. No input is known to give such an E-value.
