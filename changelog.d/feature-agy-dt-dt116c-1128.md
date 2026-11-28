- BLASTN: preliminary score-only greedy alignment (`x_greedy_fused`) cuts inner-loop register
  pressure and cold-cell call overhead by using branchless `select_unpredictable` for the diagonal
  recurrence, packing `(curr_extent, curr_diag)` into one `i64` key, moving `longest_match_run` to
  the cold state so `x_cell_cold` takes six register arguments without `sret`, outlining the
  non-unit `xdrop_score` floating-point division, and giving each `(REVERSE, WIDE)` instance its own
  stack frame. On 1-core timed runs (megablast), cycles drop 8.7% on QIIME 2, 8.3% on rBLAST, and
  4.5% on ECTyper with identical output bytes and max RSS.
