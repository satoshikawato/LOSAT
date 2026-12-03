- `psiblast -phi_pattern` with `-num_iterations` other than 1 and `-use_sw_tback`: refused with a
  message naming `-use_sw_tback` and the rounds after PHI-BLAST's round 1 (previously, a build with
  debug assertions panicked with exit status 101 and a release build printed a message without
  saying what was refused). Single-round searches (`-num_iterations 1`) and all other `psiblast`
  and `deltablast` `-use_sw_tback` searches are unchanged.
