- Date: 2026-12-23
- Entry: the explicit rejection of version 1.72 of a windowmasker counts file whose `##pct:` line
  holds a number that C++ libraries read differently (`inf`, `nan`, a hexadecimal number, a number
  with letters after it, one past the range of a double or below the range of a normal one), with
  `-convert` or a `-t_*_pct` option, removed: LOSAT reads such a number on every platform as NCBI
  2.17.0's Linux build reads it (libstdc++), as it reads the numbers of an rpsblast `.aux` file
  through the same reader (#2189), and writes NCBI's output (fixture rows `p_pct_lib`,
  `v_pct_lib` and `v_pct_lib_a` to `v_pct_lib_c` of `LOSAT/tests/windowmasker`); the rule-2 item
  of version 1.72 says how each is read, and its rule-3 item keeps the binary largest count of
  4294967295 (Owner-delegated, standing instruction 2026-09-29, restated 2026-10-07: one rule for
  the platforms, NCBI's Linux build, as AGENTS.md `PD-NCBI-PLATFORM-VARIANCE` gives it (native
  results never authorize platform-specific LOSAT behavior) and as OWNER_DECISIONS.md
  `makedb-v5-20261029` row 28 of 2026-10-30 applies it to a byte of a FASTA id; line RL4 item
  winmask-pct-platform-numbers)
