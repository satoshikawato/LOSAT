- Date: 2026-12-30
- Entry: the refusal of profile databases of another matrix or other gap costs than BLOSUM62 11/1 (rpsblast, rpstblastn,
  deltablast's domain search) is withdrawn: NCBI BLAST+ 2.17.0's output is defined for them, and LOSAT writes it. NCBI
  copies the `.aux`'s matrix name and gap costs into the search's options at the set-up (`setup_factory.cpp:72-84`), so
  every score, statistic, cutoff and rescaled profile is that matrix's; the formatter is made before it, so outfmt 0
  counts the positives and draws the middle line with BLOSUM62 (`rpsblast_app.cpp:162-186`) while outfmt 5 and 13 to 16
  use the `.aux`'s matrix. A name or gap costs outside NCBI's tables, which only an edited `.aux` holds, give NCBI's
  engine error for each query (exit status 3). `PD-LOSAT-NCBI-DEFECTS #2403`'s sentence that databases of other matrices
  stay refused no longer holds, nor that a Lambda that moves is in practice the scale 531's: BLOSUM45 19/1 and PAM250
  15/3, 17/2 and 21/1 move it at makeprofiledb's default scale 100, and LOSAT follows it there too. Still LOSAT
  refusals: volumes that differ in the matrix or the gap costs, the matrix IDENTITY, an `.aux` of another scoring than
  BLOSUM62 11/1 that is no regular file or whose name and costs are not in its first 4,096 bytes (NCBI searches it; only
  an edited one), and an unknown name for which a matrix file is found (`BLASTMAT` and NCBI's other places; NCBI's
  search fails too). Known difference, an edited `.aux` only: with gap costs outside the matrix's table and a batch
  whose queries have no valid residue (X only), NCBI exits with 0 and a report without a search, and it crashes when the
  batch also has a valid query; LOSAT writes the engine error and exits with 3 (Owner 2026-12-29, Q-HANDMADE=A: an error
  is enough for hand-made input). Fixtures `db.rps.mat.*`, `db.rpstbn.mat.*`, `db.dl.mat.*`, unit tests in
  `rps_search/scoring_tests.rs` (Owner-delegated under the standing instruction of 2026-09-29, restated 2026-10-07, P2
  and P3; rejected: a second statistics path beside the run's own scoring, and a port of NCBI's matrix file reader; line
  RL4 item rps-other-matrix-databases; `PD-LOSAT-NCBI-DEFECTS #NNNN`)
