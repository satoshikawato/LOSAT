- `-use_sw_tback` searches (blastp, blastx, tblastn, psiblast, rpsblast, rpstblastn) are faster where the
  Smith-Waterman redo finds several alignments against one sequence: after each alignment, only the part of the
  search that it can change is computed again. Against the previous build on a 16-core workstation: BLASTX of a
  200 kb nucleotide query against a protein database 7 to 8 times faster (19.4 s to 2.5 s at 16 threads),
  RPSBLAST 3 to 5 times, TBLASTN 2.4 to 3.6 times, BLASTP of two 6,700-letter proteins with seven alignments
  2 times, and BLASTP against a protein database in 8 to 13 % less time. Peak memory rises by at most 2.4 MiB
  (10 %) at 8 threads and 6.6 MiB (7 %) at 16 threads. Reports do not change (`LOSAT_X_SWINC`, on by default).
