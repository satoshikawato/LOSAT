- Writing the nucleotide sequences of a BLAST archive (`-outfmt 11`) and of a search strategy file
  (`-export_search_strategy`, with any `-outfmt`) is faster: in BLASTN, BLASTX, TBLASTN, TBLASTX and RPSTBLASTN,
  and in blast_formatter's `-outfmt 11` for query locations in a database. Searches against a long `-subject` gain
  the most (one thread, medians of 11 runs): with a 5,000,001-letter genome as `-subject` and `-outfmt 11`, BLASTN
  takes 0.052 s instead of 0.101 s (1.9 times as fast; the same with a strategy file and `-outfmt 6`), TBLASTN
  0.074 s instead of 0.125 s (1.7 times as fast) and TBLASTX 0.364 s instead of 0.417 s (13 % less time); BLASTN
  with a 2,000,003-letter subject full of N and other ambiguity codes takes 0.047 s instead of 0.070 s (33 % less),
  and 10,000 queries of 100 letters against 203 subjects 0.286 s instead of 0.309 s (7 % less). Small searches take
  the same time, and memory use does not change. The output bytes do not change (`LOSAT_X_ARCHPACK`, one of the
  switches above since 2026-12-05; `=0` turns it off).
