- LOSAT Web: where blastp or psiblast refused the pairwise report (`-outfmt 0` to `4`) of a run and wrote its BLAST
  archive, the archive could hold warnings that belong to the refused report: NCBI BLAST+'s warning of a UTF8String
  title (803.10) a query early or twice, or a query's result warning. It now has the bytes of `-outfmt 11` alone.
