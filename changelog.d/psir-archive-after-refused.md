- LOSAT Web: where blastp or psiblast refused a report of a run (the pairwise report, `-outfmt 5` or `18`) and wrote its
  BLAST archive after it, the archive could hold warnings that belong to the refused report: NCBI BLAST+'s warning of a
  UTF8String title (803.10) a query early or twice, or a query's result warning. It now has the bytes of `-outfmt 11`
  alone.
