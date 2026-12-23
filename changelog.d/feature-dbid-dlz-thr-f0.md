- `blastp`, `psiblast`, `deltablast` and `blastn` with `-db` and `-parse_deflines`: where a reported database
  sequence has an id whose database lookup fails on the id itself (such as `gnl|PIG|x001`) and a query of the same
  query batch has that id, NCBI BLAST+ 2.17.0 shows that query for the sequence in the pairwise reports (such as
  `-outfmt 0`) and goes on, where LOSAT stopped with `Error: Invalid choice selection` (exit status 255). LOSAT now
  writes these reports as NCBI BLAST+ does. Such a sequence also no longer makes LOSAT read the other database
  sequences of the batch one at a time, as after a failed prefetch: NCBI BLAST+ does not look its id up.
