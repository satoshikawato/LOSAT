- `blastp`, `blastn`, `blastx`, `tblastn` and `tblastx` with `-subject -parse_deflines`, a pairwise report (`-outfmt` 0
  to 4) with `-sorthits` 1 to 4 and a query batch whose prefetch is off (`PRE_FETCH_SEQS_LIMIT`): two subject records
  whose ids NCBI BLAST+ 2.17.0 finds one for the other (such as `pir|ABCD|` and `pir||ABCD`) now get NCBI's output where
  the report's sorted order reads each before any record its id finds; LOSAT refused them whichever came first. Where the
  sorted order reads the found record first, LOSAT still refuses the pair by name (exit status 1), as NCBI shows one
  record in the other's place there.
