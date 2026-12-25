- `blastx`, `blastp`, `tblastn` and `tblastx` searches with `-word_size 4` that build many lookup tables (many
  query batches or database blocks) need less memory at their peak on 64-bit Linux: the memory of each lookup
  table build is reused by the next build or returned to the system, where it used to pile up from one build to
  the next. For example, BLASTX `-word_size 4` of the MAKER example's H. sapiens contig against its TE proteins
  takes 242 MiB at 16 threads instead of 295 MiB (18 % less; NCBI BLAST+ 2.17.0 takes 282 MiB), and 800 cDNAs
  against the yeast proteins take 181 MiB instead of 217 MiB (17 % less) in 9 % less time. The results do not
  change.
