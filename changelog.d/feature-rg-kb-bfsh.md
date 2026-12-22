- `losat blast_formatter` now reads BLASTX and TBLASTN archives with a gapped translated row of
  strand unknown whose segments run from its high end (the order of a minus-strand HSP) as NCBI
  BLAST+ 2.17.0 does: `-outfmt 0` (and `-html`) shows the alignment, and `-outfmt 1` to `4`
  stop with NCBI's error and exit status 255. Before, LOSAT refused these archives. The XML and
  JSON formats (`-outfmt 5` and `13` to `16`) no longer mask such a query row, which NCBI shows
  unmasked.
