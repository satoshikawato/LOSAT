- `blast_formatter` now writes the query-anchored reports (`-outfmt 1` to `4`) of a TBLASTX archive whose
  query is among its own subjects (a self hit, as `tblastx -query X -subject X -parse_deflines` writes it) as
  NCBI BLAST+ 2.17.0 does, where it refused some of them before (exit status 1, nothing written) when the
  query repeats a stretch of itself: the check before the report modelled their alignments as protein rows,
  where TBLASTX's report shows them in the query's reading frames.
