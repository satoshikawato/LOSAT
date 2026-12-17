- `blast_formatter -archive` of an archive whose query Bioseq-set, or a set inside it, carries a title, a BioSource or
  an Org-ref (a hand-made archive; no BLAST+ program writes one) now writes NCBI BLAST+ 2.17.0's report at every
  `-outfmt` where LOSAT refused the archive: NCBI adds each query Bioseq to its scope on its own, so every report reads
  only the query's own title and organism and never a set's. Where the sets hold more queries than top-level entries,
  LOSAT writes the report of the same archive with every query at the top level, as for such archives without them
  (`PD-LOSAT-NCBI-DEFECTS` approved exception 41).
