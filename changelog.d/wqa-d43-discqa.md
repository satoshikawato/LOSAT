- `blast_formatter` writes the query-anchored formats (`-outfmt` 1 to 4, also with `-html`) of an
  archive with a discontinuous Seq-align (Disc-seg) that only the alignment display reads, as NCBI
  BLAST+ does: each part of it in its own subject's row at the Disc-seg's place, also where
  `-num_alignments` ends just before the Disc-seg (where Seq-aligns of the Disc-seg's hit follow
  it there, the archive stays refused). It refused these archives before.
