- `blast_formatter` writes the query-anchored formats (`-outfmt` 1 to 4, also with `-html`) of an
  archive with a discontinuous Seq-align (Disc-seg), as NCBI BLAST+ does: each part of it in its
  own subject's row at the Disc-seg's place, and `-num_alignments` ends the alignments where NCBI
  BLAST+ ends them, also inside a hit. This holds for a Disc-seg that only the alignment display
  reads and for one whose scores the description table reads. It refused these archives before.
  In the same formats, an archive that shows one subject sequence in two hits is now written where
  the second hit is past the alignments that NCBI BLAST+ shows, also under `-sorthits` (in the
  sorted order). Still refused: one subject sequence in two shown hits, under `-sorthits` two hits
  whose subject ids match where the sort puts them next to each other (NCBI BLAST+ joins them), and
  a Disc-seg part without segments.
