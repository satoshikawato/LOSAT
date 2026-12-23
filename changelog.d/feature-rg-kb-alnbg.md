- `losat blast_formatter`: pairwise and query-anchored reports (`-outfmt 0` to `4`) of a `blastn`
  archive whose alignment holds a segment without letters in either row (a hand-made archive; no
  BLAST program writes one) are now written as NCBI BLAST+ 2.17.0 writes them: `-outfmt 1` to `4`
  leave the segment out, and `-outfmt 0` shows its columns as `-` in both rows inside the
  alignment and as blanks at its ends, joined by `|`, and counts them in the score lines as NCBI
  does. Previously, LOSAT refused these archives. Such alignments of protein or translated rows
  are still refused.
