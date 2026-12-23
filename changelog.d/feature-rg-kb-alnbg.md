- `losat blast_formatter`: pairwise and query-anchored reports (`-outfmt 0` to `4`) of an
  archive whose alignment holds a segment without letters in either row (a hand-made archive; the
  searches whose archives blast_formatter formats write none) are now written as NCBI BLAST+
  2.17.0 writes them, for `blastn`, `blastp`, `blastx` and `tblastn` archives: `-outfmt 1` to `4`
  leave the segment out, and `-outfmt 0` shows its columns as `-` in both rows inside the
  alignment and as blanks at its ends, and counts them in the score lines as NCBI does. In the
  middle of a `blastx` or `tblastn` alignment such a segment has no columns and changes no report;
  at its ends the report stops with NCBI's error, as before. Previously, LOSAT refused these
  archives.
- `losat blast_formatter`: in `-outfmt 0`, the lower-case masking of a row that starts with a gap
  (an archive of a `-use_sw_tback` search) or with such a segment now falls on the masked
  residues, as NCBI BLAST+ 2.17.0 shows it; before, it fell as many columns to the left as the
  row has blanks at its start.
