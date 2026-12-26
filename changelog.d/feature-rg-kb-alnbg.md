- `losat blast_formatter`: pairwise and query-anchored reports (`-outfmt 0` to `4`) of an
  archive whose alignment holds a segment without letters in either row (an archive made by hand:
  no search writes such a segment into an archive that blast_formatter formats) are now written as
  NCBI BLAST+ 2.17.0 writes them, for `blastn`, `blastp`, `blastx` and `tblastn` archives:
  `-outfmt 1` to `4` leave the segment out, and `-outfmt 0` shows its columns in each row as `-`
  between the row's letters and as blanks before its first letter or after its last, and counts
  them in the score lines as NCBI does. In the middle of a `blastx` or `tblastn` alignment such a
  segment has no columns and changes no report; at its ends the report stops with NCBI's error, as
  before. Previously, LOSAT refused the other archives.
- `losat blast_formatter`: in `-outfmt 0`, the lower-case masking of a row that starts with a gap
  (an archive of a `-use_sw_tback` search) now falls on the masked residues, as NCBI BLAST+ 2.17.0
  shows it; before, it fell as many columns to the left as the row has blanks at its start.
