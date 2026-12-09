- `blastx` and `losat blast_formatter`: query-anchored reports (`-outfmt 1` to `4`) of a
  `-use_sw_tback` search now show the same masked query letters in lower case as NCBI BLAST+ 2.17.0
  for a minus-strand alignment whose query row starts with a gap (shown only below the descriptions,
  for example with `-num_descriptions 0`); where NCBI BLAST+ lists the alignment under another
  reading frame, LOSAT previously used masks from that frame instead of the alignment's own frame.
