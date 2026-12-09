- `blastx` and `losat blast_formatter`: the query-anchored reports (`-outfmt 1` to `4`) of a
  `-use_sw_tback` search now show the query's masked letters in lower case where NCBI BLAST+ 2.17.0
  does, also for a minus-strand alignment whose query row starts with a gap (shown below the
  descriptions only, for example with `-num_descriptions 0`). NCBI BLAST+ lists such an alignment
  under another reading frame than its own; LOSAT lowered that frame's masks there and now lowers
  the ones NCBI BLAST+ lowers.
