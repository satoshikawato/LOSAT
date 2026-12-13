- `blastx` and `losat blast_formatter`: query-anchored reports (`-outfmt 1` to `4`) of a
  `-use_sw_tback` search now show the same masked query letters in lower case as NCBI BLAST+ 2.17.0
  for a minus-strand alignment whose query row starts with a gap; previously, LOSAT could lowercase
  letters masked in a different reading frame from the one NCBI BLAST+ uses. Such an alignment
  appears only when the description table omits its subject, for example with `-num_descriptions 0`;
  otherwise, NCBI BLAST+ and LOSAT stop with an error at that table.
