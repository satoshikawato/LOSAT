- `losat blast_formatter` reads four more kinds of edited archive as NCBI BLAST+ 2.17.0 does. With
  `-outfmt 6`, `7` and `10`, `qcovs` and `qcovus` of alignments whose covered lengths add up past a
  32-bit integer to just below zero print `0`, where LOSAT printed `N/A`. With `BL2SEQ_LEGACY` set, a
  row whose query cannot be read prints with a length of 0 for `qlen` and `slen`, and the rows after
  it follow (exit status 0), where LOSAT stopped with `Invalid sequence length` (exit status 255).
  With `-outfmt 11`, a `-subject` sequence that has the ID of a query is written as that query's
  sequence, where LOSAT wrote the archive's own. An archive in which several different `-subject`
  sequences have one ID is formatted with the first of them for that ID, in every output format;
  LOSAT refused it, or with `-outfmt 11` wrote each sequence as the archive had it.
- `losat blast_formatter`: `qcovs`, `qcovus` and `qcovhsp` above 2147483647 percent, which only an
  edited archive has, are printed as they are. NCBI BLAST+ has no defined result there.
