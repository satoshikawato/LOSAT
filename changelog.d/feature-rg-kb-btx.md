- `losat blast_formatter` now reads TBLASTX archives with an HSP one of whose rows holds no
  letters (only a gap) as NCBI BLAST+ 2.17.0 does: the XML and JSON formats (`-outfmt 5`, `15`
  and `16`) print NCBI's error for that query and go on with the next one; `-outfmt 13` and `14`
  stop at that query with NCBI's error and exit status 255; the tabular formats (`-outfmt 6`, `7`
  and `10`) print the rows where the fields asked for do not read that row, and otherwise stop at
  that HSP with NCBI's error and exit status 255. A row of such an HSP whose subject no Bioseq of
  the archive holds prints as NCBI's does (exit status 0), ending that row before reading the
  gap-only row or sequence letters, when a field for the subject's ID, GI, accession, title or
  taxonomy, or `sstrand`, is asked for (regardless of other fields, `sseq` and count fields
  included), except in two cases. LOSAT still refuses `sacc` or `saccver` (`saccver` is in the
  default fields), and `staxid` in the first row of a query's report (where NCBI BLAST+ prints an
  unset number that varies from run to run), with exit status 1 after NCBI's output up to that
  field. Otherwise, `slen` does not skip the gap-only row (when no other field stops the report or
  ends the row first, it prints NCBI's value 4294967295, exit status 0); a field that reads
  sequence letters (`sseq`, `qseq`, `btop`, `positive`, `ppos`, `pident`, `nident` or `mismatch`)
  still stops at that subject's first row with NCBI's error and exit status 255. Before, LOSAT
  refused these archives for the gap-only row.
- `losat blast_formatter`'s tabular formats (`-outfmt 6`, `7` and `10`) of a TBLASTX archive
  without a database now read an HSP whose subject no Bioseq of the archive holds as NCBI BLAST+
  2.17.0 does where no field asked for reads that subject: untranslated, so that `length` counts
  its nucleotide letters and a segment whose length is not a multiple of 3 no longer stops the
  report. Before, LOSAT translated that alignment, and such a segment ended the report with an
  error and exit status 255.
