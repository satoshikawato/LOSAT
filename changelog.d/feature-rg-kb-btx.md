- `losat blast_formatter` now reads TBLASTX archives with an HSP one of whose rows holds no
  letters (only a gap) as NCBI BLAST+ 2.17.0 does: the XML and JSON formats (`-outfmt 5`, `15`
  and `16`) print NCBI's error for that query and go on with the next one; `-outfmt 13` and `14`
  stop at that query with NCBI's error and exit status 255; the tabular formats (`-outfmt 6`, `7`
  and `10`) print the rows where the fields asked for do not read that row, and otherwise stop at
  that HSP with NCBI's error and exit status 255. A row of such an HSP whose subject no Bioseq of
  the archive holds prints, as NCBI's does, where a field asked for reads that subject. Before,
  LOSAT refused these archives.
- `losat blast_formatter`'s tabular formats (`-outfmt 6`, `7` and `10`) of a TBLASTX archive
  without a database now read an HSP whose subject no Bioseq of the archive holds as NCBI BLAST+
  2.17.0 does where no field asked for reads that subject: untranslated, so that `length` counts
  its nucleotide letters and a segment whose length is not a multiple of 3 no longer stops the
  report. Before, LOSAT translated that alignment, and such a segment ended the report with an
  error and exit status 255.
