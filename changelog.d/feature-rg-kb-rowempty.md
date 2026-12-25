- `blast_formatter -sorthits 3` on a `tblastx` archive with an alignment that has a gap in one
  sequence: where the report has its description table, LOSAT now writes the same report start as
  NCBI BLAST+ 2.17.0 and stops with its `Row is empty` error and exit status 255, as it already did
  without `-sorthits`; previously, LOSAT refused the archive with exit status 1. With
  `-num_descriptions 0`, LOSAT still refuses the archive when its alignments are shown.
