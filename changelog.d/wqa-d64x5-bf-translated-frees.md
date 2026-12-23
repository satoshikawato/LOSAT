- `blast_formatter`: a BLASTX archive of an `-ungapped -window_size 0` search shown with `-outfmt`
  1 to 4, where NCBI BLAST+ 2.17.0 crashes on an alignment of length 0, now ends before the first
  byte with the message of the `blastx` search itself (`... which LOSAT does not support`), where
  it wrote the report's first lines and then the internal name `Error: MergeFreesSegment` before.
- `blast_formatter`: a query-anchored report (`-outfmt` 1 to 4) that NCBI BLAST+ 2.17.0 ends at a
  query with its exception (exit 255), at that query's description table or where its alignments
  do not convert, now gives NCBI's report up to there and its exception when the letters of that
  query or of a later one cannot be read: NCBI's run ends before it reads them, where LOSAT refused
  the whole archive before (`... cannot read are not supported by LOSAT's BLAST_FORMATTER`, exit 1).
- `blast_formatter`: an archive whose alignments need letters that it does not hold (a sequence
  whose letters are cut short) now gives NCBI BLAST+'s report where NCBI's display stops before
  the lines of such an alignment: the pairwise report (`-outfmt 0`) writes NCBI's line `Sequence
  with id ... no longer exists in database...alignment skipped` in place of each such alignment,
  a query-anchored report (`-outfmt` 1 to 4) writes nothing of each such group of alignments but
  its heading where it has one (a translated query's line `For reading frame ... of query
  sequence:`, written when its alignments fall in more than one frame), and a query-anchored
  report that shows no alignment (`-num_alignments 0`) reads none of those letters, where LOSAT
  refused the whole archive before (`... cannot read are not supported by LOSAT's BLAST_FORMATTER`,
  exit 1). Where NCBI's display reads the letters that it writes (in `-outfmt` 1 and 2 it reads the
  letters of an inserted stretch only for the lines that show it), LOSAT still refuses the archive,
  in `-outfmt 0` also for the alignments that `-num_alignments` does not show (all of them with
  `-num_alignments 0`).
- `blast_formatter`: a hand-made BLASTX archive with an alignment of length 0 is read as NCBI
  BLAST+'s `blast_formatter` reads it where the archive names no database (its alignments as
  written, without the `-subject` search's mapping of them) or its description table takes the
  archive's own values (`seq_hspnum`: no range read of that row): LOSAT gives NCBI's report, or
  ends before the first byte with the `blastx` search's message where NCBI crashes in the merge,
  where it wrote the report's first lines and then an internal name (`Error: StdSegLengths`,
  `Error: RowRange(Empty)`) before.
- `blast_formatter`: in a BLASTX, BLASTP, PSIBLAST or TBLASTX archive, the line for an alignment
  that the report skips (`Sequence with id ... no longer exists in database...alignment skipped`)
  now names a database subject without parsed Seq-ids `BL_ORD_ID:<oid>`, as NCBI BLAST+ does, where
  LOSAT wrote `Subject_<n>`; and, under `-html`, a BLASTX archive against a database whose
  alignments do not all convert now treats two versions of one accession as NCBI BLAST+ does (its
  links of the second come at its alignment), where LOSAT ended the report before the first
  alignment.
