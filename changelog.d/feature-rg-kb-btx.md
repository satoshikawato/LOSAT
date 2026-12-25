- `losat blast_formatter` now reads TBLASTX archives with a gap-only HSP row (one row holding no
  letters) as NCBI BLAST+ 2.17.0 does: XML and JSON (`-outfmt 5`, `15` and `16`) print NCBI's
  error for that query and go on with the next one; `-outfmt 13` and `14` stop at that query with
  NCBI's error; tabular formats (`-outfmt 6`, `7` and `10`) print rows whose fields do not read
  the gap-only row and otherwise stop at that HSP with NCBI's error, except that with `qcovs` and
  a gap-only query row the report stops before that query's first row (in `-outfmt 7`, after its
  header lines), whatever the other fields and whether or not the archive or database holds the
  subject. In `losat blast_formatter` (any archive program), a tabular row whose subject is a
  local or SRA Seq-id (`gnl|SRA|...`) held by neither the archive nor the database prints as in
  NCBI BLAST+ 2.17.0 when a field for the subject's ID, GI, accession, title or taxonomy, or
  `sstrand`, is asked for (also with `sseq` or count fields), except for the refusals below or
  where `qcovs` stops the query first. LOSAT still refuses, after the output that NCBI BLAST+
  writes before it: `sacc` or `saccver` (`saccver` is in the default fields); `staxid` in the
  first row of a query's report (where NCBI BLAST+ prints an unset number that can differ between
  runs); and, with none of those subject fields and no field that reads sequence letters, `sframe`
  or `frames` on a minus-strand subject row of a translated alignment not ended early by a query
  field when another alignment field is asked for (`nident` counts only where the HSP has
  identities). With none of those subject fields: `slen` does not end the row early, printing
  NCBI's value 4294967295 unless another field stops the report or ends the row first (0 on a
  gap-only query row ended early by a query field); and fields that read sequence letters (`sseq`,
  `qseq`, `btop`, `positive`, `ppos`, and outside `blastn` `pident`, `mismatch`, and `nident`,
  which as the only alignment field reads letters only where the HSP has identities) stop the
  report with NCBI's error at the first row of that subject that reads them, after earlier rows.
  Three kinds of tabular row without those subject fields (for such a subject, or in the search
  programs below for a rare database subject whose sequence cannot be loaded) now print as in NCBI
  BLAST+ 2.17.0, stopping only if a later row reads sequence letters or hits a refusal: `nident`
  as the only alignment field on an HSP without identities outside `blastn` (prints 0); a row
  ended early by a query field when sequence-letter fields, or in `blast_formatter` the refused
  minus-strand `sframe`/`frames` fields, are asked for — in `blast_formatter` for a query absent
  from the archive and database or an unreadable query range such as a gap-only query row
  (printing the query ID, scores and empty alignment or sequence values), and in `blastx` for a
  length-0 HSP that is the subject's only HSP; and minus-strand `sframe` or `frames` on a
  translated row with `nident` as the only other alignment field on an HSP without identities
  (prints with subject frame 0, including in a `blastn` archive). Before, `blast_formatter`
  refused gap-only TBLASTX archives and all three kinds of row (exit status 1); in the search
  programs (`blastp`, `psiblast`, `deltablast`, `blastx`, `tblastn`, `tblastx`), for those rare
  inputs, LOSAT wrote earlier rows and stopped with NCBI's error (exit status 255) on the first
  two (the second in `blastx` only) and refused the third in `tblastn` and `tblastx` (exit status
  1, after earlier output). Exit statuses: 0 when rows print; 255 when NCBI's error stops the
  report (`-outfmt 13` and `14`, a gap-only row, `qcovs`, or sequence letters); 1 for LOSAT's
  refusals (`sacc` or `saccver`, first-row `staxid`, or the refused minus-strand `sframe`/`frames`
  case).
- `losat blast_formatter`'s tabular formats (`-outfmt 6`, `7` and `10`) of a TBLASTX archive
  without a database now read an HSP whose subject is a local or SRA Seq-id (`gnl|SRA|...`) that
  the archive does not hold as NCBI BLAST+ 2.17.0 does with none of the subject fields above:
  untranslated, so that `length` counts its nucleotide letters and a segment whose length is not
  a multiple of 3 no longer stops the report. Before, LOSAT translated that alignment, and such a
  segment ended the report with an error and exit status 255.
