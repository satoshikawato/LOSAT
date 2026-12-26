- With `-parse_deflines` and `-query_loc`, a reported sequence whose ID is a query's own ID, or
  matches it without a version or by a `pir` or `prf` name, is now written as NCBI BLAST+ writes
  it, showing that query's whole record (its title, whole length and letters), including when the
  range skips the query (a record shorter than the range's start). Before, LOSAT refused such
  reports (exit status 1). This applies to `blastp`, `psiblast`, `deltablast`, `blastn` and
  `tblastx` with `-db` or `-subject`, and `rpsblast` with `-db`, in every format that they write
  for such a query without `-query_loc` (`tblastx` still refuses `-outfmt 0` to `4`), and to
  `blastx` and `tblastn` in `-outfmt 8`, `9`, `11`, `12` and `18` and in tables whose fields do not
  read the record's letters (with `-subject -outfmt 11`, where NCBI BLAST+ does not map the pair as
  one sequence; the other formats that refuse such a find without `-query_loc` stay refused). The
  `-subject` archive (`-outfmt 11`) of a run that reports an alignment of such a record is now
  written by `blastp`, `psiblast`, `deltablast`, `blastn` and `tblastx`, and by `blastx` and
  `tblastn` where NCBI BLAST+ does not map the pair as one sequence (where `-outfmt 11` is written
  without `-query_loc`); before, LOSAT refused it. With `-subject` in `-outfmt 0` to `4` of
  `blastp`, `psiblast` (without `-phi_pattern`), `deltablast` and `blastn`, a record whose display
  ID alone (such as `lcl|abc` of `gi|779|lcl|abc`) is the ID of a query that `-query_loc` skips now
  has that query's title on its description line, as NCBI BLAST+ writes it; before, LOSAT refused
  it (against `-db`, LOSAT already wrote it, and `tblastx`, `tblastn` and `blastx` still refuse it
  in `-outfmt 0` to `4`). LOSAT still refuses two `-query_loc`-only cases: `tblastn` where the
  range skips the matched query and the record is of the other molecule type (every format except
  `8`, `9`, `11`, `12`, `18` and tables whose fields do not read the record's letters, such as
  `-outfmt "6 qseqid sseqid slen"`), and `-db -outfmt 5` in `blastp`, `blastn`, `tblastx`,
  `psiblast`, `deltablast` and `rpsblast` where the sequence is reported in a query batch before
  the batch of the skipped query. Refusals that apply without `-query_loc` are unchanged.
- With `-subject`, `-parse_deflines` and `-query_loc` in `-outfmt 0` to `4` of `blastp`,
  `psiblast` (without `-phi_pattern`), `deltablast` and `blastn`, where a subject record's display
  ID alone matches both a searched query and a query that `-query_loc` skips (such as `gb|X|`
  beside `gb|X.1|` and `gb|X.2|`), NCBI BLAST+ writes the title of the query it chooses (there
  `gb|X.2|`). LOSAT now writes the searched query's title where NCBI BLAST+ chooses it, and refuses
  the run (exit status 1) where NCBI BLAST+ chooses the skipped query. Before, LOSAT wrote the
  searched query's title with exit status 0 whichever query NCBI BLAST+ chooses. Matching two or
  more searched queries stays refused, as before.
