- With `-parse_deflines` and `-query_loc`, a reported sequence whose ID is a query's own ID, or
  matches it without a version or by a `pir` or `prf` name, is now written as NCBI BLAST+ writes
  it, showing that query's whole record (its title, whole length and letters), including when the
  range skips the query (a record shorter than the range's start). Before, LOSAT refused such
  reports (exit status 1). This applies to `blastp`, `psiblast`, `deltablast`, `blastn` and
  `tblastx` with `-db` or `-subject`, and `rpsblast` with `-db`, in every format that they write
  for such a query without `-query_loc` (with `-subject`, `tblastx` still refuses `-outfmt 0` to
  `4`), to `blastx`, `rpstblastn`, `tblastn` and `tblastx` with `-db` in `-outfmt 0` to `4` (a
  database sequence that has the ID of a query of its query batch, or an ID that NCBI BLAST+ takes
  for it, is now written with that query's title, whole length and letters, whether the range cuts
  the query or skips it, as without `-query_loc`; before, LOSAT refused it), and to `blastx` and
  `tblastn` with `-db` (besides `-outfmt 0` to `4`) or `-subject` in `-outfmt 8`, `9`, `11`, `12`
  and `18` and in tables whose fields read neither the record's letters nor `qseq` (with
  `-subject`, those formats alone, where NCBI BLAST+ does not map the pair as one sequence; the
  other formats that refuse such a find without `-query_loc` stay refused). The `-subject` archive
  (`-outfmt 11`) of a run that reports an alignment of such a record is now written by `blastp`,
  `psiblast`, `deltablast`, `blastn` and `tblastx`, and by `blastx` and `tblastn` where NCBI
  BLAST+ does not map the pair as one sequence (where `-outfmt 11` is written without
  `-query_loc`); before, LOSAT refused it. In `psiblast` and `deltablast` with `-num_iterations` 2
  or more, `-subject`, `-parse_deflines` and `-query_loc`, a record that has the ID of a query is
  now written in every round; before, LOSAT refused it. With `-subject` in `-outfmt 0` to `4` of
  `blastp`, `psiblast` (without `-phi_pattern`), `deltablast` and `blastn`, a record whose display
  ID alone (such as `lcl|abc` of `gi|779|lcl|abc`) is the ID of a query that `-query_loc` skips
  now has that query's title on its description line, as NCBI BLAST+ writes it; before, LOSAT
  refused it (against `-db`, LOSAT already wrote it, including in `tblastx`, `tblastn` and
  `blastx`; with `-subject`, those three still refuse a display-ID match in `-outfmt 0` to `4`).
  LOSAT still refuses two `-query_loc`-only cases: `tblastn` where the range skips the matched
  query and the record is of the other molecule type (with `-db`, every format except `0` to `4`,
  `8`, `9`, `11`, `12`, `18` and tables whose fields read neither the record's letters nor `qseq`,
  such as `-outfmt "6 qseqid sseqid slen"` — `-outfmt "6 qseqid qseq"` is refused too, though
  `qseq` holds the query's own letters; with `-subject`, `8`, `9`, `11`, `12`, `18` and those
  tables are written only for a match by a name, such as `pir|X|` beside `pir||X`, or across ID
  types, such as `ref|X|` beside `gb|X.1|`, while `-outfmt 0` to `4` are refused and every format
  is refused where the two IDs are the same or differ in the version alone with one ID type, such
  as `lcl|abc` twice or `gb|X|` beside `gb|X.1|`, where GenBank, EMBL and DDBJ count as one, as
  without `-query_loc`), and `-db -outfmt 5` in `blastp`, `blastn`, `tblastx`, `psiblast`,
  `deltablast` and `rpsblast` where the sequence is reported in a query batch before the batch of
  the skipped query. Refusals that apply without `-query_loc` are unchanged.
- With `-subject` and `-parse_deflines` in `-outfmt 0` to `4` of `blastp`, `psiblast` (without
  `-phi_pattern`), `deltablast` and `blastn`, where a subject record's display ID alone (such as
  `gb|X|` of `gi|91011|gb|X|`) matches one or more queries, LOSAT now writes the title that NCBI
  BLAST+ writes on the description line, whether `-query_loc` skips a query or not, whether one
  query matches or several, and in every query batch. NCBI BLAST+ keeps for the whole run what the
  first description line of the record found among the queries read by then: the query with the ID
  itself, else the higher version (`gb|X.2|` before `gb|X.1|`), or of two queries with one ID the
  first, and the record's own title where none of those matches (in `blastn`, DUST filtering comes
  first, below). Before, LOSAT refused two or more matching searched queries, a matching skipped
  query, and a match in a later query batch (exit status 1), and where both a searched and a
  skipped query matched it wrote the searched query's title with exit status 0 whichever NCBI
  BLAST+ writes. Still refused (exit status 1): a searched query of a later batch that has the
  display ID itself but is not the record itself where a description line of an earlier batch
  already shows the record (NCBI BLAST+ then searches the record it found first in that query's
  place); a weak match that NCBI BLAST+'s rule does not determine; and a match by one of two
  queries that have one accession and version under two ID types or names (`gb|X.1|` and
  `ref|X.1|`, or `gb|X.1|` and `gb|X.1|NAME`), whichever of the two matches (NCBI BLAST+ takes
  them for two sequences, LOSAT for one; with `-db`, refused only where NCBI BLAST+ shows the
  later one; where the first of the two is in the first query batch, before, LOSAT refused the run
  if a query of the second one's query batch or of a later one reported the record, and otherwise
  wrote it with exit status 0, in most cases with other results than NCBI BLAST+). A query file
  that holds the record itself is written: in a later batch the record keeps what the first
  description line showed. Outside `-outfmt 0` to `4` and SAM (`-outfmt 17`), a match by the
  display ID alone in a later query batch no longer stops the other formats (tables, XML, JSON and
  `-outfmt 11`), which do not show it, in every program, with one exception refused as before: a
  query file with two such queries of one accession and version under two ID types or names, of
  which one matches a record's display ID, where a record's display ID matches one query alone and
  that query is not in the first query batch (`blastn`, `tblastx` and `blastx` check that at each
  query batch among the queries read so far; `blastp`, `psiblast`, `deltablast` and `tblastn` once
  among all queries); matches by the record's own ID in a later batch and library `run_batches`
  calls after the first stay refused. In `blastn` with DUST filtering (`-dust`, on by default),
  `-parse_deflines` and `-subject` in `-outfmt 0` to `4` and `17`, where DUST masks a part of a
  query that has the accession of a record's display ID of the same ID type (GenBank, EMBL and
  DDBJ count as one) with a version (`gb|X.1|` for `gb|X|`), NCBI BLAST+ takes the first such
  query for the record whatever its version unless a report of an earlier query batch showed the
  record; LOSAT refuses the run (exit status 1) where that is not the query chosen by the rule
  above, except in `-outfmt 17` where both queries have the same length and, with `SQ` and without
  `SR`, the same letters (a run with `-dust no` follows the rule above). With `-lcase_masking`,
  `-filtering_db` or `-window_masker_db`, only queries that have masks count, and LOSAT also
  refuses where several of them match, where the one that matches is not the query chosen by the
  rule above (also where NCBI BLAST+ takes that query because DUST masks nothing), and, with `SR`,
  runs of the same length. With `-db -outfmt 17`, LOSAT refuses in the same way in query batches
  after the first, with `SR` also where the lengths are the same. In
  `blastn -parse_deflines -subject -outfmt 11` with DUST filtering, where DUST masks a part of two
  queries that both match one ID of a subject record (`gb|X.1|` and `gb|X.2|` for `gb|X|`),
  reported or not, NCBI BLAST+ writes a warning (`1202.17`) into the archive, so LOSAT refuses the
  run (exit status 1); before, it wrote the archive without that message with exit status 0.
- With `-subject` and `-parse_deflines`, `blastn`, `tblastx` and `blastx` now refuse (exit status
  1) a run in which two queries of a later query batch have a subject record's own ID and an
  earlier batch reported that record, except in `-outfmt 8`, `9` and `12` where no query of that
  later batch reports the record (which still write NCBI BLAST+'s results, and are refused
  otherwise, as before). Before, `-outfmt 11` was refused there too, while the other formats wrote
  results with exit status 0 that are not NCBI BLAST+'s where no query of that later batch
  reported the record, and were refused otherwise.
- In `blastn -parse_deflines -outfmt 17` (also with `SQ` and `SR`), with `-db` and with
  `-subject`, SAM names a sequence such as `gi|91011|gb|X|` by its accession `X`, and where a
  query of the run has that accession (`gb|X|`, or `gb|X.1|` for an `X` without a version), NCBI
  BLAST+ writes that query's length (the hard clips of the CIGAR and `@SQ LN:`) and, with `SQ`,
  its letters; LOSAT now writes the same. Before, it wrote the sequence's own length and letters
  with exit status 0 (the same bytes where the query is the sequence itself), and with `-subject`
  it refused a match in a later query batch; some of the runs with two queries of one accession
  and version that are now refused had NCBI BLAST+'s bytes before (without `SQ` and `SR`, where no
  row of the sequence has a hard clip at its end by the length of the sequence or of that query,
  and that query has no hit of its own). Refused (exit status 1): a match that NCBI BLAST+'s rule
  does not determine; a sequence with several accessions where SAM names it by another ID than the
  one of its description line and that ID matches a query; the DUST-masked cases above (including
  `-db` in query batches after the first, and with `SR` also where the lengths are the same); with
  `-subject`, a repeat of the record searched in a later query batch than a query matching its
  display ID where a query of that earlier batch reported the record (below); two queries with one
  accession and version under two ID types or names (`gb|X.1|` and `ref|X.1|`, or `gb|X.1|` and
  `gb|X.1|NAME`; with `-db`, refused only where NCBI BLAST+ shows the later one); and, with
  `-subject`, a searched query of a later batch that has the accession itself but is not the
  record itself, where an earlier batch already reported the record.
- With `-subject` and `-parse_deflines`, where a query in a later query batch is the subject
  record itself (the same definition line and letters) while a query of an earlier batch matches
  the record's display ID (`gb|X.1|` for a record `gi|91011|gb|X|`) and that earlier batch
  reported the record, every report of `-outfmt 0` to `4` in `blastp`, `psiblast` (without
  `-phi_pattern`), `deltablast` and `blastn` now shows the earlier query's title for the record,
  as NCBI BLAST+ does (before, LOSAT wrote the record's own title with exit status 0). Where the
  earlier query matches the ID by which the record is reported (a record `gb|X|` without `gi|`),
  the run is refused (exit status 1): NCBI BLAST+ searches the earlier query again in the later
  one's place. In `blastn -parse_deflines -subject -outfmt 17`, where that repeat of the record is
  searched in a later query batch than a query that matches the record's display ID and a query of
  that earlier batch (that one or another) reported the record, the run is refused (exit status 1;
  before, LOSAT wrote other lengths than NCBI BLAST+ with exit status 0).
