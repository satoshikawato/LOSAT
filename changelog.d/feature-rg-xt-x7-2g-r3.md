- Under `-subject` and `-parse_deflines`, when two or more queries hold the Seq-id of one
  `-subject` record, its description-line ID (such as `lcl|abc` of `gi|779|lcl|abc`), or IDs
  that NCBI BLAST+ matches to it weakly (such as `gb|X.1|` and `gb|X.2|` for `gb|X|`), LOSAT
  now writes what NCBI BLAST+ 2.17.0 writes instead of refusing the run (exit status 1), in
  every format where a record matched by one query was already written: in `blastp`,
  `psiblast`, `deltablast` and `blastn`, every such format (`-outfmt 11` included); in
  `tblastx`, the same except `-outfmt 0` to `4`; and in `blastx` and `tblastn`, `-outfmt 11`
  and the formats that the match does not change (`8`, `9`, `12`, `18`, and for a match by the
  description-line ID all formats except `0` to `4`), except where NCBI BLAST+ takes the query
  and the record for one sequence. The record is shown as the query NCBI BLAST+ takes: the
  first query that holds the ID itself, or else the first of the best weak match (the higher
  version of an accession, in either order). Runs still refused (exit status 1): where the
  queries' IDs do not tell NCBI's choice (such as two IDs of one accession version with
  different names, `gb|X.1|NAMEA` and `gb|X.1|NAMEB`, for `gb|X|`); where the query that the
  IDs choose is not in the first query batch (NCBI BLAST+ may keep an earlier batch's answer);
  and with `-query_loc` where an alignment of the record is reported (as with one query).
- In a LOSAT library, `pylosat` or LOSAT Web call of several formats (the command line writes
  one) for `blastp` or `tblastx` under `-db` and `-parse_deflines`, writing `-outfmt 5` with
  another format such as `6` across two or more query batches, when an earlier batch holds a
  query with a database sequence's own ID and the reporting batch holds a query that the
  sequence's ID matches weakly (such as `gb|X|` in the first batch and `gb|X.1|` in the second
  for the sequence `gb|X|`), NCBI BLAST+ 2.17.0 shows the earlier query in `-outfmt 5` and the
  reporting batch's query in the other format. Previously, where the earlier query was the
  sequence's own record (the same ID, title and letters), LOSAT wrote the sequence itself in
  both formats, so the other format's output differed from NCBI BLAST+'s; where the earlier
  query was not the sequence's own record (such as `gb|X|` with another title), LOSAT refused
  the other format (a library or `pylosat` call failed with exit status 1, and LOSAT Web left
  the other format out). Now, where the other format shows the reporting batch's query apart
  from the sequence, each format follows its command line alone: both formats are written as
  NCBI BLAST+ 2.17.0 writes them where the other format alone writes it (such as `-outfmt 6`),
  and the other format is refused where that format alone refuses it (such as `tblastx`
  `-outfmt 0`).
