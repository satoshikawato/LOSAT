- With `-parse_deflines` and `-query_loc`, a reported sequence that NCBI BLAST+ takes for a query
  (its ID is the query's, matches it without a version, or is a `pir` or `prf` accession that is
  the query's name) is now written as NCBI BLAST+ writes it: with that query's title, whole length
  and letters, whether the range cuts the query or skips it (the query ends before the range
  starts). This holds with `-db` and with `-subject`, in every program and format that writes such
  a query without `-query_loc`, and in every round of `psiblast` and `deltablast`. Before, LOSAT
  refused these runs (exit status 1). It still refuses them where the run also has IDs that NCBI
  BLAST+ shows another way: two queries of one accession and version under different ID types or
  names (`gb|X.1|` and `gb|X.1|NAME`), or GenBank, EMBL and DDBJ IDs of one accession series in two
  types (`gb|ABC00001.1|` and `emb|ABC00002.1|`). Two more refusals remain that apply under
  `-query_loc` alone:
  `tblastn` where the range skips the query (NCBI BLAST+ writes every format; with `-db`, LOSAT
  writes `-outfmt 0` to `4`, `8`, `9`, `11`, `12`, `18` and tables that show neither the
  sequence's letters nor `qseq`; with `-subject`, it writes `8`, `9`, `11`, `12`, `18` and those
  tables only where the IDs match by a name or across ID types, such as `pir|X|` beside `pir||X`
  or `ref|X|` beside `gb|X.1|`), and `-db -outfmt 5` in `blastp`, `blastn`, `tblastx`, `psiblast`,
  `deltablast` and `rpsblast` where a query batch before the skipped query's batch reports the
  sequence.
- With `-subject` and `-parse_deflines`, where a record matches a query by its display ID alone
  (`gb|X|` of `gi|91011|gb|X|`), `-outfmt 0` to `4` of `blastp`, `psiblast` (without
  `-phi_pattern`), `deltablast` and `blastn` now write NCBI BLAST+'s description-line title also
  when several queries match, when a matching query is skipped by `-query_loc`, and when the match
  is in a later query batch. NCBI BLAST+ picks the query with the ID itself, else the higher
  version (`gb|X.2|` before `gb|X.1|`), taking the first of two queries with the same ID; it keeps
  for the whole run what the record's first description line found (or the record's own title if
  no query read by then matched). Before, LOSAT refused these runs, or exited with status 0 while
  writing the searched query's title where a searched and a skipped query both matched, or the
  record's own title where a later query was the record itself. Tables, XML, JSON and `-outfmt 11`
  do not show such a match, and a match in a later query batch no longer stops them, but in a run
  with IDs that NCBI BLAST+ shows another way (first item). The manual
  lists what stays refused ([edge cases](docs/manual/src/refusals-edge-cases.md)).
- `blastn -parse_deflines -outfmt 17` (also with `SQ` and `SR`), with `-db` and with `-subject`:
  where a query matches the accession by which SAM names a sequence (`X` of `gi|91011|gb|X|`; a
  query `gb|X|`, or `gb|X.1|` where `X` has no version), LOSAT now writes that query's length
  (`@SQ LN:` and the hard clips of the CIGAR) and, with `SQ`, its letters, as NCBI BLAST+ does.
  With `-db` the queries of the reporting batch count; with `-subject` the first report of the
  record decides for the whole run. Before, LOSAT wrote the sequence's own length and letters with
  exit status 0, and with `-subject` it refused a match in a later query batch.
- With `-parse_deflines`, LOSAT now refuses (exit status 1) these runs, which previously could
  exit with status 0 (in most cases with different results from NCBI BLAST+): `blastn`, `tblastx`
  and `blastx` with `-subject` where two queries in a later batch have the own ID of a record that
  an earlier batch reported, and one of them no other ID that NCBI BLAST+ prefers, such as a GI (`-outfmt 8`, `9` and `12` are still written where no query of that
  later batch reports the record); `-outfmt 17` where a display ID matches the later one of
  two queries that share the same accession and version under different ID types or names
  (`gb|X.1|` and `ref|X.1|`, or `gb|X.1|` and `gb|X.1|NAME`), which NCBI BLAST+ treats as two
  sequences and LOSAT as one; `blastn -outfmt 17` where DUST filtering (on by default) makes NCBI
  BLAST+ pick another matching query, or where a later query is the record itself after an earlier
  batch both held another match and reported the record; and `blastn -subject -outfmt 11` where
  DUST masks two queries matching the same ID of a record (NCBI BLAST+ writes a warning,
  `1202.17`, into the archive). The manual gives the exact conditions
  ([edge cases](docs/manual/src/refusals-edge-cases.md)).
