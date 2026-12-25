- Under `-parse_deflines`, when two or more queries read together (in one query batch, or in
  one run with `-subject` or `-outfmt 5`) hold the Seq-id of a `-subject` record or `-db`
  sequence (the same ID, its description-line ID such as `lcl|abc` of `gi|779|lcl|abc`, or IDs
  that NCBI BLAST+ matches to it weakly such as `gb|X.1|` and `gb|X.2|` for `gb|X|`), `blastp`,
  `psiblast`, `deltablast`, `blastn` and `tblastx` (not in `-outfmt 0`–`4`) now write what NCBI
  BLAST+ 2.17.0 writes instead of refusing the run, in every format where one such query was
  already written (including `-subject` `-outfmt 11` archives). The sequence is shown as the
  query NCBI BLAST+ takes: the first query that holds the ID itself, or else the first of the
  best weak match (the higher version of an accession, in either order). Runs still refused:
  where the queries' IDs do not tell NCBI's choice (such as two IDs of one accession version
  with different names, `gb|X.1|NAMEA` and `gb|X.1|NAMEB`, for `gb|X|`); where `-query_loc`
  skips records of the batch (with `-db` not for fields that read nothing of the sequence with
  `PRE_FETCH_SEQS_LIMIT` `0` or below or in `deltablast` domain sections with `-num_iterations`
  other than `1`, which are written; with `-subject` only where an alignment of the found
  record is reported: the `-outfmt 11` archive otherwise writes the query NCBI BLAST+ takes,
  also a skipped one); with `-subject`, where the query that the IDs choose is not in the first
  query batch (NCBI BLAST+ may keep an earlier batch's answer); and with `-db` and `-outfmt 5`
  in `blastp`, `psiblast`, `deltablast`, `blastn` and `tblastx` in a query batch after the
  first where the ID is an accession, a number or a patent (such as `ref|NP_000001.1|` or
  `lcl|123`) or the queries match it weakly (there NCBI BLAST+ may keep an earlier batch's
  answer for the ID).
- LOSAT now refuses with its own message instead of writing output that differs from NCBI
  BLAST+ 2.17.0's under `-db` and `-parse_deflines` when, for a database sequence (such as
  `gb|X|`), one query batch holds the sequence's own record (the same ID, title and letters)
  and another batch holds a query whose ID the sequence's ID matches weakly (such as
  `gb|X.1|`), with batches separated by `BATCH_SIZE`, a first query long enough to fill a
  batch, `psiblast`, or `deltablast` with `-num_iterations` above `1` (both search one query
  at a time). With `-outfmt 5` in `blastp`, `psiblast`, `deltablast`, `blastn` and `tblastx`
  (also on the command line alone), when the weak query comes first and the record is in a
  later batch, NCBI BLAST+ 2.17.0 shows `gb|X.1|` for the sequence in the earlier query's
  report and then shows and searches the later query as `gb|X.1|` (its title and letters),
  where LOSAT wrote the sequence itself in the earlier report and then wrote the later query
  as itself (`blastp` and `tblastx`, and `psiblast` and `deltablast` with `-num_iterations`
  `1`, exit status 0), refused the run at the later query (`psiblast` and `deltablast` with
  `-num_iterations` other than `1`, exit status 1), or refused the run when it read the later
  batch (`blastn`, on an accession with and without a version, exit status 1); LOSAT now
  refuses the run at the earlier report, before writing that report (exit status 1), as it
  refuses a later batch's query of the ID that is not the sequence's own record. With the
  record first and the weak query in the reporting batch, in a LOSAT Web, library or `pylosat`
  call of `-outfmt 5` with another format such as `6` in `blastp` and `tblastx`, NCBI BLAST+
  shows the record (the sequence's own bytes) in `-outfmt 5` and `gb|X.1|` in the other
  format, where LOSAT wrote the sequence itself in both; LOSAT Web now writes `-outfmt 5` and
  leaves the other format refused with its message, and a library or `pylosat` call fails with
  that message (each format alone still writes what NCBI BLAST+ writes).
- In `deltablast` with `-num_iterations` `1` under `-db`, `-parse_deflines` and `-outfmt 5`,
  across two or more query batches (separated by `BATCH_SIZE` or a first query long enough to
  fill a batch), when an earlier batch's query finds a database sequence (such as `lcl|abc`)
  whose ID a query of a later batch has, where that later query is not the sequence's own
  record (another title or other letters), LOSAT now refuses the run with its own message
  before writing the earlier query's report (exit status 1) instead of writing the later query
  for the sequence (exit status 0). NCBI BLAST+ 2.17.0 shows the sequence itself in the earlier
  report (exit status 0); `blastp`, `psiblast`, `blastn` and `tblastx`, and `deltablast` with
  other `-num_iterations` values, already refuse this case, and other formats are unchanged.
