- Under `-subject` and `-parse_deflines`, when two or more queries hold the Seq-id of one
  `-subject` record, its description-line ID (such as `lcl|abc` of `gi|779|lcl|abc`), or IDs
  that NCBI BLAST+ matches to it weakly (such as `gb|X.1|` and `gb|X.2|` for `gb|X|`), LOSAT
  now writes what NCBI BLAST+ 2.17.0 writes instead of refusing the run (exit status 1), in
  every format where a record matched by one query was already written: for a match by the
  Seq-id itself or weakly, in `blastp`, `psiblast`, `deltablast` and `blastn`, every such
  format (`-outfmt 11` included); in `tblastx`, the same except `-outfmt 0` to `4`; and in
  `blastx` and `tblastn`, `-outfmt 11` and the formats that the match does not change (`8`,
  `9`, `12`, `18`, and tables such as `-outfmt "6 qseqid evalue"`), except where NCBI BLAST+
  takes the query and the record for one sequence; and where only the description-line ID
  matches, `-outfmt 0` to `4` of `blastp`, `psiblast`, `deltablast` and `blastn` (every format
  outside `-outfmt 0` to `4` was already written in all programs). The record is shown as the
  query NCBI BLAST+ takes: the first query that holds the ID itself, or else the first of the
  best weak match (the higher version of an accession, in either order). Such a record of two
  or more queries is still refused (exit status 1) where the queries' IDs do not tell NCBI's
  choice (such as `gb|X.1|NAME` and `gb|Y.1|NAME` for `gb||NAME`); where one of the run's
  queries has the accession and version of an earlier query with another name (such as
  `gb|X.1|NAMEA` and `gb|X.1|NAMEB` for `gb|X|`), without a name, or with another database type
  (`tpe|X.1|` beside `gb|X.1|`), even where the IDs would tell; where the query that the IDs
  choose is not in the first query batch, as NCBI BLAST+ may keep an earlier batch's answer
  (`psiblast` reads one query a batch); with `-query_loc`, where the record is matched by its
  Seq-id itself or weakly (not where only its description-line ID matches) and an alignment of
  the record is reported, as with one query; and in rarer cases, such as a record `emb|X.1|`
  with two queries `gb|X.1|`, that [the manual](docs/manual/src/refusals-edge-cases.md) lists.
  If what refuses the run comes in a later query batch, `blastn`, `tblastx` and `blastx` may
  already have written the reports of the batches before it.
- In `psiblast` and `deltablast` with `-subject`, `-parse_deflines`, `-subject_loc` and two or
  more rounds (`-num_iterations`), when a `-subject` record has the query's ID but another
  title or other letters, scores, E-values and hits from the second round on previously
  differed from NCBI BLAST+ 2.17.0 without a message because the profile for the next round
  read the wrong part of that sequence. They now match NCBI BLAST+ 2.17.0, as do `-out_pssm`
  and `-out_ascii_pssm` from such a search (also after one round with
  `-save_pssm_after_last_round`). Searches without `-subject_loc`, or with one round and no
  PSSM output file, were unaffected.
- In `blastn` and `tblastx` over two `-db` databases that share sequence IDs (where one holds a
  merged record with an ID of the other, as `nr` beside `swissprot`), across two or more query
  batches, `-outfmt 6`, `7`, `10` and `18` with their default fields could previously be
  refused (exit status 1, `cannot list whether database sequence ... is loaded before it`) when
  the sequences that a batch reports have more than 1,000 different IDs (such as 501 shared
  IDs, reported from both databases with `-max_target_seqs` above 1,000). They are now written
  whole, as NCBI BLAST+ 2.17.0 writes them. Tables with fields that show the two records
  differently (such as `stitle` or `sallseqid`) and `blastn` `-outfmt 0` can still be refused
  there.
- In every search program with `-parse_deflines` (against `-db` or `-subject`), when a query
  has the accession of an earlier query in the file without its GI number (such as `gb|X.1|`
  after `gi|7|gb|X.1|`), warnings about that query on standard error and in `-outfmt 5` and
  `13` to `16` previously named it by the earlier query's ID (`7`); they now name it by its own
  (`X`), as NCBI BLAST+ 2.17.0 does.
- In `tblastx` over two or more `-db` databases that share a sequence ID (one holding a merged
  record with an ID of another, as `nr` beside `swissprot`) across two or more query batches,
  tables of fields that both records give alike (such as `-outfmt "6 qseqid sseqid evalue"`),
  `-outfmt 18` where no taxonomy database is found, and `-outfmt 10` where the records holding
  the ID have the same letters could previously be refused (exit status 1), depending on the
  order of the databases, and are now written as NCBI BLAST+ 2.17.0 writes them, in many such
  searches also under `-taxids` or `-gilist` (`-outfmt 6` and `7` with their default fields
  were already written, except where a batch reports more than 1,000 different IDs, and a
  search under a list can still be refused as before). Tables with fields that show the
  difference (such as `stitle` or `sallseqid`), `-outfmt 15` and `16`, `-outfmt 10` where the
  letters differ, and `-outfmt 18` where a taxonomy database is found can still be refused in
  these `tblastx` searches. In the same kind of shared-ID search, also in one query batch,
  `blastn` `-outfmt 17` (also with `SQ`, not with `SR`), previously refused in every database
  order, is now written in the orders in which NCBI BLAST+'s first lookup of the ID gives the
  reported sequence itself and every record that holds the ID has the same length and gives the
  same reference name (and with `SQ`, the same letters).
- In `blastp`, `blastn` and `tblastx` with `-db`, `-outfmt 5`, `-query_loc` and
  `-parse_deflines` across two or more query batches, when a reported database sequence is an
  earlier batch's query (the same ID, title and letters) and that earlier query did not report
  the sequence itself, `Hit_def` previously kept a trailing period at the end of the title
  where NCBI BLAST+ 2.17.0 omits it; LOSAT now writes `Hit_def` without it, as NCBI BLAST+
  does. Where a query reports its own sequence (the usual self-search), `-query_loc` with
  `-outfmt 5` is still refused (exit status 1), as before.
- In `blastp`, `blastn`, `tblastx`, `psiblast` and `deltablast` with `-outfmt 5` and
  `-parse_deflines` in a `-db` search across two or more query batches over databases of which
  one has a merged record (several IDs) and another has a sequence with one of those IDs, when
  a query reports that sequence before the batch of the query that has its ID, and NCBI BLAST+
  2.17.0 finds the merged record for that ID (as where its database stands first in `-db`), it
  shows the merged record in the later batches that report the sequence too, the batch of the
  query that has the ID included. Previously, where that later query had the same ID, title and
  letters as the sequence, LOSAT showed the later query there without a message. LOSAT now
  refuses the search (exit status 1).
- In library, `pylosat` and LOSAT Web calls of `-outfmt 5` with another format, in a `-db`
  search of two or more batches, two mismatches without a message are fixed: in `blastp` and
  `tblastx` (`-parse_deflines`), if an earlier batch has the sequence's own record (same ID,
  title, letters) and the reporting batch a weak match (`gb|X.1|` for `gb|X|`), the other
  format (such as `6`, `0` or `15`) now shows that query as NCBI BLAST+ does, not the sequence;
  in `blastn` and `tblastx` over two databases sharing an ID (one a merged record, as `nr` and
  `swissprot`), `stitle` or `salltitles` tables no longer show the wrong title in later batches
  (`blastn` writes NCBI's; `tblastx` refuses, as for that table alone).
- In `blastp` without `-parse_deflines`, searching two or more `-db` databases across two or
  more query batches, where another sequence holds a reported sequence's ID on a definition
  line of its own and that ID is a generated query ID (such as `lcl|Query_2`), a tabular format
  whose subject ID is the same for both (such as `-outfmt "6 qseqid sacc evalue"`, not one with
  `sallseqid` or `sallacc`) could previously be refused (exit status 1) and is now written as
  NCBI BLAST+ 2.17.0 writes it.
