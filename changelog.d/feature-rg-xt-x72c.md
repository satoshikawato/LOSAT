- Database search reports (`blastp`, `blastn`, `tblastx`, `rpsblast`, `psiblast`, `deltablast`):
  where NCBI BLAST+ shows a query in place of a database sequence with that query's id (its own
  `-parse_deflines` id without `-query_loc`, its generated `lcl|Query_N` or PSSM query id, or another
  form of it that NCBI BLAST+ surely takes for it), BLAST XML (`-outfmt 5`), XML2 and JSON (`-outfmt 13` to
  `16`, with the side files of 13 and 14) now write the found query's ids, title, length and
  letters in that sequence's Hit as NCBI BLAST+ does, where they refused before (for `rpsblast`,
  `psiblast -in_pssm`, later `psiblast` rounds, and rounds that build a PSSM, for generated ids
  alone; `PD-LOSAT-NCBI-DEFECTS` #1935). With `-outfmt 5`, where NCBI BLAST+ shows the queries of
  the earlier batches too, a later batch's hit on an earlier batch's query is written as NCBI writes it (a sequence with the
  id of a later batch's query stays refused there), and `psiblast` and `deltablast` `-outfmt 13` to
  `16` of a FASTA query that the database holds now write that database sequence for the query
  (a sequence that the lookup of the id gives first but that does not hold it, such as `lcl|AB000001` for
  `gb|AB000001|`, is not taken: the query is then written as one that no database holds, as NCBI
  BLAST+ does, also where the lookup of a dropped query `pdb|1ABC|` (blank chain) first gives `pdb|1ABC|AB`, which NCBI's scope
  does not find the query in, so that the query is named by its id; the loader takes the first sequence that the lookup gives for the id, also where the database holds the id
  in several sequences, unless the query's batch loads another sequence that holds the id (refused after the search, below), and that sequence holds the id where one of its ids is the id and the definition line that
  NCBI BLAST+ builds its Bioseq from holds it too),
  where NCBI BLAST+ writes the query's report after it has moved on to the next query (in `psiblast`
  every query, in `deltablast` the one report that ends a batch, which joins the batch's trailing run of queries whose Seq-ids match). In those reports, where a query's id (the one that
  `-parse_deflines` reads, or `lcl|Query_N`) differs from a database sequence's id in letter case
  alone, a run of one query batch is written as NCBI BLAST+ writes it (that sequence's Hit with its
  id and length only, without its accession and title) unless the query's batch loads another sequence that holds the id or an id that the search takes as the same, such as one that differs from it in letter case alone or the same accession under GenBank, EMBL or DDBJ, and a run of several batches is refused where another
  sequence of the database holds the id, or an id that the search takes as the same, such as one that differs from it in letter case alone or the same accession under GenBank, EMBL or DDBJ, and the loader does not give
  that sequence for the id, as
  NCBI BLAST+ can then show the database sequence in the query's place. In a run of one batch, a query whose id (or an id that the search takes as the same, such as one that differs from it in letter case alone or the same accession under GenBank, EMBL or DDBJ) a `-db` sequence holds that the batch's reports load, and that the lookup does not
  give first (or where the lookup gives none), is refused after the search: NCBI BLAST+'s data loader gives a sequence that it
  has loaded for each id that it holds before it uses its lookup (`deltablast`, which makes its main report once for each
  query, counts the sequences that the reports of the batch's other queries load too). With `deltablast -show_domain_hits`,
  where NCBI BLAST+'s scope asks the domain database's loader first and the loads of the run's domain reports are not
  recorded, a run of one batch is refused before the search for a query whose id (or an id that the search takes as the same, such as one that differs from it in letter case alone or the same accession under GenBank, EMBL or DDBJ) is held by a sequence of the domain database that its loader does not serve, or by a sequence of `-db` that
  `-db`'s loader does not serve. A query whose Bioseq NCBI BLAST+'s scope gets for the id only by a name alone on its line
  (such as `gb||AB12` for `pir|AB12|`), which it gets or not by the other Seq-ids that the run holds, is refused with the
  words of line RG-KB's item 12i-c. A reported database sequence
  with the id of a query of the next batch, which NCBI BLAST+ searches just before it writes the report (`psiblast`
  writes a query's report after it searches the next query), is refused, with or without
  `-parse_deflines`, as NCBI BLAST+ shows that query for it; `deltablast -show_domain_hits` writes
  a main-database sequence whose id the domain database holds as that domain sequence there too, as
  NCBI BLAST+ does, and refuses it where that id is also the id of a query of its batch (the one
  that `-parse_deflines` reads, or `lcl|Query_N`) and the domain database's loader may serve a sequence for it
  (the first sequence that its lookup gives where it holds the id, another that holds the id or an id that the search takes as the same, such as one that differs from it in letter case alone or the same accession under GenBank, EMBL or DDBJ, or a lookup that LOSAT cannot read).
  These reports are still refused for a query whose loader read meets a header that holds a UTF8String before the run has
  posted NCBI BLAST+'s warning `(803.10)` (the read of the first sequence that the lookup gives, or the version check of a
  version 4 database's lookup; also for the domain database's loader), where LOSAT does not post the warning at NCBI BLAST+'s
  place, and for a query whose database's lookup fails or whose lookup files do not open.
  `deltablast -show_domain_hits` with `-outfmt 13` to `16` now writes a domain database sequence
  that has the query's id (or its form without the version) in the report that ends a query batch
  (that of the batch's trailing run of queries whose Seq-ids match; with `-num_iterations 0` and several queries read together
  (the only batches of several queries that have rounds), the batch's first query's later rounds join that report where its
  Seq-id matches the run's first query's, or make a report of their own, which ends the batch, where its round 1 has
  alignments), as NCBI BLAST+ does, where it was refused.
  `rpsblast` with `-outfmt 5` and `13` to `16`, and `deltablast -show_domain_hits` with `-outfmt 5` and with `-outfmt 13` to `16`
  in a domain report that NCBI BLAST+ makes before it drops the query, now write a profile that NCBI BLAST+'s scope finds as the
  query by its own id (read with `-parse_deflines`) with the query's ids and title, as NCBI BLAST+ does, where both refused.
- A query that repeats an earlier query's Seq-id in a run (`-parse_deflines`) now keeps its own record's best Seq-id, as NCBI BLAST+
  does, where LOSAT used the earlier query's: in the Seq-aligns of `-outfmt 8`, `9` and `11`, the archive's masks and Seq-loc
  list, a PSSM's id, the catch of BLAST XML, XML2 and JSON, the lookup of a dropped query's id in `psiblast`'s and `deltablast`'s
  XML2 and JSON reports, and the SAM (`-outfmt 17`) of `blastn`. In `deltablast`, a batch that ends with several queries whose
  Seq-ids match is written as NCBI BLAST+ writes it: one report for the run, which shows the first query of the batch that
  matches the run's first; with `-num_iterations 0` and several queries read together, a next batch whose first query matches
  the first query of the batch before, or of that batch's trailing run, is still refused.
