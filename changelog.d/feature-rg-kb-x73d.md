- With `-db` and `-parse_deflines`, where a database sequence has the id of a query of the same
  batch (or an id that NCBI BLAST+ takes for it) and NCBI cannot read the found query for an
  alignment, the line `Sequence with id ... no longer exists in database...alignment skipped` now
  names the Seq-align id of the database sequence in every search program other than `blastn`,
  `blastp`, `blastx`, `rpsblast`, `rpstblastn`, `tblastn` and `tblastx`, and in `blast_formatter`,
  as NCBI does.
- With `-parse_deflines`, two `-subject` records that NCBI BLAST+ finds as the same query (such as
  `gi|123` and `ref|NP_000001.1|` for a query with both ids) are now one sequence in `-outfmt 1`
  to `4` of `psiblast` and `deltablast`, as in NCBI BLAST+ 2.17.0: their
  alignments are listed together after the first one's, each on its own row. Where NCBI BLAST+
  aborts on the merge of such a sequence's alignments, `psiblast` now refuses
  the run after the report's opening lines, before the query's report (before, it wrote rows that
  NCBI BLAST+ does not write).
