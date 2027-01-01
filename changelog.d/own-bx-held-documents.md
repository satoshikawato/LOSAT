- `blastx` and `rpstblastn` write `-outfmt 5` and `13` to `16` while they search and keep no whole report in memory, as
  `blastn` does. Before, they kept it until the end of the run where LOSAT could still have to refuse something: with a
  database made with `-parse_seqids`, or with a `-subject` title that NCBI BLAST+ 2.17.0 crashes on. When LOSAT refuses a later
  part of such a run (a title of punctuation alone, a damaged taxonomy record, a stored Seq-id with a byte that is not
  printable ASCII), the reports of the query batches before it now stand in the output. With
  `-export_search_strategy /dev/stderr` and `-outfmt 13` or `14`, a warning about a later query stands before the search
  request of its own batch, as in NCBI BLAST+.
