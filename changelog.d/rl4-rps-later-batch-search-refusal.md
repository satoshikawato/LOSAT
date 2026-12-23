- `rpsblast`: when LOSAT refuses the search of a later query batch (a case where NCBI BLAST+ crashes,
  never ends or gives an undefined result, such as `-sum_stats true`, an extreme `-xdrop_gap`, or a
  Smith-Waterman redo without end), it now first writes the reports of the query batches before, as
  NCBI BLAST+ does and as `rpstblastn` and `deltablast -rpsdb` already did; before, `rpsblast` wrote
  no report. A refusal that concerns the database or the options comes at the first query batch with
  a query that can be searched, so a run with such an option whose queries cannot be searched at all
  (for example a query of X only) now ends as NCBI's does, with its warning and exit status 0, where
  LOSAT refused it.
