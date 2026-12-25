- `rpsblast` and `rpstblastn`: when LOSAT refuses the search of a query batch (a case where NCBI
  BLAST+ crashes, never ends or gives an undefined result, such as `-sum_stats true`, `rpstblastn
  -ungapped -comp_based_stats 0`, an extreme `-xdrop_gap`, a Smith-Waterman redo without end or a
  query above 5,000,000 letters), it now first writes the reports of the query batches before, as
  NCBI BLAST+ does and as `deltablast -rpsdb` already did; before, `rpsblast` wrote no report and
  `rpstblastn` refused `-sum_stats true` and `-ungapped` before writing anything. `-sum_stats true`
  is refused only at a query whose search finds an alignment (also one that `-evalue` would not
  report), where NCBI BLAST+ fails: a query whose search finds no alignment gets NCBI's report,
  and a search over an alias file of one volume with a negative sequence count (`NSEQ`) gets,
  with `-searchsp` or `OLD_FSC`, NCBI's error `Unknown error code 1` (exit status 3). A
  profile database whose scale makes NCBI BLAST+ change its statistics from hit to hit is likewise
  refused only at a query whose search finds an alignment, and is searched as NCBI does with
  `-searchsp` or `OLD_FSC` together with composition-based statistics, where NCBI BLAST+ does not
  use that scale for its statistics.
  A refusal that concerns the database or the options comes at the first query batch with a query
  that can be searched, so a run whose queries cannot be searched at all (for example queries of X
  only for `rpsblast`, or of N only for `rpstblastn`) now ends as NCBI's does, with its warnings and
  exit status 0, where LOSAT refused it.
