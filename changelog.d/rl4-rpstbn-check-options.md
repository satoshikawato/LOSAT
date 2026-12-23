- `rpstblastn`: with `-sum_stats true` or `-ungapped -comp_based_stats 0` (cases where NCBI BLAST+
  crashes or gives an undefined result), LOSAT now refuses at the first query batch with a query that
  can be searched, after it has written the reports of the query batches before, as NCBI BLAST+ writes
  them before it fails; before, LOSAT refused these options before writing anything. A run whose
  queries cannot be searched at all (for example queries of N only) now ends as NCBI's does, with its
  warnings and exit status 0, where LOSAT refused it.
