- `-sorthsps 2` and `-sorthsps 4` (order by query start, by subject start) now place an ungapped
  HSP of length 0 where NCBI BLAST+ 2.17.0 does, in BLASTP searches with `-subject` or `-db` and in
  `losat blast_formatter`: NCBI gives such an HSP no position, so it comes first. LOSAT ordered it
  by the coordinates it was stored with, and so wrote the HSPs of that subject in another order.
  The Query cover that `-sorthits` uses no longer counts letters for such an HSP.
  The same holds for a `blastn -db -ungapped` search with `-query_loc` in which an alignment
  reaches back past the query's first letter (NCBI BLAST+ writes an `alignment skipped` line for
  it): `-sorthsps 2` now puts it first, as NCBI does.
