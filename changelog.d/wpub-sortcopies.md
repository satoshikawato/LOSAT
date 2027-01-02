- Pairwise reports (`-outfmt` 0 to 4) with `-sorthits`: copies of one database record (the same
  record in two databases searched together) that the sort puts next to each other now have one
  description line and one alignment heading, with the scores of all their alignments, as in NCBI
  BLAST+. Before, each copy had its own line and heading, and LOSAT Web's table had the values of
  one copy only. Reports without `-sorthits` already showed such copies so.
- With the prefetch of the sequences off (`PRE_FETCH_SEQS_LIMIT`), the pairwise reports with
  `-sorthits` or `-sorthsps` now read the sequences in the order of the sorted hits.
