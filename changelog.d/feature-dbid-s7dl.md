- `deltablast` with `-subject -parse_deflines`: two subject records whose ids NCBI BLAST+ 2.17.0 takes for one
  sequence (such as `emb||X` and `gb||X`) are now refused by name (exit status 1) where NCBI shows one in the other's
  place, as `psiblast` already did. DELTABLAST searches each subject on its own, and its prefetch counts the alignments of
  every query and subject of the batch together (`PRE_FETCH_SEQS_LIMIT`); with the prefetch off, a record read for a
  later query or subject whose id finds an earlier-read record is shown as that earlier record. LOSAT wrote the record's
  own id and letters with exit status 0. Searches whose
  prefetch stays on, and records that do not find an earlier one, keep NCBI's output.
- `deltablast -db` with several queries in a batch and `PRE_FETCH_SEQS_LIMIT`: the prefetch counts the alignments of
  all of the batch's queries, as NCBI's does, so a taxonomy database error that NCBI does not write (its prefetch off)
  is no longer written.
