- `psiblast` with `-subject -parse_deflines` and `-max_target_seqs` or `-num_iterations`: the refusal
  of two subject records whose ids NCBI BLAST+ 2.17.0 takes for one sequence (such as `emb||X` and `gb||X`) now also
  counts a record that an earlier query batch's prefetch loaded beyond the `-max_target_seqs` cut, and one whose
  letters the PSSM of a batch with the prefetch off (`PRE_FETCH_SEQS_LIMIT`) read. NCBI then shows the record it
  loaded in the other's place, or makes the next round's PSSM from its letters; LOSAT wrote the other record, or
  other scores in the next round, with exit status 0. Refused by name instead (exit status 1).
