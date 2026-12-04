- `psiblast` with `-subject -parse_deflines`: the refusal of two subject records whose ids NCBI BLAST+ 2.17.0 takes
  for one sequence (such as `emb||X` and `gb||X`) now also counts a record that an earlier query batch's prefetch
  loaded beyond the `-max_target_seqs` cut, and each record whose letters a batch's PSSM reads one by one: every
  subject that the PSSM includes, in a search that makes one (`-num_iterations` above 1, or
  `-save_pssm_after_last_round`) where the batch's prefetch is off (`PRE_FETCH_SEQS_LIMIT`, or always with `-outfmt` 8,
  9 and 12). NCBI then shows the record it loaded in the other's place, or makes the PSSM from the other record's
  letters; LOSAT wrote the other record, or other scores in the next round, with exit status 0. Refused by name
  instead (exit status 1).
