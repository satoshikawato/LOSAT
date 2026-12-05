- `psiblast` with `-subject -parse_deflines`: the refusal of two subject records whose ids NCBI BLAST+ 2.17.0 takes
  for one sequence (such as `emb||X` and `gb||X`) now also counts a record that an earlier query batch's prefetch
  loaded beyond the `-max_target_seqs` cut, and each record whose letters a batch's PSSM reads one by one: every
  subject that the PSSM includes, in a search that makes one (`-num_iterations` above 1, or
  `-save_pssm_after_last_round`) where the batch's prefetch is off (`PRE_FETCH_SEQS_LIMIT`, which `-outfmt` 8,
  9 and 12 take as 0 below 2147483647). NCBI then shows the record it loaded in the other's place, or makes the PSSM
  from the other record's letters; LOSAT wrote the other record, or other scores in the next round, with exit
  status 0. Refused by name instead (exit status 1).
- `blastp`, `psiblast`, `blastx`, `tblastn`, `blastn` and `tblastx` with `-subject -parse_deflines`, a query batch
  whose prefetch is off: two records that one way only take each other for one sequence (such as `pir|ABCD|`, which
  finds `pir||ABCD`, and `pir||ABCD`, which does not find `pir|ABCD|`) are no longer refused where the reports read
  the one that finds nothing first, as NCBI reads them in the alignments' order and shows each record (LOSAT refused
  them with exit status 1). A pairwise report (`-outfmt` 0 to 4) with `-sorthits` 1 to 4, which reads them in its
  sorted order, still refuses them either way.
- `blastx`, `blastn`, `tblastn` and `tblastx` with `-subject -parse_deflines`, a query batch whose prefetch is off: a
  table that shows no field of the subject's record but its length (such as `-outfmt '6 qseqid slen'`) reads no
  record, and NCBI shows each Seq-align's own length; LOSAT refused two records that NCBI BLAST+ 2.17.0 takes for one
  sequence there with exit status 1, and now writes NCBI's bytes (`blastp` and `psiblast` already did).
- The library API (`losat::api::run`), `psiblast` with `-subject -parse_deflines` and several formats in one call:
  each format is now checked as its own command line's run reads the records, also by those that run read for the
  earlier queries. `-outfmt` 8, 9 and 12 never prefetch, so with `-num_iterations` above 1 their PSSM reads the
  records one by one; after `-outfmt` 0 or 6 in the same call, LOSAT checked them by that format's prefetch, or by
  the records that format's prefetch loaded for an earlier query, and wrote other scores in the next round than
  NCBI's run of that format alone, with no error. Refused by name instead, as the format's own run is.
