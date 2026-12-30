- `losat psiblast`, and `losat deltablast` in its rounds after the first, with `-subject`,
  `-parse_deflines` and `-max_target_seqs` (or the same limit set by `-num_descriptions` and
  `-num_alignments`) now keep every subject record that NCBI BLAST+ 2.17.0 counts as the same subject
  (records whose hits follow each other and whose ids match, such as `gb||LOCUSZ` and `emb||LOCUSZ`).
  Before, LOSAT kept only the first record's hits. Where NCBI's prefetch is off (`PRE_FETCH_SEQS_LIMIT`)
  or fails in the query batch in which one of them first has hits, NCBI can show one record's hits under
  the other's name; LOSAT stops with a named error there.
