- `losat psiblast` with `-subject`, `-parse_deflines` and `-max_target_seqs` now keeps every subject
  record that NCBI BLAST+ 2.17.0 counts as the same subject (records whose hits follow each other and
  whose ids match, such as `gb||LOCUSZ` and `emb||LOCUSZ`). Before, LOSAT kept only the first
  record's hits.
