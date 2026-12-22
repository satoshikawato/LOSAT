- `losat psiblast` with `-subject`, `-parse_deflines` and `-max_target_seqs` now writes every subject
  record that NCBI BLAST+ 2.17.0 counts as the same subject (records that follow each other and
  whose ids match, such as `gb||LOCUSZ` and `emb||LOCUSZ`). Before, LOSAT wrote only the first
  record's rows.
