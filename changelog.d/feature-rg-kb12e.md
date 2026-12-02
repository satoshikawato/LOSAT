- blastn `-db_soft_mask` / `-db_hard_mask`: `DbRowMasks` and `pairwise::Rows::list` now compute
  one `ordered_key` per rank when the first Seq-id equals the Seq-align id, skip scanning HSPs
  when every rank is alone with its own Seq-id, and stream masks into `MaskSeek` without an
  intermediate `Vec`; added 31 frozen NCBI BLAST+ 2.17.0 regression fixture rows (`db.kb12e.*`)
  covering `gb|...|gi|...`, multi-defline, `-html`, outfmt 1 to 4, `-lcase_masking`, and shared
  Seq-align ids across databases.
