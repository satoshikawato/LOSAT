- With `-parse_deflines`, a query record that has an earlier query record's accession under another
  name or Seq-id type (for example `gb|X.1|KCNA` then `gb|X.1|KCNB`, `gb|X.1|KCNA` then `gb|X.1|`, or
  `gb|X.1|` then `ref|X.1|`) is now searched with its own letters, as in NCBI BLAST+ 2.17.0, in
  `blastp`, `blastn`, `blastx`, `tblastn`, `tblastx` and `deltablast`, and in `psiblast` where one
  scope holds both records (`-outfmt 5`). Before, LOSAT searched the earlier
  record's letters in its place and wrote no message. Two records of one Seq-id that differ only in
  the letter case of the name, or `gb|X.1|` then `emb|X.1|`, are still one sequence, as in NCBI. A
  record with several Seq-ids whose best one (by which NCBI reads the record) has an earlier
  record's accession under another name or Seq-id type while another of its ids is an earlier
  record's now gets LOSAT's refusal of a partial Seq-id match (exit status 1, with its
  message) instead of the earlier record's letters.
