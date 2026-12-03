- In `blastn`, `blastp`, `tblastx`, `rpsblast`, and `psiblast` / `deltablast` searches that do
  not read a PSSM, a reported database subject whose Seq-align ID the batch's scope finds as a
  query (a generated `lcl|Query_N` or a `-parse_deflines` ID) is no longer loaded from the
  database during report walks or batch prefetch, matching NCBI BLAST+ 2.17.0: a damaged taxonomy
  database (`taxdb.btd`/`taxdb.bti`) writes no taxonomy messages or refusal for such a subject,
  a bulk-prefetch holder is not loaded for it (`PD-LOSAT-NCBI-DEFECTS` 1.146), and
  `-parse_deflines` self-searches execute fewer instructions (`-8.5 %` on megablast and `-3.4 %` on
  `blastn -task blastn` in callgrind Ir).
