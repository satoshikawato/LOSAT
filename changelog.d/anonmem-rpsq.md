- rpsblast needs less memory with many queries: each query's composition-based statistics store
  (about 5.5 KiB at the default -max_target_seqs on 64-bit builds) is now allocated only when a match enters it, which
  rpsblast's never does, and each query's hit list of a database volume now keeps only the space
  of the profiles it holds, rather than space for 100 profiles until the volume's search ends.
  rpstblastn and deltablast's domain search keep their hit lists the same way, and blastp, psiblast
  and deltablast queries whose store no match enters no longer allocate it. The reports do not
  change.
