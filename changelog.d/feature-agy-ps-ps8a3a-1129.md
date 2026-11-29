- The PSSM gapped alignment kernels (`psiblast` / PHI-BLAST, `deltablast`, `rpsblast`, `rpstblastn`,
  and `tblastn -in_pssm`) now keep NCBI's `dp_mem_alloc` X-drop band window instead of reserving
  `N + 2` DP cells for the remaining subject length on each extension, reducing peak memory on long
  subjects while keeping byte-identical reports and lowering alignment instruction counts.
