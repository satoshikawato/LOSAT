- Changed: when `K * searchsp / E` in `BLAST_Cutoffs` (`BlastKarlinEtoS_simple`) overflows `f64`,
  all eight search programs (`blastn`, `tblastx`, `tblastn`, `blastx`, `blastp`, `psiblast`,
  `rpsblast`, `rpstblastn`) now use the single finite mathematical cutoff `ln K + ln searchsp - ln E`
  (`PD-LOSAT-NCBI-DEFECTS` approved exception 8, version 1.130; Owner 2026-11-28 `Q-ETOS8=B`).
  Removed the dead x86-64 `INT_MIN` branch from `stats::cutoffs`, lowered E. coli MG1655 x O157:H7
  Sakai `-task blastn -evalue 1e-300` (1 thread) from 146.7 s / 1.39 GiB RSS to ~10 s / ~61 MiB
  RSS, and updated `db.etos.bn.int4min.ss.e300` to expect the finite-quotient 0-row output of
  `db.etos.bn.finite.ss.e200` (line RG, RG-XTetos8b).
