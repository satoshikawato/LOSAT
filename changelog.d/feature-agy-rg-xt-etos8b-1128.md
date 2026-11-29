- Changed: BLASTN no longer extends every seed when `K * searchsp / E` in `BLAST_Cutoffs`
  (`BlastKarlinEtoS_simple`) overflows `f64` (such as on large genome pairs with `-evalue 1e-300`):
  all eight search programs (`blastn`, `tblastx`, `tblastn`, `blastx`, `blastp`, `psiblast`,
  `rpsblast`, `rpstblastn`) now use the single finite mathematical cutoff `ln K + ln searchsp - ln E`
  (`PD-LOSAT-NCBI-DEFECTS` approved exception 8, version 1.130; Owner 2026-11-28 `Q-ETOS8=B`). On
  E. coli MG1655 x O157:H7 Sakai `-task blastn -evalue 1e-300` (1 thread), this lowers LOSAT from
  146.7 s / 1.39 GiB RSS to 9.7 s / 61 MiB RSS, removes the x86-64 `INT_MIN` conversion path and
  `CutoffConversion` from `stats::cutoffs`, and updates `db.etos.bn.int4min.ss.e300` to expect the
  finite-quotient 0-row output of `db.etos.bn.finite.ss.e200` (line RG, RG-XTetos8b).
