- PHI-BLAST (`psiblast -phi_pattern`), `psiblast` rounds after the first, `deltablast`, `rpsblast`,
  `rpstblastn` and `tblastn -in_pssm` use less memory on long subjects, with the same reports, and
  PHI-BLAST, `psiblast`, `deltablast` and `rpsblast` take less time. PHI-BLAST against one subject of
  12 million residues peaks at 37 MiB instead of 173 MiB (NCBI BLAST+ 2.17.0: 61 MiB) in about 21 %
  less time; three `psiblast` rounds against a database of 10 million residues peak at 78 MiB instead
  of 116 MiB (NCBI: 89 MiB) in about 4 % less time; `deltablast` takes about 5 % less time and
  `rpsblast` 1 to 6 % less. The gapped alignments of these programs keep only the cells that NCBI's
  X-drop band can reach, as `blastp` already does, instead of one cell per remaining subject letter.
