- `psiblast` and `deltablast` with several rounds: peak memory is a little lower and the same on every run of the same
  command. Before, a two-round `deltablast` run peaked at one of two values 140 KiB apart (TBD % of its TBD MiB; NCBI
  BLAST+ 2.17.0: TBD MiB), depending on where earlier small blocks happened to lie; it now peaks at TBD on every run. Each
  PSSM word table is built straight into its final cells, without the 669 KiB of per-word list headers and the thousands
  of small lists made before, and a query's later PSSM rounds (deltablast's from round 2, psiblast's from round 3, or
  from round 2 with `-in_pssm`) build on the cells of the round before. `tblastn -in_pssm`, one-round PSSM searches and
  `makeprofiledb` build their tables the same way. Reports and database files do not change.
