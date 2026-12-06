- `psiblast`, `deltablast`, `tblastn -in_pssm` and `makeprofiledb`: lower memory while each PSSM word table is built, and
  a lower heap after it (a two-round `deltablast` run: TBD MiB at its peak, was TBD MiB; NCBI BLAST+ 2.17.0: TBD MiB).
  The table now goes straight into its final cells, without the 669 KiB of per-word list headers and the thousands of
  small lists it was copied from before. Reports and database files do not change.
