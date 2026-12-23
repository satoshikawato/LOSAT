- LOSAT Web no longer puts "Not yet supported" on a run. The label compared a run's options with a
  table made from some of the project's test records. The table held no search of a database (`-db`)
  and no PSI-BLAST search, so every one of these had the label, although LOSAT supports them. Run
  details still say that TBLASTN and TBLASTX results can differ from NCBI BLAST+ when a local subject
  is searched with a genetic code other than 1 (`-db_gencode`).
