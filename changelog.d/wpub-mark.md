- LOSAT Web no longer puts "Not yet supported" on a run. The label only said that the run's options
  were not among those of the project's test cases, so every search of a database (`-db`) and every
  PSI-BLAST search had it, although LOSAT supports them. Run details still name the one approved
  difference from NCBI BLAST+ that can change a search's results: a local subject searched with a
  genetic code other than 1 (`-db_gencode`, TBLASTN and TBLASTX).
