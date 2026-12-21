- LOSAT Web: Run details show NCBI BLAST+'s command for the same search under LOSAT's, so that you can
  run the search with BLAST+ and compare the results. BLAST+ does not read compressed files: for a
  compressed query or subject the command has the name of the decompressed file, and a line says which
  file to decompress first. A TBLASTN search with `-db_gencode 32`, which BLAST+ refuses, has no such
  command, and Run details say so.
