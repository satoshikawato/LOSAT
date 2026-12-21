- LOSAT Web: Run details show NCBI BLAST+'s command for the same search under LOSAT's, so that you can
  run the search with BLAST+ and compare the results. BLAST+ does not read compressed files: for a
  compressed query or subject the command has the name of the decompressed file, and a line says which
  file to decompress to which name; where that name is the other input's, the file gets another one.
  Where the query and the subject are two different files of one name, the subject gets another name in
  the command, and the line says to copy it there.
  For a search with the WindowMasker counts of a taxonomy ID, a line says where both commands look for
  the counts file. A TBLASTN search with `-db_gencode 32`, which BLAST+ refuses, has no BLAST+ command,
  and Run details say so. The line at the top of Run details keeps its option names whole on a narrow
  screen.
