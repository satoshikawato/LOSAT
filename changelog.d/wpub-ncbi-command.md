- LOSAT Web: Run details show NCBI BLAST+'s command for the same search under LOSAT's, so that you can
  run the search with BLAST+ and compare the results. BLAST+ does not read compressed files: for a
  compressed query or subject the command has the name of the decompressed file, and a line says which
  file to decompress to which name; where that name is another word of the command, or the last part
  of a path in it (`/proc/self/cwd/x_1.fa`, and as Windows reads a name: `C:x_1.fa`, `x_1.fa.`), the file gets another one. Where the query and the subject are two different files of one name, or where the
  command writes a file of an input's name (`-outfmt 13` or `14`, also written `014`, and a query named
  `results` or `results_1.json`), that input gets another name in both commands and the line says to copy it there,
  so that each command reads what the run read. Both commands use one set of names, so that every file
  of the line can be made in one folder. The command of each output in Outputs uses the same rule, with
  a line for its command.
  For a search with the WindowMasker counts of a taxonomy ID, a line says where both commands look for
  the counts file. A TBLASTN search with `-db_gencode 32`, which BLAST+ refuses, has no BLAST+ command,
  and Run details say so. The line at the top of Run details keeps its option names whole on a narrow
  screen.
