- `blastn`, `blastp`, `blastx`, `tblastn` and `tblastx` with `-import_search_strategy`: a command line
  with a wrong argument now fails as in NCBI BLAST+. The strategy's warnings (`Overriding query in
  saved strategy` and the like) come before the error, and of several wrong arguments the same one is
  reported, with the same exit status: `-query_loc`, `-query`, `-out` and the formatting options are
  read before the database or `-subject`. `blastn -use_index true` without an index name writes the
  error archive for `-outfmt 11`. `-out` with the name of the `-subject` file or of a GI or Seq-id
  list file (`-gilist`, `-seqidlist` and their `-negative_` forms), which ran before, now empties
  that file and stops, as in NCBI. Searches without a strategy file are unchanged.
