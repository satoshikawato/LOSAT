- `blastn`, `blastp`, `blastx`, `tblastn` and `tblastx` with `-import_search_strategy`: a command line
  with a wrong argument now fails as in NCBI BLAST+. The strategy's warnings (`Overriding query in
  saved strategy` and the like) come before the error, and of several wrong arguments the same one is
  reported, with the same exit status: `-query_loc`, `-query`, `-out` and the formatting options are
  read before the database or `-subject`. `blastn -use_index true` without an index name writes the
  error archive for `-outfmt 11`. Searches without a strategy file, and those that succeed, are
  unchanged.
