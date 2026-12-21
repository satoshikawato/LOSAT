- LOSAT Web, the npm package `losat` and the Rust library: a search with an imported search strategy
  that ends with an error now gives what NCBI BLAST+ 2.17.0 writes for it. The strategy's warnings
  (`Overriding database/subject in saved strategy` and the like) come before the error, also where
  the error is one of the inputs, and of several wrong arguments the one that NCBI reads first is
  reported: `-query_loc`, `-out`, `-outfmt` and the other formatting options, then the subjects,
  the database's index options and the queries. In LOSAT Web, the npm package and the Rust
  library's `Search::read_strategy`, a refusal in LOSAT's own words after those warnings (such as
  a query whose first line is an accession) has `Error: ` in front of it, as on the command line;
  the library's `run` and `run_to_file` write the warnings to `diagnostics` and return the refusal
  alone.
