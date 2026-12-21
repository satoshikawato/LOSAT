- LOSAT Web, the npm package `losat` and the Rust library: a search with an imported search strategy
  that ends with an error now gives what NCBI BLAST+ 2.17.0 writes for it. The strategy's warnings
  (`Overriding database/subject in saved strategy` and the like) come before the error, also where
  the error is one of the inputs, and of several wrong arguments the one that NCBI reads first is
  reported: `-query_loc`, `-out`, `-outfmt` and the other formatting options, then the subjects,
  the database's index options and the queries. In LOSAT Web, the npm package and the Rust
  library's `Search::read_strategy`, a refusal in LOSAT's own words after those warnings (such as
  a query whose first line is an accession) has `Error: ` in front of it, as on the command line;
  the library's `run` and `run_to_file` write the warnings to `diagnostics` and return the refusal
  alone. `Search::read_strategy`'s NCBI errors of a file it cannot import (`Failed to read search
  strategy`, the refusal of a PSSM strategy) no longer end with a newline, as its other errors.
- LOSAT Web and the npm package: an NCBI error that ends a TBLASTX run before its search (a wrong
  `-outfmt` value, a file of `-export_search_strategy` that cannot be made, an imported strategy's
  wrong `-query_loc` where `-outfmt` is wrong too) is now in the file of `-logfile`, as on the
  command line; the file was empty.
- The Rust library: when the subjects and a query that `run`, `run_to_file`, `run_collect` or
  `run_batches` are given as records are both refused, the error is the subjects' refusal, as on
  the command line, which reads the subjects first (for example, with `-parse_deflines`, two
  subject records of one accession, with and without its version, and a query whose id a subject
  has with other letters).
