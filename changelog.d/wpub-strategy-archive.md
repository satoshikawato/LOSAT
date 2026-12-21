- LOSAT Web and the npm package `losat`: the BLAST archive (`-outfmt 11`) of a search with
  `-import_search_strategy` now holds the warnings that NCBI BLAST+ writes into it for the inputs and
  options that the command line replaces: `Overriding database/subject in saved strategy`,
  `Overriding query in saved strategy` and, in BLASTN with `-use_index`, `Overriding megablast BLAST
  DB indexed options in saved strategy`. Before, only the run's messages had them. The archive of the
  Rust library gains the last one, since the library's call takes no input options. The command line
  already wrote all of them.
