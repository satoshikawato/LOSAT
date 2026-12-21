- LOSAT Web and the npm package `losat`: the BLAST archive (`-outfmt 11`) of a search with
  `-import_search_strategy` that gives its own query, subject or database now holds the warnings
  that NCBI BLAST+ writes into it, `Overriding database/subject in saved strategy` and
  `Overriding query in saved strategy`. Before, only the run's messages had them. The Rust library's
  archive likewise gains blastn's `Overriding megablast BLAST DB indexed options in saved strategy`
  (`-use_index` over a strategy). The command line already wrote all of them.
