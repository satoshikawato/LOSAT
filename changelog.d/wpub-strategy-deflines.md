- `blastn`, `blastp`, `blastx`, `tblastn` and `tblastx`, the npm package, the Rust library and LOSAT
  Web: the BLAST archive (`-outfmt 11`) of a search with `-import_search_strategy` now lists the
  strategy's own subject sequences as the file has them, with their ids, titles and letter coding,
  as NCBI BLAST+ does. Before, a strategy whose subjects had other descriptors or codings, or any
  strategy of subjects with `-parse_deflines`, gave an archive with rewritten subjects.
- `blastn`, `blastp`, `blastx`, `tblastn` and `tblastx` with `-import_search_strategy` and
  `-outfmt 11`: a strategy file that is missing, cut off or holds a search that BLAST+ does not run
  now writes NCBI's error archive, to the standard output or to `-out`. Before, only the message on
  the standard error came and the output stayed empty.
