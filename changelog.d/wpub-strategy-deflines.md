- `blastn`, `blastp`, `blastx`, `tblastn` and `tblastx`, the Rust library and the npm package
  `losat` (which takes a strategy file through `loadFile`; the LOSAT Web page cannot load one yet):
  the BLAST archive (`-outfmt 11`) of a search with `-import_search_strategy` now lists the
  strategy's own subject sequences as the file has them, with their ids, titles and letter coding,
  as NCBI BLAST+ does. Before, a strategy whose subjects had other descriptors or codings, or any
  strategy of subjects with `-parse_deflines`, gave an archive with rewritten subjects.
- `blastn`, `blastp`, `blastx`, `tblastn` and `tblastx` with `-import_search_strategy` and
  `-outfmt 11`, on the command line and in the npm package `losat`: a strategy file that is
  missing, cut off or holds a search that BLAST+ does not run now writes NCBI's error archive, to
  the standard output or to `-out` (in the npm package, the search's output). Before, only the
  message came and the output stayed empty. In the npm package, the warnings that come before the
  error are among the search's messages, such a search with `-dryrun` now ends without an error,
  the file of `tblastx`'s `-logfile` holds the error, as on the command line, and
  `-import_search_strategy -` ends with NCBI's `Failed to read search strategy`, as the command
  line does when its standard input is empty.
- `blastn`, `blastp`, `blastx`, `tblastn` and `tblastx` with `-import_search_strategy` of a
  database search whose strategy holds an empty taxid list (as a `-seqidlist` search exports it):
  the BLAST archive (`-outfmt 11`) keeps that empty list, as NCBI BLAST+ does; LOSAT left it out
  of the archive. A strategy with a taxid list and a negative one, an empty one too, now
  ends with NCBI's error "Cannot have more than one type of id list filtering." (exit status 3);
  before, LOSAT refused two filled lists in its own words and ran when one was empty.
- `blastn`, `blastp`, `blastx`, `tblastn` and `tblastx` with `-import_search_strategy`: a strategy
  whose subject sequence LOSAT does not import (for example one with a comment) is refused with a
  message that names the subject; before, the message called it a query. A query's giim Seq-id is
  now refused as "a giim Seq-id of a query" (before: "a giim Seq-id in the queries"). The refusals
  of letters that LOSAT does not read (a delta Bioseq past 2^32 letters, a Bioseq made of other
  Bioseqs, packed letters that end inside their last byte) name neither a query nor a subject, here
  and in `blast_formatter`'s refusal of an archive's subject; before, they called it a query.
