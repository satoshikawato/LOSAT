- The Rust library's `losat::api::run` and `losat::api::run_collect`, `pylosat`, and LOSAT Web
  (which writes a run's own `-outfmt` alongside `0`, `6`, `7` and `11`) no longer refuse or fail a
  call writing several output formats from one search in `blastn`, `blastp` (with `psiblast`),
  `blastx`, `tblastn` or `tblastx` where the shared search cannot give one of its formats what
  that format's command line alone gives: that format stops writing in the shared search, which
  goes on for the other formats, and is searched again on its own so that its report, messages and
  error (if any) are those of its command line alone. Formats whose own command line refuses the
  input are still refused (a library or `pylosat` call fails with that format's own message; a
  LOSAT Web run fails if the run's own `-outfmt` fails, while another failing format holds its own
  message and the other formats are written).
  For example, on a reported database sequence whose stored title has a byte outside `' '` to
  `'~'`, each format now reads or refuses the title as its command line alone does rather than
  failing on a single shared reading; and in a LOSAT Web `blastn` search (such as with
  `-outfmt 6`) using `-dbsize` over a database list that keeps no sequence, the tables and
  `-outfmt 0` are now written while only `-outfmt 11` holds its refusal. A call whose formats the
  shared search can all serve still searches once, as before; otherwise, each format searched
  again on its own costs one more search of the same inputs (when the shared search itself ends
  with an error that comes from no single format, the formats not already refused are searched
  again one after another, stopping at the first whose own search fails the call, though any
  BLAST archive (`-outfmt 11`) among them is still searched), while an error with which a format's
  command line alone ends in the same way still stops at once without a second search. The call's
  messages (`diagnostics` in the Rust library, `outcome.diagnostics` in `pylosat`, and Warnings in
  LOSAT Web) are those that the command line of the call's first format (in a library or `pylosat`
  call with `-num_descriptions` or `-num_alignments`, of its first format other than `0` to `4`
  where it has one, as before) writes to standard error (from its own search when searched again),
  and LOSAT Web's `-export_search_strategy` file is likewise that of the run's own format, also
  when that format is searched again.
- In `tblastn` (also on the command line), when a query batch ends the run with an error after its
  alignments read database titles, NCBI BLAST+'s messages about those titles (such as its
  `(803.7)` error about a byte it replaced in a title) are now written with that batch's other
  messages before the error, where NCBI BLAST+ 2.17.0 writes them, and the batches after it write
  none. Previously, they came after the messages of the last reported query.
