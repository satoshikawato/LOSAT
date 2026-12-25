- `blastp`, `rpsblast`, `psiblast`, `deltablast` and `tblastx` now make their formatter before they
  read their queries, as NCBI BLAST+ does: a search that ends there (a format that needs a file
  name, the refusal of a `SEQ_ID_` variable, an error of the database's masks, a `BATCH_SIZE` that
  does not parse or a refusal of the list's totals) no longer reads its whole query input first,
  so a query on standard input is left unread. In `psiblast` with `-query` and in `deltablast`,
  such an end and the formatter's warnings (an unknown mask name, subjects without letters,
  deltablast's domain database lines) now come before LOSAT's refusal of an `-out_pssm` file that
  it cannot write as NCBI does (such as a named pipe), on the command line and in the library. A
  search that goes on gives the same output.
