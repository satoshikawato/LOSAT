- `blastp`, `rpsblast`, `psiblast`, `deltablast` and `tblastx` now make their formatter before they
  read their queries, as NCBI BLAST+ does: a search that ends there (a format that needs a file
  name, the refusal of a `SEQ_ID_` variable, an error of the database's masks or a refusal of the
  list's totals) no longer reads its whole query input first, so a query on standard input is left
  unread. In `psiblast` and `deltablast`, such an end, and the formatter's warnings, now come
  before LOSAT's refusal of a PSSM file that it cannot write as NCBI does (`-out_pssm`,
  `-out_ascii_pssm`), on the command line and in the library. A search that goes on gives the same
  output.
