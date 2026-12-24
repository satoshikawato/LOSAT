- `blastp`, `rpsblast`, `psiblast`, `deltablast`, `tblastx` and `blastn` now write their prolog
  before they read their queries, as NCBI BLAST+ does: a search that ends at its prolog (a failed
  write such as `-out /dev/full`, or the error of a malformed `./.ncbirc` under `-html`) no longer
  reads its whole query input first, so a query on standard input is left unread. LOSAT's refusal
  of an `-out_pssm` file that it cannot write as NCBI does (such as a named pipe) in `psiblast`
  and `deltablast`, and `tblastx`'s refusals of an `IDENTITY` matrix without its statistics and of
  a `BLASTMAT` matrix file, now come after the prolog, on the command line and in the library. A
  search that goes on gives the same output.
