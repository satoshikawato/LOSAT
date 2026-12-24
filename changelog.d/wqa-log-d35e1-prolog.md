- `blastp`, `rpsblast`, `psiblast`, `deltablast`, `tblastx` and `blastn` now write their prolog
  before they read their queries, as NCBI BLAST+ does: a search that ends at its prolog (a failed
  write such as `-out /dev/full`, or the error of a malformed `./.ncbirc` under `-html`) no longer
  reads its whole query input first, so a query on standard input is left unread. LOSAT's refusal of
  an `-out_pssm` file that it cannot write as NCBI does in `psiblast` with `-query` and in
  `deltablast` (such as a named pipe, or in LOSAT Web a file of the run's database; a `psiblast` run
  of `-in_pssm` or `-in_msa` still refuses it before its prolog), and `tblastx`'s refusals of an
  `IDENTITY` matrix without its statistics and of a `BLASTMAT` matrix file, now come after the
  prolog, on the command line and in the library, which LOSAT Web runs. A search that goes on gives
  the same output.
