- `blast_formatter`: an archive's E-value is printed and compared as NCBI BLAST+ 2.17.0 reads it, so
  `-outfmt 0` (with or without `-html`), `1` to `4` and `18` print a `NOT-A-NUMBER` E-value as
  `-nan`, and `-sorthsps 2`, `3` and `4` break their ties by E-value with absent, negative and
  below-1e-180 E-values as NCBI does (blastn, blastp, blastx, tblastn, tblastx and psiblast
  archives). Search output is unchanged.
