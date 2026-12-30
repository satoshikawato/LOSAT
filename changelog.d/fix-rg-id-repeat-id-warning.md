- With `-parse_deflines`, a query file that holds one id twice (`>q1 a` and `>Q1 b`): the
  warning about the later query now names that query's own id (`Q1 a`, as NCBI BLAST+ does;
  before `q1 a`), on standard error and in outfmt 5, 15 and 16, in BLASTP, BLASTN, BLASTX,
  TBLASTN, TBLASTX, RPSBLAST, RPSTBLASTN, PSIBLAST and DELTABLAST. When the later query has no
  letters, these programs run as NCBI does instead of stopping with an error (PSIBLAST with
  `-phi_pattern` and one round), and DELTABLAST ends with NCBI's error.
