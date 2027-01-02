- `psiblast -phi_pattern` (one round): hits after a record without letters stand under their own query, and that record gets a
  no-hit report (`Sequence contains no data`), in every format, `-db`/`-subject`, CLI, libraries and LOSAT Web (NCBI BLAST+
  2.17.0 writes them under that record). With `-parse_deflines`, a file where such a record shares another query's ID in the
  other case (`>q1`, `>Q1`) is now searched; without pattern statistics, `-outfmt 0` to `4` write every query's report ([record](docs/product_decisions/PD-LOSAT-NCBI-DEFECTS.d/2790.md)).
