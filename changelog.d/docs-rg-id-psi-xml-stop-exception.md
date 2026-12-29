- `psiblast -outfmt 5` with several queries, `-parse_deflines` and two or more rounds: where NCBI
  BLAST+ 2.17.0 stops with `Cannot get sequence data` at a query of more than 1,024 letters that an
  earlier query has reported as a hit, LOSAT writes the whole report. This is now recorded as an
  approved exception ([PRNUM](docs/product_decisions/PD-LOSAT-NCBI-DEFECTS.d/PRNUM.md)), and the manual
  says so. LOSAT's behaviour does not change.
