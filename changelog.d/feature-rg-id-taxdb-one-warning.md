- Database searches with a `taxdb.btd` that is shorter than `taxdb.bti` says (a broken or mixed
  taxonomy download) print one warning that says what to do, instead of NCBI's `[blastp] Error: `
  text once for each lookup. The report is unchanged. 51 runs that LOSAT refused over such a file
  are now written with NCBI's report; 11 `psiblast`/`deltablast` `-outfmt 11` runs end with an
  error before the archive is written.
