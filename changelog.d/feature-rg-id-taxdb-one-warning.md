- Database searches with a `taxdb.btd` that is shorter than `taxdb.bti` says (a broken or mixed
  taxonomy download) print one warning that says what to do, instead of NCBI's `[blastp] Error: `
  text once for each lookup. The report is unchanged. Runs that LOSAT refused over such a file
  are now written with NCBI's report. `psiblast` and `deltablast` with `-outfmt 11` end with an
  error before the archive is written, where NCBI saves each of its messages in the archive.
