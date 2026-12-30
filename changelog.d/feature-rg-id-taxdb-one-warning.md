- Database searches with a `taxdb.btd` that is shorter than `taxdb.bti` says (a broken or mixed
  taxonomy download) print one warning that says what to do, instead of NCBI's `[blastp] Error: `
  text once for each lookup. The report is unchanged. Runs that LOSAT refused over such a file
  are now written with NCBI's report. In the BLAST archive of `psiblast` and `deltablast`
  (`-outfmt 11`) the messages hold that one warning in place of NCBI's.
