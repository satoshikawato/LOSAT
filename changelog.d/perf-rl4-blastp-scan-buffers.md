- BLASTP, PSI-BLAST and DELTA-BLAST: a search with one very long protein query takes less memory. Two copies of the
  query that only the scan of the database reads (3 bytes per letter) are now freed when the scan ends. Results do not
  change.
