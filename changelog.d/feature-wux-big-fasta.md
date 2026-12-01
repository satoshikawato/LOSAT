- Web: a large FASTA input is read in less time and memory, and its card shows how much of it has been
  read (`Reading the records… 46 %`) where it showed the same words for the whole read: NCBI's pdbaa
  (100.9 MB, 156,894 records) stayed on "Reading the records…" for 11-19 s. Reading an input no longer
  computes a digest of each record, which nothing used, and keeps less memory for each record.
