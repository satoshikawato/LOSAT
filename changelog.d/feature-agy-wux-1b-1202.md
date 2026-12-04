- Web: accepted Subject FASTA inputs now show a `Make database` button (on the card for one input, or
  under the cards for several in Combined mode) that runs `makeblastdb` in the browser and puts the
  resulting database into the Subject Database (`-db`) field while keeping the FASTA sources in the
  draft; Run details name the run that made the database (`made by run N`). With a 100.9 MB protein
  FASTA (pdbaa, 156,894 sequences) as the subject of a BLASTX search of 4 cDNAs in Chromium on Linux,
  making the database took 2.9 s, each search with it took 3.8 s instead of 6.0 s with the FASTA, and
  the browser's peak memory during the search was 1,339 MiB instead of 1,862 MiB; E-values are the
  same either way.
