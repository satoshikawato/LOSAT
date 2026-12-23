- LOSAT Web: blast_formatter on the archive of a `-db` search is faster where it fetches many of the database's
  sequences: the places of the database that a run reads again are kept up to 120 MiB for the whole run, which its
  threads share (one thread may use all of it), instead of 24 MiB in each thread. A run keeps at most those 120 MiB
  besides the 8 MiB that each of its threads keeps of what it read once. Measured on that case (blast_formatter
  `-outfmt 0` of the archive of a BLASTN search of 10 16S rRNA queries with `-max_target_seqs 1000` against a 99 MiB
  database, the database read for the first time), it took 32 s instead of 72 s in Chromium and 18 s instead of 40 s
  in Firefox, with 8,982 reads of the run's files instead of 21,340. The reports do not change.
