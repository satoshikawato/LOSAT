- LOSAT Web runs blast_formatter on the archive of a database (`-db`) search, and `-db` searches
  that fetch many of the database's sequences, faster: it reads a database's files in whole 64 KiB
  blocks, which cost no more to read than a few bytes, and keeps the blocks that a run reads
  again. On a busy machine, blast_formatter (`-outfmt 0`) of a BLASTN search of 10 queries against
  the 16S rRNA database (5,000 subjects) took about 2.6 s (2.4 to 2.6 s) instead of about 88 s (85
  to 88 s) in Chromium and about 3.6 s (2.0 to 6.2 s) instead of 27 s (18 to 29 s) in Firefox;
  with one query (500 subjects) 0.56 s instead of 5.3 s in Chromium and 1.6 s instead of 3.4 s in
  Firefox. The 10-query search took about 6.5 s instead of 27 s in Chromium and 8.2 s instead of
  15 s in Firefox. A BLASTP `-db` search took as long as before. The reports do not change.
