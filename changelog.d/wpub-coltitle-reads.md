- LOSAT Web runs `-db` searches that fetch many of the database's sequences, and blast_formatter on
  the archive of a `-db` search, faster: a read of a few bytes elsewhere takes the whole 64 KiB block
  that holds them, which costs no more to read, a read in order reads ahead, a read over more blocks
  takes its own bytes, and the blocks that a run reads again are kept. On a busy machine, with a
  database read for the first time, a BLASTN search of 10 16S rRNA queries against a 66 MiB database
  took about 13 s instead of 16 s in Firefox and 14 s instead of 17 s in Chromium with
  `-max_target_seqs 100`, 19 s instead of 56 s in Firefox and 18 s instead of 86 s in Chromium with
  `-max_target_seqs 1000`, and 11 s instead of 16 s in Firefox with `-max_target_seqs 10`; one query
  against the 16S rRNA database took 5.0 s instead of 9.7 s in Firefox and 4.3 s instead of 6.9 s in
  Chromium, and blast_formatter (`-outfmt 0`) of its archive 1.3 s instead of 4.7 s in Firefox and
  1.0 s instead of 7.8 s in Chromium. With the database already read once, the 10-query search took
  about 12 s instead of 13 s in Firefox and about 22 s instead of 25 s in Chromium. The reports do
  not change.
