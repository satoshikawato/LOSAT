- LOSAT Web: Format Archive with an archive of this session from a search of a database (`-db`) reads that database, as the
  search did: it no longer fails with "the database ... cannot be opened here", and `-outfmt 6` fields that need the
  database (such as `sseq` and `sscinames`) are written. Where the search's command has `BLASTDB=` folders, its Command:
  line starts with them.
