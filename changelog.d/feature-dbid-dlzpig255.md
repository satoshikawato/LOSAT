- `deltablast` where a domain hit that the query's PSSM keeps has an id whose lookup in the `-rpsdb` database fails on
  the id itself (such as `gnl|PIG|abc`): LOSAT now stops with that lookup's error and exit status 255, as NCBI BLAST+
  2.17.0 does, after the same output (the reports of the query batches before it, and with `-outfmt 11` the error
  archive). It stopped with exit status 1. Where the domain database also lacks its `.wcounts` or `.obsr` file, that
  file's error comes first now, as in NCBI BLAST+; and where the domain database is an alias file whose list of
  sequences is built when it is first used, its warning about an id of that list is no longer written a second time
  before that error.
