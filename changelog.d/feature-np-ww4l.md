- LOSAT Web searches a database made with GI-indexed masks (`makeblastdb -gi_mask`) with those masks, as
  its command line does: in a folder you choose, after "Use as Database" on the makeblastdb tab
  (`-out db`, `-out dbs/db`, `-out ../db`), with the mask files in a folder above the database, and
  with a mask that the alias names with `..` (`MASKLIST gm1 ../gm2`). Before, `-db_soft_mask` or
  `-db_hard_mask` with such a mask failed with "Could not open gi-mask index files." The run's command
  puts those folders on `BLASTDB` (`BLASTDB=dbs losat blastn …`), as it did for taxonomy files, which
  are now also found in the folders above the database, and the search runs with that same `BLASTDB`,
  so it also finds what its command finds there, such as the database that an alias's `DBLIST` names
  in the folder that holds `taxdb.bti`. Taxonomy files in a folder whose name has a `:` are no longer
  read, because the command's `BLASTDB` cannot name that folder. The run's details name the folder to
  run that command in.
