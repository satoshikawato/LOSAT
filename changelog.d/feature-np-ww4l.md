- LOSAT Web searches a database made with GI-indexed masks (`makeblastdb -gi_mask`) with those masks, as
  its command line does: in a folder you choose, after "Use as Database" on the makeblastdb tab
  (`-out db`, `-out dbs/db`, `-out ../db`), and with the mask files in a folder above the database.
  Before, `-db_soft_mask` or `-db_hard_mask` with such a mask failed with "Could not open gi-mask index
  files." The run's command puts those folders on `BLASTDB` (`BLASTDB=dbs losat blastn …`), as it did
  for taxonomy files, which are now also found in the folders above the database. A GI mask named with
  `..` that the command would find there is refused before Run, with the file it names.
