- makeblastdb and makeprofiledb, over an existing database whose alias file names a volume that
  is neither beside the alias file nor in the working directory, while a folder of `BLASTDB` (or
  of the registry's `[BLAST] BLASTDB`) holds files of that name from another database: the old
  database's alias file and its other volumes are now removed, so the build ends with exit status
  0 and the new database opens, whatever its number of volumes; before, LOSAT removed only the
  old LMDB files (makeprofiledb: and its RPS files), and the old alias file hid a new database of
  one volume (makeblastdb ended with exit status 2). The files found along `BLASTDB` are kept,
  where NCBI BLAST+ 2.17.0 removes them (`PD-LOSAT-NCBI-DEFECTS` exception #RESTART,
  [record](docs/product_decisions/PD-LOSAT-NCBI-DEFECTS.d/RESTART.md)).
