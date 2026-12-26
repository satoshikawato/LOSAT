- makeblastdb and makeprofiledb, over an existing database whose alias file names a volume that
  is neither beside the alias file nor in the working directory, while a folder of `BLASTDB` (or
  of the registry's `[BLAST] BLASTDB`) holds files of that name from another database: the old
  database's alias file and its other volumes are now removed, so the build ends with exit status
  0 and the new database opens, whatever its number of volumes; before, LOSAT removed only the
  old LMDB files (makeprofiledb: and its RPS files), and the old alias file hid a new database of
  one volume (makeblastdb ended with exit status 2). The files found along `BLASTDB` are kept,
  where NCBI BLAST+ 2.17.0 removes them (`PD-LOSAT-NCBI-DEFECTS` exception #2342,
  [record](docs/product_decisions/PD-LOSAT-NCBI-DEFECTS.d/2342.md)).
- The search programs and blastdbcmd, over alias files that name each other through the search
  path where one of them lies beside the alias file that names it: LOSAT now ends with
  NCBI's error, "Illegal configuration: DB alias files are mutually recursive." (exit status 2),
  as NCBI BLAST+ 2.17.0 does; before, it refused them (exit status 1). Alias files that name each
  other only through the search path, on which NCBI recurses without end, are still refused.
  makeblastdb and makeprofiledb, replacing a database whose old alias file leads into such a cycle
  through the search path: where one alias file of the cycle lies beside the alias file that names
  it, the build goes on as NCBI's does, as before; where they name each other only through the
  search path, the build now stops before it removes or writes anything.
