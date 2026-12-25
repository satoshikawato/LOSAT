- makeblastdb and makeprofiledb, over an existing database whose alias file names its volumes by
  names that the working directory also holds (files of another database there, which LOSAT
  keeps where NCBI BLAST+ 2.17.0 removes them, `PD-LOSAT-NCBI-DEFECTS` exception #2199-2): the
  run no longer reads those files after the removal, as NCBI BLAST+ finds them gone.
  makeprofiledb's new alias file and its line "Created protein BLAST (alias) database ... with N
  sequences" count the sequences of the new database only, and the metadata file (`.pjs`,
  `.njs`) of a new makeblastdb database of several volumes gives its own letters. makeblastdb
  `-input_type blastdb` with an input database whose volumes are those files now stops as NCBI
  BLAST+ does ("Unable to open input ... as BLAST db", exit status 2) instead of copying them.
  An old alias file that names a volume missing beside it but present in the working directory,
  where NCBI BLAST+ finds it, is now removed with the volumes beside it; before, LOSAT removed
  only the old LMDB files (makeprofiledb: and its RPS files up to the first missing volume), and
  the old alias file hid a new database of one volume (in makeblastdb, one built without
  `-gi_mask`).
