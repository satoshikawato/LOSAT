- makeprofiledb: the existing database of a relative `-out` name is looked for along the
  database search path, as NCBI BLAST+ looks for it, and one found in the output's own folder
  (the working directory for `-out db`) is replaced as NCBI BLAST+ replaces it. Of one found only
  in a `BLASTDB` directory or the registry's `[BLAST] BLASTDB` directory, every file outside the
  output's folder is kept as it is; NCBI BLAST+ 2.17.0 removes its volume and alias files there
  (of a profile database the RPS files stay, and rpsblast then cannot open it). Its files in the
  output's folder (volumes that its alias file names there) are removed, as NCBI BLAST+ removes
  them, and "Deleted existing BLAST database with identical name." is printed only when a file
  was removed (`PD-LOSAT-NCBI-DEFECTS` exception #2082).
  In a working directory of 4095 bytes or more, which NCBI BLAST+ cannot read, the name is looked
  for as NCBI BLAST+ looks for it, in the directories of `BLASTDB` and of the registry's entry: a
  database found there in the output's folder (a name from the root, or `BLASTDB=.`) is removed,
  and the deletion message printed, as NCBI BLAST+ prints it.
  An existing database of the output name in a folder that holds a group alias file `index.alx`
  (also one whose alias file lists a database in such a folder), which LOSAT does not read, is not
  replaced: makeprofiledb ends with exit status 1 and makeblastdb with exit status 255 before any
  of its volume, LMDB or alias files is removed, and the message asks to remove it; for one found
  through `BLASTDB` or the registry's entry outside the output's folder, makeprofiledb's message
  adds that building under another name leaves it as it is.
