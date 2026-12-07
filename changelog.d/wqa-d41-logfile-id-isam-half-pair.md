- `-logfile` naming an id index file of a database (string `.Xsi`/`.Xsd`, GI `.Xni`/`.Xnd`, trace id
  `.Xti`/`.Xtd`; a version 5 volume only its GI pair) is now refused only where NCBI BLAST+ 2.17.0
  would read the log as that index: the other file of its pair exists and the run looks that kind of
  id up (by `blastdbcmd -entry`/`-entry_batch`, an alias file's id list, or, for searches,
  `blastdbcheck` and `blast_formatter`, the ids that the volume's sequences hold). A name whose
  pair is absent on both sides, or of a kind the run does not look up, now runs as NCBI's.
- `makeblastdb` and `makeprofiledb`: `-logfile` naming the alias file of `-out` (or `index.alx`
  beside a `makeblastdb` database) is now refused with exit status 1, as the build reads it.
- `blastn -filtering_db`: a repeat filter database with one file of an id index pair missing no
  longer stops the search; the repeat search looks no subject id up, as NCBI's.
