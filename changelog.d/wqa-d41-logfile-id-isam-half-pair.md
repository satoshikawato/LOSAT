- `-logfile` naming an id index file of a database (the string index `.Xsi`/`.Xsd`, the GI index
  `.Xni`/`.Xnd`, the trace id index `.Xti`/`.Xtd`; on a version 5 volume only its GI pair, and its
  trace id pair for an alias `TILIST`) is now refused where NCBI BLAST+ 2.17.0 would read the log as
  that index: the other file of the pair exists and the run looks that kind of id up (`blastdbcmd
  -entry` and `-entry_batch` for the ids they name, a bare number as a GI and, where no GI index of
  the database finds it, as a string id; an id list, whether an option's or an alias file's; and for
  searches, `blastdbcheck` and `blast_formatter` the kinds of id that the volume's sequences hold).
  NCBI crashes or reads the log's bytes there, and LOSAT let some of these names through (a log that
  is one file of such a half pair). A name whose pair is absent on both sides, or of a kind that the
  run does not look up (a natural version 4 database with no trace id index, a `-entry` of another
  kind of id), is no longer refused and runs as NCBI's. A `-logfile` naming a volume's header or
  sequence file is no longer refused for `blastdbcmd -entry` and `-entry_batch` where the volume has
  no id index for the kinds of id they ask, as the run does not open these files there.
- `makeblastdb` and `makeprofiledb`: `-logfile` naming the alias file of `-out`, `index.alx` of its
  folder, or an alias file or volume that these name, is now refused with exit status 1, as NCBI
  BLAST+ 2.17.0's build looks these files up (and reads them) before it writes its database (LOSAT's
  makeblastdb and makeprofiledb do too). For a relative `-out` these are the files in the current
  folder for makeblastdb and along the database search path for makeprofiledb, where NCBI BLAST+
  2.17.0's programs look for them (in a current folder of 4095 bytes or more, which NCBI BLAST+
  cannot read, makeblastdb's too are looked for along the search path).
- `blastn -filtering_db`: the repeat search of the filter database looks up no id index, as NCBI's
  does (it opens no `.Xsi`, `.Xsd`, `.Xni`, `.Xnd`, `.Xti` or `.Xtd` file of it), so a `-logfile`
  naming one of these files of that database is not refused for it, and a filter database with one
  file of a pair missing still runs. The exception, as in NCBI, is an id list of the filter
  database's alias files (`GILIST`, `TILIST`, `SEQIDLIST`): opening the database maps the list to
  its sequences through the id index of its kind, so a `-logfile` naming a file of such a pair is
  refused as for any run that looks that kind of id up.
