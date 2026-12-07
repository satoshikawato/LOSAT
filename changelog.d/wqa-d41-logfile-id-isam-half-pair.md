- `-logfile` naming an id index file of a database (the string index `.Xsi`/`.Xsd`, the GI index
  `.Xni`/`.Xnd`, the trace id index `.Xti`/`.Xtd`; a version 5 volume only its GI pair) is now
  refused where NCBI BLAST+ 2.17.0 would read the log as that index: the other file of the pair
  exists and the run looks that kind of id up (`blastdbcmd -entry` and `-entry_batch` for the ids
  they name, an id list of an alias file, and for searches, `blastdbcheck` and `blast_formatter`
  the kinds of id that the volume's sequences hold). NCBI crashes or reads the log's bytes there,
  and LOSAT let some of these names through (a log that is one file of such a half pair). A name whose
  pair is absent on both sides, or of a kind that the run does not look up (a natural version 4
  database with no trace id index, a `-entry` of another kind of id), is no longer refused and runs
  as NCBI's. `blastdbcmd -entry` and `-entry_batch` no longer open a volume's header and sequence
  files where the volume has no id index for the kinds it asks, so a `-logfile` naming such a file
  is not refused for them.
- `makeblastdb` and `makeprofiledb`: `-logfile` naming the alias file of `-out`, `index.alx` of its
  folder, or an alias file or volume that these name, is now refused with exit status 1, as the
  build looks these files up (and reads them) before it writes its database.
- `blastn -filtering_db`: the repeat search of the filter database looks up no id index, as NCBI's
  does (it opens no `.Xsi`, `.Xsd`, `.Xni`, `.Xnd`, `.Xti` or `.Xtd` file of it), so a `-logfile`
  naming one of these files of that database is not refused for it, and a filter database with one
  file of a pair missing still runs.
