- `losat blast_formatter` writes NCBI BLAST+ 2.17.0's bytes, where it refused before, for archives
  whose alignments name an accession alone (`pir|AB12|`) that several query or `-subject` sequences
  hold alike as a name only (`gb||AB12`, `prf||AB12`, `emb||AB12`, also beside a `gb|AB12.1|`): in
  the archive's first object it takes the one that NCBI takes, in every output format, and so it
  does in a later object of the XML2 and JSON reports (`-outfmt` 13 to 16) where those sequences
  are the first object's. Elsewhere in a later object NCBI's choice follows the memory addresses of
  records that the object before freed: LOSAT refuses such an archive with that case named (in the
  XML2 and JSON reports of a `-subject` search only where a length that depends on the choice is
  written).
- `losat blast_formatter -archive` of a search against `-subject` sequences without a database looks
  the sequences up as NCBI BLAST+ 2.17.0 does, object by object: NCBI's prefetch first, then for
  each query its location and the ids of its rows, each among the sequences found before first, in
  the order in which NCBI's report reads the alignments (also where `-sorthits` or `-sorthsps`
  sorts them, and in SAM's order by query start), also for rows that read only the letters of an
  alignment (such as `sseq` or `pident`). So
  where several `-subject` sequences hold one id, also under another name or release of its
  accession.version, the query locations, the rows and the `-outfmt 11` archive show the sequence
  that NCBI shows, where LOSAT refused such archives or showed another sequence before; the organism
  report (`-outfmt 18`) follows NCBI's lookups too, also where NCBI skips an id that matches the one
  before it.
- The XML2 and JSON reports (`-outfmt` 13 to 16) of an archive of several objects of a `-subject`
  search, which NCBI formats in one scope with the `-subject` sequences added again for each object,
  are now written as NCBI writes them, for query sequences and query locations alike: a hit or query
  location that no earlier lookup found is shown by its id alone with HSPs without alignment; a
  query's report that NCBI writes later (after the next object began, after an object that reports
  a search error, or at the end) shows the sequence that the scope binds then, also a later
  object's query sequence; a hit on an earlier object's query sequence shows that sequence; and so
  also with `PRE_FETCH_SEQS_LIMIT=0`. LOSAT refused these archives or wrote other bytes before. It
  still refuses them where NCBI's bytes depend on memory addresses, or where a later object's id
  that both copies of the `-subject` sequences hold is read other than as its hit.
- Where the later of two `-subject` sequences that hold one id has no title of its own, LOSAT
  refuses its title where a row needs it, as NCBI then warns about the id (also at `-outfmt` 13 to
  16 in a later archive object), and writes the rows that do not need it; it refused them all
  before. It still makes that title without NCBI's warning where a query location holds the id or
  NCBI's prefetch stops early, and refuses an `-outfmt 7` header (`BL2SEQ_LEGACY=1`) that looks the
  id up.
