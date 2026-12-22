- `losat blast_formatter` now writes NCBI BLAST+ 2.17.0's bytes for archives whose alignments name an
  accession alone (`pir|AB12|`) that several query or `-subject` sequences hold alike as a name only
  (`gb||AB12`, `prf||AB12`, `emb||AB12`, also beside a `gb|AB12.1|`), in every output format; LOSAT
  refused them before. NCBI takes the last of them in the order it made its records of their ids
  (an accession with a version first), unless the one taken before is better; in the archive's
  first object that is the order of the sequences and their ids in the archive, which LOSAT now
  follows, also for queries given as locations whose lookups go to the `-subject` sequences; at
  `-outfmt 11` the archive of such queries holds the `-subject` sequences that NCBI's lookups find
  (where an earlier lookup found a sequence, that one first, and for an id looked up before the
  sequence found then), as NCBI writes them, also where a location's id names two `-subject`
  sequences that an earlier location tells apart, which LOSAT refused before. In the other
  output formats a query location whose id several `-subject` sequences hold now takes the one
  that NCBI's prefetch of the alignments found before, as NCBI does, where LOSAT refused it
  before, and the rows show that sequence for the ids that the prefetch or a location looked up
  (a run where NCBI's lookups of other ids could find another is still refused). In a
  later object of the archive NCBI's records come from memory that the object before freed, so its
  choice follows memory addresses: LOSAT refuses such an archive with that case named. Where two
  `-subject` sequences that are not equal hold one id, LOSAT now takes the one given first, as
  NCBI does, where it refused before, also where another sequence holds the id's
  accession.version under another name or release, for query locations and for `-outfmt 11` (a
  row of a run of query locations then shows the sequence that a location found, as before, and a
  row's id of a run of query sequences that another sequence holds so is still refused); where
  the later one has no title of its
  own, it refuses that one's title where a row needs it (at `-outfmt 13` to `16`, also a row of a
  later archive object), as NCBI then warns about the id, and writes the rows that do not need
  it. As before, it makes that title without NCBI's warning where a query location holds the id
  or NCBI's prefetch stops early, and it refuses an `-outfmt 7` header (`BL2SEQ_LEGACY=1`) that
  looks the id up.
