- `losat blast_formatter -archive` shows the sequence that NCBI BLAST+ 2.17.0 shows, where it refused
  before, for archives whose alignments name an accession alone (`pir|AB12|`) that several query or
  `-subject` sequences hold alike as a name only (`gb||AB12`, `prf||AB12`). This holds for the
  archive's first object in every output format. In a later object NCBI's choice can depend on
  memory addresses, also where several sequences hold the id itself; LOSAT refuses the archive there
  and names the case.
- `losat blast_formatter -archive` of a search against `-subject` sequences looks the sequences up in
  NCBI's order. So where several `-subject` sequences hold one id, also under another name or release,
  the reports (sorted ones, SAM and the organism report too) and the `-outfmt 11` archive show the
  sequence that NCBI shows; LOSAT refused such archives or showed another sequence before. An
  archive with a subject id that none of its sequences holds and that NCBI asks its servers for is
  now always refused, also where its row would be cut.
- The XML2 and JSON reports (`-outfmt` 13 to 16) of an archive of several objects follow NCBI across
  the objects: a query or hit whose id an earlier object already used shows that earlier sequence,
  and an id that NCBI can no longer tell apart is shown alone, without title or alignment. LOSAT
  refused many of these archives or wrote other bytes before. Two differences are
  left, both with a database. A later query whose id the database answered earlier is shown with its
  own title and letters, where NCBI shows the database's, unless a query location of the first object
  names that database sequence. And where the archive's hit list is cut, a later query whose id only
  the cut hits of such a sequence name is shown with the database's title and letters, where NCBI
  shows its own.
- Where the later of two `-subject` sequences that hold one id has no title of its own, LOSAT writes
  the rows that do not need that title and refuses the others, as NCBI warns about the id there; it
  refused them all before. In two rare cases it still makes the title without NCBI's warning.
- `-outfmt` 1 to 4 (query-anchored reports) show each sequence of a hit that names several. In
  `losat blast_formatter -archive` such a hit showed its first sequence's id and letters for all. In
  `blastn` and `blastp` with `-subject -parse_deflines`, records whose names match (`gb||LOCUSY`,
  `emb||LOCUSY`) and that NCBI takes for a query are one row now, as in NCBI's report; LOSAT wrote a
  row for each, in another order.
