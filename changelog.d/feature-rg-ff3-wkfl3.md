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
  refused, now also where its row would be cut; without the prefetch the XML and JSON reports write
  it.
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
  refused them all before. In three rare cases it still makes the title without NCBI's warning.
- `losat blast_formatter -archive` ends as NCBI does, with exit status 255 and no report, where one
  sequence of the archive holds the same id twice (`lcl|q1` and `lcl|Q1`), and refuses it for ids
  such as `gb|AB000001.1|` and `emb|AB000001.1|`, on which NCBI ends too; it wrote a report.
- The XML and JSON reports (`-outfmt` 5, 13 to 16) of `losat blast_formatter` refuse a hit that
  they would write with an accession whose type (`gb`, `emb`, `dbj`) is not that of the archive's
  first one of its series and version, as the tabular ones do where they show the type (`sseqid`);
  the type that they wrote was not NCBI's.
- The SAM report (`-outfmt 17`) of `losat blast_formatter` reads a sequence's length and letters by
  the name that it writes, as NCBI does, where two sequences of the archive share that name.
