- `losat blast_formatter -outfmt 11` now also writes archives whose queries are locations with a
  local or general id (`lcl|`, `gnl|`) that the archive's database holds: each query is written
  as NCBI BLAST+ 2.17.0 writes it, as the database's record of the sequence (its ids, title,
  definition lines and taxids, and its letters where the sequence is short), byte for byte in
  ASN.1 text, binary and XML. Before, such an archive was refused.
- `losat blast_formatter -outfmt 6`, `10` and `20` now also write archives whose queries are
  locations with a local id that neither the archive's database nor its `-subject` sequences
  hold, as NCBI BLAST+ 2.17.0 writes them: rows without the query's sequence, and NCBI BLAST+'s
  error with exit status 255 for the fields that NCBI BLAST+ cannot write without it. Before,
  such an archive was refused. Still refused by name, where NCBI BLAST+ follows a null pointer:
  the fields `qcovs` (and `qcovus` of a BLASTN search) and the query frame of a translated
  alignment on the query's minus strand.
- `losat blast_formatter -outfmt 6`, `7`, `10` and `20` now also write archives whose queries
  are two or more locations of one sequence (such as two intervals of one id that the database
  or a `-subject` sequence holds, or, in `6`, `10` and `20`, that no place holds), as NCBI
  BLAST+ 2.17.0 writes them: the rows of each are those of that one sequence. Before, such an
  archive was refused.
- `losat blast_formatter -outfmt 6`, `7`, `10` and `20` now also write archives whose queries are
  locations on a database where a Seq-align's query id is another id than its query location's
  (another version of its accession, its accession without a version, another location's id),
  as NCBI BLAST+ 2.17.0 writes them: each row shows the sequence that NCBI BLAST+ gives for its
  query id at that row (with the taxonomy database's messages of its load there), and each
  query's header (outfmt 7) the sequence that NCBI BLAST+ gives
  for its location's id when it writes that query (with an id without a version, the latest
  version loaded before it: by a subject, an earlier query or a row). This also holds where two
  sequences of a database list hold that id (one accession in two databases), in any order of the
  Seq-aligns, with the prefetch of the subjects on or off. Before, such an archive was refused.
- `losat blast_formatter` writes the taxonomy database's messages (a damaged `taxdb.bti` or
  `taxdb.btd`) as NCBI BLAST+ 2.17.0's blast_formatter writes them, without a `[blast_formatter]`
  prefix, and in the tabular formats where NCBI BLAST+ opens the database: at the first load of
  a sequence with a taxid (the subjects' prefetch, a query, a row's query, or a row's subject
  that the prefetch does not load) where it comes before the first row that looks a taxonomy
  name up. Before, the messages of opening always came before that row.
- `losat blast_formatter -outfmt 0` to `4` (with or without `-html`), `6`, `7`, `10` and `20` now
  also write archives on a database whose subjects have taxids where the prefetch does not load
  them (`PRE_FETCH_SEQS_LIMIT=0`, or Seq-aligns that NCBI BLAST+'s prefetch cannot read) and the
  taxonomy database writes a message: as NCBI BLAST+ 2.17.0, each message where the report loads
  its subject (in `6`, `7`, `10` and `20` at the row; in `0` to `4` before the subject's
  description line, or before its alignment where the description lines do not show it). Before,
  such an archive was refused.
- `losat blast_formatter -outfmt 6`, `7`, `10` and `20`, and for archives of query sequences also
  `-outfmt 0` to `4` (with or without `-html`), now also write archives of `-subject` sequences
  where one sequence has a local id among other ids (or several local ids), as NCBI BLAST+ 2.17.0
  writes them. Before, such an archive was refused.
- `losat blast_formatter -outfmt 11` now also writes archives whose query locations on a database
  include an accession without a version after a location of a later version of it (such as
  `AB000011.2` and then `AB000011`), as NCBI BLAST+ 2.17.0 writes them. Before, such an archive
  was refused.
- `losat blast_formatter -outfmt 6`, `7`, `10` and `20` now refuse an archive whose `qseqid` or
  `sseqid`, or the `sallseqid` of a subject that is not a database sequence, would show a GenBank,
  EMBL or DDBJ id when the run also meets an id of the same accession prefix, digit count and
  version under another of these three types (such as `gb|AB000011.1|` in the archive and
  `emb|AB000014.1|` in its database, or as two `-subject` sequences), unless LOSAT can show that
  NCBI BLAST+ 2.17.0 meets an id of the shown type first (the prefetched subjects' ids or the
  first query location). NCBI BLAST+ prints the type of the first such id it meets, which can
  differ from the definition line's or the sequence's own; before, LOSAT printed that own type
  there.
- `losat blast_formatter -outfmt 6`, `7`, `10` and `20` of an archive with more than one object
  now give the rows and headers of a later object the database sequences that the loads of the
  earlier objects left for an id, as NCBI BLAST+ 2.17.0 does (an accession that two sequences of
  the database list hold, a version that an earlier object loaded). Where LOSAT cannot tell
  which sequence NCBI BLAST+ gives, because the run has loaded more than 1000 sequences of that
  database and NCBI BLAST+ may have dropped the first ones from its map, it refuses the archive,
  naming the case. Before, the later object read the database as if no earlier object had.
