- `losat blast_formatter -outfmt 0` to `4` (the pairwise and query-anchored reports) now also
  write archives whose queries a `-parse_deflines` search kept as locations, reading each query
  from the archive's database or its `-subject` sequences, byte for byte as NCBI BLAST+ 2.17.0
  writes them; before, every such archive was refused. Rows whose query id names another
  sequence than their query block's are shown as NCBI BLAST+ shows them, also in the
  query-anchored reports, where NCBI BLAST+ merges the rows of several sequences (and stops with
  its error where its merge does). A query location of a local id that no place holds gets NCBI
  BLAST+'s error and exit status, after the queries before it and (psiblast) its round's
  heading.
- The refusal of a Seq-id of an archive (a subject's, a query location's or a row's query id)
  that the archive's database does not hold now names that Seq-id and says what NCBI BLAST+
  does then: it asks NCBI's servers for the sequence, and for a local Seq-id it asks no server
  and finds no sequence.
