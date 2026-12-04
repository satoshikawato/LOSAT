- `losat blast_formatter -outfmt 0` to `4` (the pairwise and query-anchored reports) now also
  write archives whose queries a `-parse_deflines` search kept as locations, reading each query
  from the archive's database or its `-subject` sequences, byte for byte as NCBI BLAST+ 2.17.0
  writes them; before, every such archive was refused. Rows whose query id names another
  sequence than their query block's are shown as NCBI BLAST+ shows them, also in the
  query-anchored reports, where NCBI BLAST+ merges the rows of several sequences (and stops with
  its error where its merge does). A query location of a local or SRA Seq-id (`gnl|SRA|...`)
  that no place holds gets NCBI BLAST+'s error and exit status, after the queries before it and
  (psiblast) its round's heading; in the tabular formats such an SRA Seq-id now gets NCBI
  BLAST+'s rows, as a local one did.
- The refusal of a Seq-id of an archive (a subject's or a row's query id) that the archive's
  database does not hold now names that Seq-id and says what NCBI BLAST+ does then: it asks
  NCBI's servers for the sequence, and for a subject with a local or SRA Seq-id it asks no
  server and finds no sequence.
