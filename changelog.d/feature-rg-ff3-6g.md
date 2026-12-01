- The search programs (`blastn`, `blastp`, `blastx`, `tblastn`, `tblastx`, `psiblast` and
  `deltablast`) with `-parse_deflines` now print a GenBank, EMBL or DDBJ Seq-id in the tabular
  formats 6, 7 and 10 (`qseqid`, `sseqid`, and `sallseqid` of a `-subject` sequence) with the type
  that NCBI BLAST+ 2.17.0 prints when the same accession appears under two of these types in one
  run (for example a `gb|` query and an `emb|` database sequence): the type met first in the run,
  as long as a loaded sequence still holds it, across query batches, threads, psiblast rounds and
  with or without the subject prefetch. Before, each id printed with its own type.
