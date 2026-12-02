- TBLASTN and TBLASTX `-db` searches of several databases that hold sequences with the same id (for example
  assemblies whose contigs are all named `contig_1`, made with `makeblastdb -parse_seqids`) now write NCBI BLAST+'s
  output, the pairwise report as well as the tables, where the sequence NCBI BLAST+ shows for a subject has other
  letters or another length, with pident, nident and mismatch as NCBI BLAST+ counts them; LOSAT refused these
  searches before. LOSAT still refuses a search where an alignment passes the end of the sequence that NCBI BLAST+
  shows.
- A table whose only subject field is `slen` now gives each copy of a subject the length that NCBI BLAST+'s lookup of
  that copy gives, also in a batch whose prefetch `PRE_FETCH_SEQS_LIMIT` turns off (after a batch that prefetched,
  where every sequence that holds that id has one length), where LOSAT refused before.
