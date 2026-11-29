- psiblast `-db` with parsed Seq-ids: where one query's PSSM reads two hits by Seq-align ids that
  other database sequences hold, and both of those sequences hold one more Seq-id, a later read of
  that Seq-id now takes the letters of the sequence read last, as NCBI BLAST+ 2.17.0 does with the
  prefetch off (`PRE_FETCH_SEQS_LIMIT=1`). LOSAT refused such a run.
- psiblast through the library or LOSAT Web with more than one output format, and BLASTN's SAM
  output (`-outfmt 17`), where LOSAT does not know whether NCBI BLAST+ keeps one scope for the run
  or one for each batch of queries: a database
  load that only one of the two would make no longer counts as sure for the reads after it, so a
  later read of a Seq-id that the load registers is refused where the two could give different
  sequences; LOSAT took one of them.
- TBLASTX `-db` with parsed Seq-ids and more than one query batch (`BATCH_SIZE`): where two
  database sequences that one batch loads both hold a Seq-id, a later batch's reports (the tables
  of outfmt 6 and 7, and the pairwise reports of outfmt 0 to 4) now read the sequence that NCBI
  BLAST+ 2.17.0 registered last for that Seq-id in the batch before, with one or several queries
  in a batch and the prefetch on or off, as BLASTN already does. LOSAT refused such a run, since
  TBLASTX writes each batch's reports before it searches the next.
