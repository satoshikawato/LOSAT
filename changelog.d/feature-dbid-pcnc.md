- `-db` searches of several query batches (`BATCH_SIZE`) over databases built with `-parse_seqids` and a taxonomy
  database that writes texts at its lookups: where NCBI BLAST+ 2.17.0 gives another sequence for a reported sequence's
  id (the holder), LOSAT now asks what the run's taxonomy database writes at the lookups of the batches before and at
  the prefetch of the sequence's own batch, and writes NCBI's bytes where the loads of the two sequences write the same
  texts and leave the same lookups behind. LOSAT refused those cases. Measured on 1,404 saved NCBI BLAST+ 2.17.0
  cases against dev: 24 `blastn`, 24 `blastx` and 54 `psiblast -num_iterations 2` cases that LOSAT refused now write
  NCBI's bytes, with no case that was answered lost and no new difference. The same holds for a `blastp` search whose
  taxonomy database writes the texts of opening (a wrong magic number of `taxdb.bti`) for both sequences.
- Still refused, naming the taxonomy database's texts: a holder whose load writes other texts than the sequence's, or
  whose lookup of a tax id reads a record of an empty `taxdb.btd` (NCBI maps the file as a null pointer and crashes),
  also where only LOSAT's own load of the sequence reads one. A tax id outside the index, an empty record or the
  last entry of `taxdb.bti` reads no record and is answered.
