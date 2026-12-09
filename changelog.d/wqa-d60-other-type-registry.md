- makeblastdb, blast_formatter and the searches that read a strategy or a PSSM (`-import_search_strategy`, `-in_pssm`):
  an ASN.1 value of another type (`:Name` in text, and its binary and XML forms), which LOSAT refused, is now read or
  rejected as NCBI BLAST+ 2.17.0 does, by the classes that NCBI's process has built at that point: those of the
  program's start and of the entries or archives read before, and in blast_formatter those that formatting each
  archive built, which depend on the kind of its queries (a Bioseq-set, a PSSM or a Seq-loc-list), the output format,
  the hits, whether a subject was read from the database (`PRE_FETCH_SEQS_LIMIT`, the tabular fields, and in the
  pairwise reports `-num_alignments` and `-num_descriptions`, which counts only where NCBI BLAST+ writes the
  description table: not for a blastn search with a match reward and mismatch penalty of 0, nor for a query whose
  first alignment is global), whether the pairwise reports show an alignment (none with `-num_alignments 0`) and
  SAM (`-outfmt 17`) writes one, and, for the `-outfmt 11` archive of a PSI-BLAST search, whether it is written
  from the PSSM that the results hold.
  A subject read builds that class only for a sequence that the database holds: a hit whose subject the database
  does not hold (a local or SRA id) or that is the query's own sequence builds none, as in NCBI BLAST+ 2.17.0.
