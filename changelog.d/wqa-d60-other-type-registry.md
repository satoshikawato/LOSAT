- makeblastdb, blast_formatter and the searches that read a strategy or a PSSM (`-import_search_strategy`, `-in_pssm`):
  an ASN.1 value of another type (`:Name` in text, and its binary and XML forms), which LOSAT refused, is now read or
  rejected as NCBI BLAST+ 2.17.0 does, by the classes that NCBI's process has built at that point: those of the
  program's start and of the entries or archives read before, and in blast_formatter those that formatting each
  archive built, which depend on the kind of its queries (a Bioseq-set, a PSSM or a Seq-loc-list), the output format,
  the hits, and whether a subject was read from the database (`PRE_FETCH_SEQS_LIMIT`, the tabular fields).
