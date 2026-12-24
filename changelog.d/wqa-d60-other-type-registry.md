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
  A subject read builds that class for a sequence that the database holds, and for the query's own sequence or a
  `-subject` sequence only where the report reads binary definition lines that it holds (the description table, the
  alignments of `-outfmt 0`, those of `-outfmt` 1 to 4 only with `-html` for a hit whose row there has a local id
  (the id by which that view first reached its sequence; for a self-hit, the query's id; a self-hit that this view
  adds without keeping its rows apart, TBLASTX's and BLASTX's in a minus query frame (but for an HSP of length 0),
  has no row of its own there), the tabular `sall*` id, title and taxonomy fields, the XML, JSON and organism
  reports; not the prefetch nor SAM); a hit whose subject no sequence holds (a local or SRA id) builds none, as in
  NCBI BLAST+ 2.17.0.
