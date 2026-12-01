- blastn `-db_soft_mask`: outfmt 0 (also with `-html`) and the query-anchored outfmt 2 and 4 now
  show a database sequence's masks as NCBI BLAST+ 2.17.0 shows them. NCBI keeps a sequence's masks
  under its first Seq-id and each alignment row reads them by its Seq-align id, so a sequence
  whose first Seq-id is not its Seq-align id (for example `gb|AB123456.1|gi|1234|`, which carries
  the GI 1234 as its Seq-align id, or several deflines) shows no subject mask. Such rows used to
  print the sequence's masks in lower case. blastp and blastx already did this.
