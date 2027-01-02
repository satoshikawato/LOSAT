- `-import_search_strategy` in `blastn`, `blastp`, `blastx`, `tblastn` and `tblastx` now runs a
  strategy whose subjects keep their own IDs, which NCBI BLAST+ and LOSAT write for a search with
  `-subject` and `-parse_deflines`. LOSAT refused such a file ("a subject Bioseq whose id is not the
  local id that NCBI's reader gives the subject in its place is not supported"). The report names
  each subject as NCBI BLAST+ does, with two exceptions. Of a subject named like NCBI's ID of a query
  (`Query_1`), without `-parse_deflines`, LOSAT shows that subject; NCBI BLAST+ shows the query in
  its place or stops. Two subjects whose IDs match without being the same (`gb|X|` and `gb|X.1|`) are
  two hits; NCBI BLAST+ can write them as one. Two subjects of one ID stay refused. The same holds
  for the library and LOSAT Web.
- `-import_search_strategy` in `blastp` and `blastx` without `-parse_deflines`: `sallseqid` and
  `sallacc` of a subject without a title and with an ID that NCBI gave it (`Subject_2`) are now that
  ID, as in NCBI BLAST+, not `unnamed`.
- `-import_search_strategy` no longer warns "Title ends with at least 50 valid amino acid
  characters" (or 20 nucleotide characters) of a subject that the strategy holds, as in NCBI BLAST+.
