- `-import_search_strategy` in `blastn`, `blastp`, `blastx`, `tblastn` and `tblastx` now runs a
  strategy whose subjects keep their own IDs, which NCBI BLAST+ and LOSAT write for a search with
  `-subject` and `-parse_deflines`. LOSAT refused such a file ("a subject Bioseq whose id is not the
  local id that NCBI's reader gives the subject in its place is not supported"). The report names
  each subject as NCBI BLAST+ does. The same holds for the library and LOSAT Web.
