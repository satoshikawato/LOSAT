- `-subject` with `-parse_deflines` and `-outfmt 11`: the archive of two subject records whose ids NCBI BLAST+ 2.17.0
  takes for one sequence (one accession under two types, such as `emb||X` and `gb||X`, or a lower-case accession) is
  now written as NCBI writes it, with the earlier record in the later one's place (`blastp`, `blastn`, `blastx`,
  `tblastn`, `tblastx` and `psiblast`, every query batch). An accession without a version among subject records of
  that accession with versions is now written too, as the record of the highest version read before it, as NCBI
  writes it. LOSAT refused both by name (exit status 1). Still refused by name: the archive where NCBI's choice
  among such records is not decided by their ids (versions of one accession under two types of two id families,
  such as `gb|X.1|` and `tpg|X.2|`, before `gb|X|`).
- `blast_formatter` on NCBI's archives of such searches (one record listed in another's place, or an accession
  without a version listed as the record of its highest version) now gives NCBI's output: a subject id finds the
  record NCBI's scope chooses. LOSAT refused these archives (exit status 1).
