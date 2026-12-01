- `-subject` with `-parse_deflines`: a subject whose `pir` or `prf` accession (with no name and no
  version, in any letter case) is the name of a query that has nothing else (`pir|X|` and a query
  `pir||X` or `gb||X`) is now refused with the message for a query and a subject of one id, in
  every program and output format. NCBI BLAST+ 2.17.0 takes the query for such a subject: its
  reports show the query's id, title, length or letters in the subject's place, or `blastx`,
  `tblastn` and `tblastx` stop with an error, where LOSAT wrote the subject's own report.
- With `-db` and `-parse_deflines`, a query `sp||X` or `tr||X` is no longer refused for a database
  sequence `pir|X|` or `prf|X|`; LOSAT now writes the report NCBI BLAST+ 2.17.0 writes.
