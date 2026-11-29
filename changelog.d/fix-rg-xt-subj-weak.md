- `-subject` with `-parse_deflines`: a subject whose `pir` or `prf` accession (alone, in any letter
  case) is a query's name (`pir|X|` and a query `pir||X`, or `gb||X`) is refused with the message
  for a query and a subject of one id, in every program and output format. NCBI BLAST+ 2.17.0
  takes the query for such a subject: it shows the query's id, title and length in the subject's
  place, or `blastx` and `tblastn` stop with an error; LOSAT wrote the subject's own report.
