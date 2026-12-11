- blastn database searches, outfmt 1 to 4 with `-parse_deflines`: a database sequence whose own
  record gives NCBI BLAST+ no Bioseq, and whose Seq-align id a query of the batch holds, now gets
  the same rows as in NCBI BLAST+, written as that query's (LOSAT wrote another record's label and
  letters). Where NCBI BLAST+ aborts on such a section (the record is then both a query and a
  subject, exit 134), LOSAT now refuses it by name before the first report instead of writing it
  (line DBID-HLB).
