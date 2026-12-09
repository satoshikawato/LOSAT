- blastn database searches, outfmt 1 to 4 with `-parse_deflines`, where the query holds the
  Seq-align id of a database sequence whose own record gives NCBI BLAST+ no Bioseq: that
  sequence's rows are now written as the query's, as NCBI BLAST+ writes them (LOSAT wrote another
  record's label and letters); where NCBI BLAST+ aborts on such a section (the record is then both
  a query and a subject, exit 134), LOSAT now refuses it before the first report instead of
  writing it (line DBID-HLB).
