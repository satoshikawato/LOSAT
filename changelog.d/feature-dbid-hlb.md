- blastp and psiblast database searches with prefetch off (`PRE_FETCH_SEQS_LIMIT`) and two or
  more query batches in one call (psiblast's first round, blastp with `BATCH_SIZE=1`): where a
  subject's record differs between the batches (another sequence's Bioseq for its Seq-align id in
  some batches only), outfmt 0 to 4 (with or without `-html`) now give NCBI BLAST+'s output, each
  batch's record with its letters and lengths, instead of refusing; the other formats still refuse
  those subjects (line DBID hlb).
- blastp and psiblast outfmt 1 to 4 with `-parse_deflines`, where the query holds the Seq-align id
  of a database sequence whose own record gives NCBI BLAST+ no Bioseq: that sequence's rows are now
  written as the query's, as NCBI BLAST+ writes them (LOSAT wrote another record's label and
  letters); where NCBI BLAST+ aborts on such a section (the record is then both a query and a
  subject, exit 134), LOSAT now refuses it before the first report instead of writing it (line
  DBID hlb).
