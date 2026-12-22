- psiblast now writes NCBI BLAST+'s warning of a UTF8String title (803.10) where its report's
  prefetch reads that title, as blastp does: when another database sequence holds a reported
  subject's Seq-id and has a UTF8String title, the warning comes once, before the rows of the first
  query and round whose prefetch reads it. psiblast used to write none for such a query, or wrote
  it at a later query or round. With `PRE_FETCH_SEQS_LIMIT=0` it still writes none.
- A library call that writes the BLAST archive (`-outfmt 11`) after another format of the same
  search now keeps the archive's own UTF8String warning where a call of the archive alone writes
  it, in every search program; the archive lost it where the other format's reads had written the
  warning at an earlier query.
