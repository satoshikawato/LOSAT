- psiblast database searches of two or more queries with XML2 or JSON output (outfmt 13 to
  16), where a subject's Seq-align id finds another database sequence's record when some
  queries' reports are made but not others', also with the default settings: such runs now
  stop before they write any report, with LOSAT's named reason (the reports of some query
  batches only write that sequence's record), instead of a LOSAT internal error after part of
  the output. The record is now checked for the report that NCBI BLAST+ makes with it: these
  reports are made at the next query's arrival or at the end of the run, not at their own
  query's arrival (line DBID hlb).
