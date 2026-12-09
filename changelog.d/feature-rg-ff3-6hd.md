- `blast_formatter -archive`: Seq-aligns of a subject that no Bioseq holds (a local or SRA Seq-id that neither the
  request nor the database holds) next to other Seq-aligns are written as NCBI BLAST+ 2.17.0 writes them: the
  "Sequence with id ... no longer exists in database...alignment skipped" line names that Seq-align's own id (for
  example `NOWHERE` after `nowhere`), and such a skipped Seq-align no longer makes LOSAT repeat the heading of the
  subject shown before it (`-outfmt` 0, `0 -html`, `-sorthits`, `-sorthsps`); the description lines and the
  query-anchored reports (`-outfmt` 1 to 4) name each such hit's own id.
