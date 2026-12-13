- `blast_formatter -archive`: Seq-aligns of a subject that no Bioseq holds (a local or SRA Seq-id that neither the
  request nor the database holds) next to other Seq-aligns are written as NCBI BLAST+ 2.17.0 writes them: the
  "Sequence with id ... no longer exists in database...alignment skipped" line names that Seq-align's own id as the
  archive spells it (for example `NOWHERE` after `nowhere`) at `-outfmt 0` and `0 -html`, and
  the description lines and the query-anchored reports (`-outfmt` 1 to 4) name each such hit's own id
  (`NOWHERE Unknown`). With `-html` and a formatter registry whose read fails, the line in place of each alignment
  names that Seq-align's own id (`900011` for `gi|900011`, not `AB000011` of the same sequence).
