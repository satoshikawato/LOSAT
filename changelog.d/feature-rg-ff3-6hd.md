- `blast_formatter -archive`: the "Sequence with id ... no longer exists in database...alignment skipped" line that
  NCBI BLAST+ 2.17.0 writes in place of an alignment it cannot show (`-outfmt 0`, also with `-html`) names that
  Seq-align's own id as the archive spells it, as NCBI's does: `NOWHERE` after `nowhere` (a local or SRA Seq-id that
  neither the request nor the database holds), `AB` among Seq-aligns of a database's `lcl|ab`, `900011` for
  `gi|900011` of a database sequence that is also `gb|AB000011.1|`, and `NM_000001` for `ref|NM_000001.1|` of a
  `-subject` or query sequence that is also `gb|AB000001.1|`, where LOSAT named the id of the subject's first Seq-align
  or the subject's own id. A separate hit of a subject that no Bioseq holds names its own id in its description line
  and in the query-anchored reports (`-outfmt` 1 to 4): `NOWHERE Unknown`.
