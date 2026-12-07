- `blast_formatter -archive`: a Seq-align subject with a local or SRA (`gnl|SRA|...`) Seq-id that neither the
  archive's request nor its database holds (a database rebuilt with fewer sequences than the search used) no longer
  stops the run. LOSAT writes what NCBI BLAST+ 2.17.0 writes, its "Sequence with id ... no longer exists in
  database ... alignment skipped" report, at `-outfmt 0` to `5` and `13` to `18` (also `0 -html`); the tabular
  formats `6`, `7`, `10` and `20` of such an archive stay refused, where NCBI BLAST+ follows a null pointer.
