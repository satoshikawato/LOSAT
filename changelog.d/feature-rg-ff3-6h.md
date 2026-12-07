- `blast_formatter -archive`: a Seq-align subject with a local or SRA (`gnl|SRA|...`) Seq-id that neither the
  archive's request nor its database holds (a database rebuilt with fewer sequences than the search used) no longer
  stops the run. LOSAT writes what NCBI BLAST+ 2.17.0 writes, its "Sequence with id ... no longer exists in
  database ... alignment skipped" report, at `-outfmt` 0 to `5` and `13` to `18` (also `0 -html`), with NCBI's
  warning "Error pre-fetching sequence data" on standard error where it writes one, and `-sorthits` and
  `-sorthsps` sorts as NCBI's. Still refused: the tabular formats `6`, `7`, `10` and `20` of such an archive (NCBI
  BLAST+ follows a null pointer at the accession fields; LOSAT does not write the other tables yet), and
  `-show_gis` at `-outfmt` 0 to `4` where the description table prints the line of such a subject (NCBI BLAST+
  prints a GI that it never sets).
