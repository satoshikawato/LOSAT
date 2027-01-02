- `psiblast -phi_pattern` (one round): hits after a record without letters stand under their own query, and that record gets a
  no-hit report (`Sequence contains no data`), in every format, `-db`/`-subject`, CLI, libraries and LOSAT Web (NCBI BLAST+
  2.17.0 writes them under that record). With `-parse_deflines`, such a record may have the same ID as another query (same or
  other case) or the ID of a database or `-subject` sequence: LOSAT searches the queries with letters and shows each hit as its
  own sequence. Without pattern statistics, `-outfmt 0` to `4` and `11` write a report for every query, where NCBI leaves out
  the report of the query with letters ([record](docs/product_decisions/PD-LOSAT-NCBI-DEFECTS.d/2790.md)).
