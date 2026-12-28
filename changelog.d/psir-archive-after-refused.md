- LOSAT Web: where a run's tables (`-outfmt 6` and `7`) were refused and the run then wrote its BLAST archive (as with
  `-num_descriptions 3`, which makes two searches), the archive could hold warnings that belong to the refused tables
  (blastp and psiblast), and could lack the warnings of the queries after the one where the tables stopped (blastp,
  psiblast, blastn, tblastn and tblastx) and, with `-export_search_strategy`, the errors for replaced characters of those
  queries' titles (blastx too). It now has the messages of `-outfmt 11` alone.
