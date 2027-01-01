- Python (`pylosat`): `columns=` of `Search.run`, `Search.batches` and the same calls of a `Session`
  chooses the columns of the HSP table, and adds the 27 fields of `-outfmt 6` that it did not have:
  the titles (`stitle`, `salltitles`), the taxonomy (`staxid`, `ssciname` and the others), the query
  coverages (`qcovs`, `qcovhsp`, `qcovus`), `btop`, `frames`, `ppos` and the other forms of the ids.
  Text is that of the command line's table, `N/A` is null in the number columns, and `ppos` is not
  rounded. The table has the columns in the order asked, and always `index`, `q_idx`, `s_idx`, `rank`, `round` and `occurrence`, so
  `queries()`, `subjects()`, `rounds()` and the spans of the reports work with any choice. All of the
  27 but `ppos` need a call without `outfmt`. `hsp["stitle"]` gives the value of one row. Without
  `columns=` the table is the same as before.
