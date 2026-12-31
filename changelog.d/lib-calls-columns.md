- Rust library (`losat::api`): `run_batches` can give the columns of `-outfmt 6` that `HspRecord`
  does not hold, such as titles, taxonomy names, coverage (`qcovs`) and BTOP. The caller names
  them with `Batches::with_columns(Columns::parse(["stitle", "qcovs"])?)` and takes the values of
  each batch with `Batches::take_columns`; a value is that of the same column of the command
  line's table, byte for byte.
  `HspRecord::percent_positives` is `ppos`.
- Rust library and Python (`pylosat`): TBLASTN against a database in which two sequences share an id
  gives the same identities and mismatches in its records whatever report the call writes. They were
  other counts beside a report without them, such as `-outfmt 5` or `6 qseqid evalue`. The reports do
  not change.
