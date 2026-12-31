- Rust library (`losat::api`): `run_batches` can give the columns of `-outfmt 6` that `HspRecord`
  does not hold, such as titles, taxonomy names, coverage (`qcovs`) and BTOP. The caller names
  them with `Batches::with_columns(Columns::parse(["stitle", "qcovs"])?)` and takes the values of
  each batch with `Batches::take_columns`; a value is that of the same column of the command
  line's table, also where a title holds a tab or bytes that are not UTF-8.
  `HspRecord::percent_positives` is `ppos`. A call that asks for no columns is unchanged.
