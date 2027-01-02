- `makeblastdb -in 'a"b c"' -logfile 'b c'` no longer writes its log into the input `b c`. The check that refuses a
  `-logfile` that is also an input now takes the names of `-in` and `-mask_data` as the build does (and as NCBI BLAST+
  does): a double quote ends the name before it, a tab is part of a name, `-` is the standard input only as the first
  name, and a space beside a comma of `-mask_data` is part of a name. It also no longer refuses a log that is no input,
  as `ab c` in the example.
  For `windowmasker -mk_counts` the check now takes `-` for the file of that name, which the counts read, and no
  longer for the standard input.
