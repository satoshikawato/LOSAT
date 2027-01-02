- `makeblastdb -in 'a"b c"' -logfile 'b c'` no longer writes its log into the input `b c`. The check that refuses a
  `-logfile` that is also an input now takes the names of `-in` as the build does (and as NCBI BLAST+ does): a double
  quote ends the name before it, and a tab is part of a name. It also no longer refuses a log named `ab c` there, which
  is no input.
