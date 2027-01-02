- `blastp`, `psiblast` and `deltablast` against a part of a database (`-seqidlist`, `-taxids`, `-gilist` and the
  other lists) no longer get slower with more threads when the listed sequences lie far apart: a
  thread takes many of them at a time instead of one. The reports are the same.
