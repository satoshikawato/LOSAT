- Rust library, `pylosat` and LOSAT Web (several formats in one call): each format now has the report and
  messages of its own command line (`psiblast` and `deltablast`: not yet in every call).
  Before, in `tblastx` and `tblastn`, a later custom table with organism names
  (such as `-outfmt "6 qseqid sscinames"`) or organism report (`-outfmt 18`) could show `N/A` or miss names,
  even with a sound taxonomy database. With a damaged one, a later format (`blastn`, `blastp`, `blastx`,
  `tblastn`, `tblastx`, `rpsblast`, `rpstblastn`) could miss, repeat or show an extra warning. When the taxonomy
  database is damaged, a later format that LOSAT's command line refuses is now refused in such a call too;
  before, `blastx`, `tblastn` and `tblastx` could write it behind `-outfmt` 8, 11 or 12.
