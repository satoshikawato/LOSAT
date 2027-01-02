- Rust library, `pylosat` and LOSAT Web (several formats in one call): each format now has the report and
  messages of its own command line. Before, in `tblastx` and `tblastn`, a later custom table with organism names
  (such as `-outfmt "6 qseqid sscinames"`) could show `N/A` or miss names, even with a sound taxonomy database.
  With a damaged one, a later format (`blastn`, `blastp`, `blastx`, `tblastn`, `tblastx`, `rpsblast`,
  `rpstblastn`) could miss, repeat or show an extra warning. In `tblastn`, `blastx` and `rpstblastn`, a later
  table whose organism names LOSAT refuses now fails alone (the Rust library and `pylosat` still fail the call).
