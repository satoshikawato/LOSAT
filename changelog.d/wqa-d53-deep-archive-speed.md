- `blast_formatter -archive` of deep nested archives (20,000 and 50,000 levels) is about 2 times faster
  with `-outfmt 8`, `11` and `12` (52 to 55 % less time, 94 to 97 % fewer instructions); written as an XML
  archive (`-outfmt 11` with `ARCHIVE_FORMAT=xml`, 20,000 levels) it is about 1.3 times faster (24 % less
  time). The output does not change.
