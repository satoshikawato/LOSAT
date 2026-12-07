- `blast_formatter -archive` of deep nested archives (20,000 and 50,000 levels) is about 2 times faster
  with `-outfmt 8`, `11` and `12` (53 to 56 % less time, 94 to 97 % fewer instructions); the `-outfmt 11` archive in
  XML (`ARCHIVE_FORMAT=xml`) is about 1.3 times faster (25 % less time). The output does not change.
