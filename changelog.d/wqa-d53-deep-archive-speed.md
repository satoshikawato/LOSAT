- `blast_formatter -archive` and the archive writers no longer rescan the bytes they hold: deep nested archives
  (10,000+ levels) are written about 1.5 times faster (20,000 and 50,000 levels, `-outfmt 8` and `12`: 32 to 35 %
  less time, 56 to 58 % fewer instructions); the output does not change.
