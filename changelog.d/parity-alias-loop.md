- Alias files (`.pal`, `.nal`) that name each other as `./a` or `../x/a` now end every program with
  `Illegal configuration: DB alias files are mutually recursive.` Before, LOSAT ended on some of
  them with a stack overflow or with another error, and opened others with too many sequences. An
  alias file that names the volume of its own name in this way still opens in its folder, and the
  other databases of its `DBLIST` now count once instead of hundreds of times. `blastdb_aliastool`
  stores that count in the file: write such a file again to correct it.
