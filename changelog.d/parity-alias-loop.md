- Alias files (`.pal`, `.nal`) that name each other as `./a` or `../x/a` now end every program with
  `Illegal configuration: DB alias files are mutually recursive.` instead of a stack overflow. An
  alias file that names the volume of its own name in this way still opens in its folder, and now
  counts the other databases of its `DBLIST` once instead of hundreds of times.
