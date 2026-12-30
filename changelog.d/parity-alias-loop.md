- Alias files (`.pal`, `.nal`) that name each other as `./a` or `../x/a` now end every program with
  `Illegal configuration: DB alias files are mutually recursive.` instead of a stack overflow, and an
  alias file that names its own volume as `./a` counts the other databases of its `DBLIST` once.
