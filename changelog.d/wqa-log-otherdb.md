- `makeblastdb` run in a very deep working folder (a path of 4095 bytes or more) no longer deletes a
  database of the same name in a `BLASTDB` folder when the working folder holds one too: only what
  NCBI BLAST+ 2.17.0 deletes there goes. Nor does it write a metadata file (`.pjs`, `.njs`) that
  describes another folder's database: such a run now ends with NCBI's database error and exit
  status 2.
- `makeprofiledb` run in a folder whose name holds a `:` or a `\` (Linux and macOS) now replaces the
  old database of the output's name there, as NCBI BLAST+ does, when a folder that is searched
  first holds one of the same name (a `BLASTDB` folder, or `a` for a working folder `a:b`). Before,
  it could delete the one in `a` instead, and a new database of several volumes was left without its
  alias file (exit status 2).
