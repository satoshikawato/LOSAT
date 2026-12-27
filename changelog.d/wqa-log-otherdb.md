- `makeblastdb` and `makeprofiledb` no longer delete a volume in another folder that the output's
  old alias file (`db.pal`) names, when the working folder holds a volume of the same name, or when
  the output's path has a space or a `"` (such as `-out db` in a folder `my data`): NCBI BLAST+
  leaves it too.
- `makeblastdb` run in a very deep working folder (a path of 4095 bytes or more) no longer deletes a
  database of the same name in a `BLASTDB` folder when the working folder holds one too: only what
  NCBI BLAST+ 2.17.0 deletes there goes. Where NCBI BLAST+ then ends with a database error because a
  `BLASTDB` folder holds a database of the same name, `makeblastdb` now ends with it too (exit
  status 2), and no longer with a metadata file (`.pjs`, `.njs`) that describes the other database.
  Nor does it delete there the `BLASTDB` folder's database of a name with a `"`, which NCBI BLAST+
  does not find.
  A new database of several volumes with `-out /x/db` there, where the working folder holds volumes
  of the same names (`db.00`), now ends with exit status 2 as with NCBI BLAST+ (before: 0;
  `makeprofiledb` over an old database of several volumes too).
- `makeprofiledb` run in a folder whose name holds a `:` or a `\` (Linux and macOS; a `;` on
  Windows) now deletes the old volume files of the output's database there, as NCBI BLAST+ does,
  when a folder searched first (a `BLASTDB` folder, or `a` for `a:b`) holds one of the same name (as
  with NCBI BLAST+, the counts in the new alias file are those of the database in the other folder).
  Before, it could delete the one in `a`, or leave new volumes with no alias file (exit 2).
