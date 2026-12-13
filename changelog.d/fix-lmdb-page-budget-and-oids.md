- Version 5 databases: `blastdbcmd -metadata` and `-tax_info` now read only the tax ids of the
  database's taxonomy lookup file (`.ntf` or `.ptf`), as NCBI BLAST+ does, so a damaged value in
  that file no longer stops them. A damaged LMDB file (`.ndb`, `.pdb`, `.ntf`, `.ptf`) in which
  several places of the tree point to the same pages now stops with an error after at most one pass
  over the file's pages per lookup or listing (before: a lookup or a listing could take time
  quadratic in the file's size). Valid databases read as before.
