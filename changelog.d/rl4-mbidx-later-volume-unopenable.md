- `blastn -use_index true` with an old-style MegaBLAST index (`makembindex -old_style_index true`,
  named by `-index_name`) whose volume does not load now stops with NCBI BLAST+ 2.17.0's error and
  exit status, in LOSAT's wording: a volume after the first that does not open (for example a file
  without read permission, whatever its size) or whose header's Nmer length word is over 15, or any
  volume, the first included, that holds an index version other than 5 and 6.
  The error reads `LOSAT indexed database error: Database index: could not load index<path>: ` and
  NCBI's reason, `can not open index`, `wrong index version`, `index header validation failed` or
  `possible index endianness mismatch: check if the index was created for the architecture with
  different endianness` (NCBI: `Indexed BLAST database error: CIndexedDb: could not load
  index<path>: ...`), exit status 2. It comes where NCBI's does, at the first search with the index,
  after the output that NCBI writes before it (the report's opening lines with `-outfmt 0`, also in
  an `-out` file); with `-outfmt 11` the output is NCBI's error archive, which holds the error.
  Before, LOSAT refused the search with `Error: -use_index true with a MegaBLAST
  index volume that LOSAT does not read (...)` and exit status 1. A later volume of 0 bytes is still
  refused; its reason now reads `an index version that NCBI does not read` (was `shorter than its
  header`).
- A search that ends with `BLAST ran out of memory` (exit status 4, for example `-in_pssm` with a
  binary PSSM file that gives a length of 2^56 bytes) now writes NCBI BLAST+ 2.17.0's error archive
  with `-outfmt 11`, which holds the error; before, LOSAT wrote no archive there.
