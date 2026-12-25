- `blastn -use_index true` with an old-style MegaBLAST index (`makembindex -old_style_index true`,
  named by `-index_name`) whose volume after the first does not open (for example a file without
  read permission, whatever its size) or holds an index version other than 5 and 6 now stops with
  NCBI BLAST+ 2.17.0's error and exit status, in LOSAT's wording: `LOSAT indexed database error:
  Database index: could not load index<path>: can not open index` (or `wrong index version`), exit
  status 2 (NCBI: `Indexed BLAST database error: CIndexedDb: could not load index<path>: ...`). The
  error comes where NCBI's does, at the first search with the index, after the output that NCBI
  writes before it. Before, LOSAT refused the search with `Error: -use_index true with a MegaBLAST
  index volume that LOSAT does not read (...)` and exit status 1.
