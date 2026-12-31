- `blastn -use_index true` with old-style MegaBLAST indexes (`makembindex -old_style_index true`) of several databases no
  longer loses hits when the names of the databases are typed in another form than each other (`-db "/data/x/nt ../y/nt"`)
  or are alias files whose volumes stand in another order: the index is read in the database's order. Where the indexes named
  do not cover the database's sequences one after another, LOSAT warns and searches without the index. NCBI BLAST+ 2.17.0
  loses these hits with exit status 0 (PD-LOSAT-NCBI-DEFECTS #2679).
