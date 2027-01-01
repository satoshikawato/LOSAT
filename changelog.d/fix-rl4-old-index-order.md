- `blastn -use_index true` with old-style MegaBLAST indexes (`makembindex -old_style_index true`) no longer loses hits when the
  indexes stand in another order than the database's volumes: databases of one name in two folders typed in different forms
  (`-db "/data/x/nt ../y/nt"`), or alias files whose volumes have other names. Where the indexes do not hold every sequence of
  the database, one after another, LOSAT warns and searches without them. NCBI BLAST+ 2.17.0 loses these hits with exit
  status 0 (PD-LOSAT-NCBI-DEFECTS #2679).
