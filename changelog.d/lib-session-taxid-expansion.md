- `-taxids`, `-negative_taxids`, `-taxidlist` and `-negative_taxidlist`: the taxids below a large group are found faster. LOSAT
  reads `taxonomy4blast.sqlite3` one level of the tree at a time and looks all the taxids up in the database's `.ntf` or `.ptf`
  in one pass, instead of one lookup for each taxid in both files.
