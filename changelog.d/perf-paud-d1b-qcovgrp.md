- `blastn -db`: a tabular report (`-outfmt` 6, 7, 10 or 20) whose field list holds `qcovus` but not `qcovs` now
  prints the rows of a query that aligns to copies of one record in two of the searched databases, where the
  alignment to the later copy starts before the query and covers subject letters that the earlier copy's alignment
  covers too; previously, LOSAT stopped there with `Dense-seg stop: Row is empty`. A field list that
  only names `qcovs` or `qcovus` without showing it (`-qcovs`, `xqcovs`) now stops at such an alignment where
  NCBI BLAST+ 2.17.0 does, which computes the score all the same.
