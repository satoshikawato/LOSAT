- `blastn -db`: a tabular report (`-outfmt` 6, 7 or 10) whose field list holds `qcovus` but not `qcovs` now
  prints the rows of a query that aligns to copies of one record in two of the searched databases, where one
  copy's alignment starts before the query and lies inside the subject letters of the other copy's alignment;
  previously, LOSAT stopped there with `Dense-seg stop: Row is empty`. The report and its exit status are now
  those of NCBI BLAST+ 2.17.0, which counts both copies as one subject for `qcovus`.
