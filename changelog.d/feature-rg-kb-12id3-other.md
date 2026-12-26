- `psiblast`, `deltablast`, `blastx`, `tblastn`, `tblastx` and `blastn` with `-subject`,
  `-parse_deflines` and `-outfmt 11`: a subject record whose Seq-id is a `pir` or `prf` accession
  alone of at most four characters, the last of them not a digit, followed by 2 to 9 digits that are
  not all 0 (such as `pir|AB12|`) after a subject record that holds that name alone (such as
  `gb||AB12`) now gets the same archive as NCBI BLAST+ 2.17.0, as in `blastp`; previously, LOSAT
  stopped with an error. With `-import_search_strategy`, `blastx`, `tblastn`, `tblastx` and `blastn`
  still stop with that error.
