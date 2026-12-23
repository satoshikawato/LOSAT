- `blastp` with `-subject`, `-parse_deflines` and `-outfmt 11`: a subject record whose Seq-id is a
  `pir` or `prf` accession alone (such as `pir|AB12|`) after a subject record that holds that name
  alone (such as `gb||AB12`) now gets the same archive as NCBI BLAST+ 2.17.0; previously, LOSAT
  stopped with an error. LOSAT still stops with that error where only a query of a later batch
  decides which record NCBI BLAST+ lists, and in `psiblast`, `deltablast`, `blastx`, `tblastn`,
  `tblastx` and `blastn`.
