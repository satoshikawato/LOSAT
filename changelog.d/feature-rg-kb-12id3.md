- `blastp` with `-subject`, `-parse_deflines` and `-outfmt 11`: a subject record whose Seq-id is a
  `pir` or `prf` accession alone of up to four characters followed by digits (such as `pir|AB12|`)
  after a subject record that holds that name alone (such as `gb||AB12`) now gets the same archive
  as NCBI BLAST+ 2.17.0; previously, LOSAT stopped with an error. LOSAT still stops with that error
  in `psiblast`, `deltablast`, `blastx`, `tblastn`, `tblastx` and `blastn`.
