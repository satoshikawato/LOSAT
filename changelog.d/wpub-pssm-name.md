- LOSAT Web and the npm package `losat`: `psiblast -out_pssm` and `-out_ascii_pssm` may have the name
  of the query file, the subject file, the `-in_pssm` or `-in_msa` file, the `-conffile` file or an ID
  list, as in NCBI BLAST+: `-in_pssm a.asn -out_pssm a.asn` no longer fails. The PSSM is a result file
  of that name; your own file is not changed. Two kinds of names are refused with a message that asks
  for another name: a file of the search's database or of the taxonomy database (`taxdb.bti`,
  `taxdb.btd`), and with `-save_each_pssm` a name whose numbered file is the query file
  (`-query p.2 -out_pssm p`).
