- LOSAT Web and the npm package `losat`: `psiblast -out_pssm` and `-out_ascii_pssm` may have the name
  of a file that the search reads (the query, the subject, `-in_pssm`, `-in_msa`, a file of the
  database), as in NCBI BLAST+: `-in_pssm a.asn -out_pssm a.asn` no longer fails. The PSSM is a
  result file of that name; your own file is not changed. With `-save_each_pssm`, a name whose
  numbered file is the query file (`-query p.2 -out_pssm p`) is refused before the search starts,
  with a message that asks for another name.
