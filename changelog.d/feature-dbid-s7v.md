- `-subject` with `-parse_deflines` and a table (`-outfmt 6`, `7` or `10`): two subject records of one accession with
  and without a version (such as `gb|X|` and `gb|X.1|`), or of one name with and without an accession (such as
  `gb|X.1|N` and `gb||N`), are now searched and each shown as itself, as NCBI BLAST+ 2.17.0 shows them, in `blastp`,
  `blastn`, `blastx`, `tblastn`, `tblastx`, `psiblast` and `deltablast`. LOSAT refused them. The pairwise and XML
  reports, which NCBI writes as one sequence, are still refused.
