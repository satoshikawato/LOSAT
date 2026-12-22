- `-subject` with `-parse_deflines`: two subject records of one accession with and without a version (such as `gb|X|`
  and `gb|X.1|`), or of one name with and without an accession (such as `gb|X.1|N` and `gb||N`), are now searched and
  shown as NCBI BLAST+ 2.17.0 shows them in every output format, in `blastp`, `blastn`, `blastx`, `tblastn`,
  `tblastx`, `psiblast` and `deltablast`, on the command line, in LOSAT Web and in the library API. LOSAT refused them
  but for the archive (`-outfmt 11`).
