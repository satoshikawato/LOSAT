- `-subject` with `-parse_deflines`: two subject records of one accession with and without a version (such as `gb|X|`
  and `gb|X.1|`), or of one name with and without an accession (such as `gb|X.1|N` and `gb||N`), are now searched and
  shown as NCBI BLAST+ 2.17.0 shows them in every output format but in the cases below, in `blastp`, `blastn`, `blastx`, `tblastn`,
  `tblastx`, `psiblast` and `deltablast`, on the command line, in LOSAT Web and in the library API. LOSAT refused them
  but for the archive (`-outfmt 11`). Where NCBI's prefetch is off (`PRE_FETCH_SEQS_LIMIT`) or fails and its reports
  can show one record in the other's place, or where the archive cannot tell which record NCBI lists, LOSAT stops
  with a named error. It also stops with a named error in the pairwise formats (`-outfmt` 0 to 4) where `-sorthits`
  or `-sorthsps` puts two such records, or two of one name under two types (such as `emb||N` and `gb||N`), side by
  side so that NCBI BLAST+ shows them as one hit where LOSAT would show two, or the other way round, and where
  the sort starts a hit of two such records with the other record's alignment, by which NCBI BLAST+ names the hit,
  unless the two records read the same in what the report shows of that hit: its description line where the hit is
  within `-num_descriptions` and, in `-outfmt` 0, its alignment heading where the hit is within `-num_alignments`
  (such as `emb||N t` and `gb||N t`, both shown as `N t`, or `emb||N t` and `tpg||N t`, whose headings `N t` and
  `N TPA: t` differ, in `-outfmt` 1 to 4).
