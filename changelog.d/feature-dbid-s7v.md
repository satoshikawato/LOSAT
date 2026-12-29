- `-subject` with `-parse_deflines`: two subject records of one accession with and without a version (such as `gb|X|`
  and `gb|X.1|`), or of one name with and without an accession (such as `gb|X.1|N` and `gb||N`), are now searched and
  shown as NCBI BLAST+ 2.17.0 shows them in every output format but in the cases below, in `blastp`, `blastn`, `blastx`, `tblastn`,
  `tblastx` and `psiblast`, on the command line, in LOSAT Web and in the library API, and in `deltablast`, which runs
  on the command line only. LOSAT refused them but for the archive (`-outfmt 11`). Two such records of which one has no
  title are still refused in the formats for which NCBI makes a title (`-outfmt 0` to `5`, `13` to `16` and `18`, and
  the archive of `psiblast -phi_pattern`), and so is a query without a title whose Seq-id matches one of two such
  records, titled or not. Where NCBI's prefetch is off (`PRE_FETCH_SEQS_LIMIT`) or fails and its reports
  can show one record in the other's place, or where the archive cannot tell which record NCBI lists, LOSAT stops
  with a named error.
- `blastn` and `tblastx` with `-parse_deflines` in BLAST XML and JSON (`-outfmt 5` and 13 to 16): where two subject
  records are one `Hit` (such as `pdb|1ABC|A` and `pdb|1ABC|`) and the query has the Seq-id of one of them, each
  alignment now shows the letters and the identities of its own record, as NCBI BLAST+ 2.17.0. Before, the
  alignments of both records were shown with the letters that belong to the first.
- `psiblast` and `deltablast` with `-db`: two reported sequences whose IDs are one sequence to NCBI's rounds (IDs that
  differ only in letter case, or one accession under `gb`, `emb` and `dbj`) are now counted as one, as in NCBI BLAST+
  2.17.0, where LOSAT refused the run. A report that shows the record of the second one is still refused.
