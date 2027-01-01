- `-subject` with `-parse_deflines`: two subject records of one accession with and without a version (such as `gb|X|`
  and `gb|X.1|`), or of one name with and without an accession (such as `gb|X.1|N` and `gb||N`), are now searched and
  shown as NCBI BLAST+ 2.17.0 shows them in every output format but in the cases below, in `blastp`, `blastx` and
  `psiblast`, on the command line, in LOSAT Web and in the library API, and in `deltablast`, which runs on the command
  line only (in `blastn`, `tblastn` and `tblastx`, each of the two is shown as itself and the refusals below about a
  subject's record do not apply; two queries of one name, one with an accession and one without, are still refused in
  every program, and in `blastn` two queries of one accession with and without a version are too). LOSAT refused them
  but for the archive (`-outfmt 11`). Two such records of which
  one has no title are still refused in the formats for which NCBI makes a title (`-outfmt 0` to `5`, `13` to `16` and
  `18`, and the archive of `psiblast -phi_pattern`), and so is a query without a title whose Seq-id matches one of two
  such records, titled or not. Where one record is also a query and the other matches it, LOSAT still refuses a query
  after the first query batch (`psiblast`: one query a batch) in every format but the archive. The archive is refused
  at a query after the first batch that is also a subject and whose Seq-id
  finds another subject before it (such as `gb|X|` after `gb|X.1|`, or two subjects of one name), where NCBI writes that
  subject in its place or stops; LOSAT wrote it. Where both records are also queries, LOSAT still
  refuses a pair of one name, any pair in `blastn`, and a pair in two query batches whose first query has the version,
  as NCBI may show it in the other's place and then stop. Where NCBI's prefetch is off (`PRE_FETCH_SEQS_LIMIT`) or fails
  and its reports can show one record in the other's place, or where the archive cannot tell which record NCBI lists,
  LOSAT stops with a named error.
- `psiblast` and `deltablast` with `-db`: two reported sequences whose IDs are one sequence to NCBI's rounds (IDs that
  differ only in letter case, or one accession under `gb`, `emb` and `dbj`) are now counted as one, as in NCBI BLAST+
  2.17.0, where LOSAT refused the run. A report that shows the record of the second one is still refused.
