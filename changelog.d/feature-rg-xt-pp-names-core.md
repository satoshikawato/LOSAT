- With `-parse_deflines`, a query whose Seq-id shares only the accession with an earlier query's (another name, as
  `gb|X.1|KCNB` after `gb|X.1|KCNA`, or another type, as `ref|X.1|` after `gb|X.1|`) is searched with its own letters and
  reported with its own title and length, in every search program. Before, LOSAT took it for a repeat of the earlier
  query: it searched the earlier query's letters again and wrote that query's hits under the later one, with exit status
  0. NCBI BLAST+ 2.17.0 has the same fault in three rarer cases (`blastn` with DUST among them) and heads such a query
  with the earlier one's title in `-outfmt 5` and 13 to 16; LOSAT writes the right result there too, also for two queries of one
  accession with and without its version. See
  [the manual's differences](docs/manual/src/differences.md).
