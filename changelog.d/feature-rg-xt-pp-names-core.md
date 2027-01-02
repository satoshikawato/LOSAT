- With `-parse_deflines`, a query whose Seq-id shares the accession and version with an earlier query's under another
  name or type (`gb|X.1|KCNB` after `gb|X.1|KCNA`, `ref|X.1|` after `gb|X.1|`) is searched with its own letters, in
  every search program, and reported with its own title and length. Before, LOSAT took it for a repeat of the earlier
  query: it searched the earlier query's letters again and wrote that query's hits under the later one, with exit
  status 0. NCBI BLAST+ 2.17.0 has the same fault in three rarer cases (`blastn` with DUST among them), and in
  `-outfmt 5` and 13 to 16 it heads a query of another name with the earlier one's title; LOSAT writes the right
  result there too. One accession with and without its version (`ref|X.1|` and `ref|X|`) and a PDB molecule with and
  without its chain were searched right before; now `-outfmt 5` and 13 to 16 head each with its own title and length
  too, where NCBI BLAST+ writes the earlier one's (`blastn` still refuses such a pair of accessions in one batch). The
  reports of `psiblast` and `deltablast` with `-db` in `-outfmt 13` to `16` stay as in NCBI BLAST+. See [the manual's
  differences](docs/manual/src/differences.md).
