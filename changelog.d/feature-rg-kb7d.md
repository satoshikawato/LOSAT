- `blastn`, `blastp`, `blastx`, `tblastn`, `tblastx`, `rpsblast`, `rpstblastn` and `deltablast` with
  `-parse_deflines`: a query batch that holds a query with its own letters and a repeat of an
  earlier record's Seq-id whose searched interval reads past that record's end (without DUST or
  WindowMasker in `blastn`) now gives NCBI BLAST+'s result instead of a refusal: the repeat posts
  NCBI's message (`Sequence letters: cannot locate segment at ...` in LOSAT's words, also in the
  message of `-outfmt 5`, 13, 14, 15 and 16) and is not searched, the other
  queries are searched, and the run ends with exit 0, in every output format and also with
  `-export_search_strategy`. A repeat read within its earlier record's letters is searched as NCBI
  searches it. `psiblast` with `-subject` or `-outfmt 5` now searches a repeat read within its
  earlier record's letters; where the repeat reads past that record's end NCBI BLAST+ crashes, and
  `psiblast` stays refused there.
- The query batches count a repeated query by its earlier record's letters, as NCBI's reader does,
  also where `blastp` and `tblastn` cut the batches again after reading: a repeat near a batch
  boundary is searched in NCBI's batch, with NCBI's Karlin-Altschul warnings, and `tblastn -matrix
  IDENTITY` warns for exactly NCBI's first-batch queries in such input.
- `psiblast` and `deltablast` with `-outfmt 5` and a repeated query in one-query rounds now show
  the earlier record's id, title and length for the repeat, as NCBI BLAST+ does. `psiblast
  -export_search_strategy` of a batch that NCBI stops (`PSI-BLAST only accepts one protein
  sequence as query`) writes the earlier record's Bioseq for a repeat, as NCBI does.
