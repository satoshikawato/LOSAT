- `blast_formatter` (`-outfmt 1` to `4`): the query-anchored rows of a sequence that is the subject of several hits
  of a query (an archive's Seq-aligns of one sequence under ids that do not match, which NCBI BLAST+ 2.17.0 lists
  as two hits) are now written as NCBI writes them, together as the rows of one sequence named by its first id.
  LOSAT refused them by name (exit status 1); before that it wrote the second hit's rows apart, after the hits
  between them.
- `blast_formatter` under `-sorthits` and `-sorthsps` (`1` to `4`): two hits that the sort puts next to each other
  are now shown as one hit where the ids of the alignments at their ends match, as NCBI BLAST+ does, also for two
  sequences (such as `gb||LOCN` and `gb|AB000001.1|LOCN` of a database under `-sorthits 4`: one `LOCN` hit).
  LOSAT kept them apart (exit status 0) or refused them by name. Still refused by name: under those sorts, a hit
  whose alignments name its sequence by several ids that match, one of which matches an alignment id of another
  hit.
- `blast_formatter` on a database archive where NCBI BLAST+ shows the alignments of two database sequences whose
  ids match in one hit: each alignment now shows the letters of its own sequence, in its own query-anchored rows,
  as NCBI BLAST+ does (`-outfmt 0`, also with `-html`, `1` to `4`, `5`, `13` to `16` and the sorts), and where
  `-sorthsps` puts the second sequence's alignment first, the hit is named after that sequence, as NCBI's is.
  LOSAT showed the second sequence's alignments with the first one's letters, rows and name.
- `blastp`, `blastn`, `blastx`, `tblastn` and `tblastx` with `-subject` records whose ids match (such as
  `emb||LOCUS4` and `gb||LOCUS4` under `-parse_deflines`, which NCBI BLAST+ shows in one hit): where `-sorthsps` `2`
  to `4` puts the other record's alignment first, the hit's description line and heading now name that record,
  as NCBI BLAST+ 2.17.0 does (`-outfmt 0`, also with `-html`). LOSAT named the hit after the record of its best
  alignment, over the other record's length.
