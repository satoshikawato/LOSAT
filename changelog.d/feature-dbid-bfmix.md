- `blast_formatter` and the search programs (`-outfmt 1` to `4`): the query-anchored rows of a sequence that is the
  subject of several hits of a query (an archive's Seq-aligns of one sequence under ids that do not match, which
  NCBI BLAST+ 2.17.0 lists as two hits) are now written as NCBI writes them, together as the rows of one sequence
  named by its first id. LOSAT refused them by name (exit status 1); before that it wrote the second hit's rows
  apart, after the hits between them.
- `-sorthits` and `-sorthsps` (`1` to `4`, `blast_formatter` and the search programs): two hits that the sort puts
  next to each other are now shown as one hit where the ids of the alignments at their ends match, as NCBI BLAST+
  does, also for two sequences (such as `gb||LOCN` and `gb|AB000001.1|LOCN` of a database under `-sorthits 4`: one
  `LOCN` hit). LOSAT kept them apart (exit status 0) or refused them by name. Still refused by name: under those
  sorts, a hit whose alignments name its sequence by several ids that match, one of which matches an alignment id
  of another hit.
- `blast_formatter` on a database archive where NCBI BLAST+ shows the alignments of two database sequences whose
  ids match in one hit: each alignment now shows the letters of its own sequence, as NCBI BLAST+ does
  (`-outfmt 0`, also with `-html`, `1` to `4`, `5` and the sorts). LOSAT showed the second sequence's alignments
  with the first one's letters.
