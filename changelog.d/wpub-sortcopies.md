- Pairwise reports (`-outfmt` 0 to 4) with `-sorthits`: copies of one database record (the same
  record in two databases searched together) that the sort puts next to each other now have one
  description line and one alignment heading, with the scores of all their alignments, as in NCBI
  BLAST+. Before, each copy had its own line and heading, and LOSAT Web's table had the values of
  one copy only. Reports without `-sorthits` were already right and are unchanged.
- Pairwise reports (`-outfmt` 0 to 4) with `-sorthits`: two database sequences that are not
  copies of one record but whose IDs NCBI BLAST+ matches as one (such as `gb|X00001|` and
  `gb|X00001.1|`), and that the sort puts next to each other, are now refused with a message that
  names them. NCBI BLAST+ shows the alignments of both under one description line there; before,
  LOSAT showed each sequence as its own hit, without a word.
