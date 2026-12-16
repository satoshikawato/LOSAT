- `losat blast_formatter`: the reports of a tblastn or blastx `-db` search whose database
  sequences carry the queries' own Seq-ids (`makeblastdb -parse_seqids`, `-parse_deflines`) now
  match NCBI BLAST+ 2.17.0 where they show the alignment of a database sequence whose Seq-id names
  a query's record: the pairwise and query-anchored reports (`-outfmt 0` to `4`), the tabular
  report (`6`) and the XML and JSON reports (`5`, `15`) of tblastn and the query-anchored reports
  (`1` to `4`) of blastx, where LOSAT wrote other rows and letters than NCBI BLAST+. As
  NCBI BLAST+ does, LOSAT reads such a subject from that query's record: tblastn translates the
  query's protein letters as nucleotides, shows `-` where a row runs past the end of the record
  (on the plus strand the letters past the end; on the minus strand the whole segment that reaches
  past it; in every one of these formats) and writes NCBI's "no longer exists" line for
  an alignment whose row ends there without whole codons; a blastx query-anchored report ends with
  NCBI's error ("Start iterator already exists for seq2") and exit status 255 where NCBI BLAST+'s
  does. The same holds for a tblastx `-db` search: a subject read from a query's nucleotide record
  shows `-` past the record's end and the frame NCBI BLAST+ shows, and the query-anchored report
  of the query whose record is among its subjects ends with that error. A query-anchored report
  on which NCBI BLAST+ crashes because its merge leaves out the rows of the query's own record
  stays refused.
  `blast_formatter` now refuses the query-anchored formats (`-outfmt 1` to `4`) of a `blastx`,
  `rpstblastn`, `tblastn` or `tblastx` archive whose alignment names as its query another sequence
  than the query of its results (only an edited archive has one; LOSAT wrote it unlike NCBI BLAST+).
