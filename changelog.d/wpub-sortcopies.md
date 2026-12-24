- Pairwise reports (`-outfmt` 0 to 4) with `-sorthits`: copies of one database record (the same
  record in two databases searched together) that the sort puts next to each other now have one
  description line and one alignment heading, with the scores of all their alignments, as in NCBI
  BLAST+. Before, each copy had its own line and heading, and LOSAT Web's table had the values of
  one copy only. Reports without `-sorthits` already showed such copies so.
- Pairwise reports (`-outfmt` 0 to 4) with `-sorthits`: two database sequences whose IDs NCBI
  BLAST+ matches as one (such as `gb|X00001|` and `gb|X00001.1|`) but that are two sequences for
  it (each ID finds its own sequence in the database), and that the sort puts next to each other,
  are now refused with a message that names them. NCBI BLAST+ shows the alignments of both under
  one description line there; before, LOSAT showed each sequence as its own hit, without a word.
- BLASTP and BLASTX database searches with `-outfmt` 0, 5 or 13 to 16: a database sequence whose
  ID NCBI BLAST+ finds as another sequence (such as `gb|X00001|` after `gb|X00001.1|` with the same
  letters), and that comes right after that sequence in the hits, is now shown in one hit with it,
  with that sequence's names, as in NCBI BLAST+ and as BLASTN, TBLASTN and TBLASTX already showed
  it. Before, BLASTP and BLASTX refused the search.
- Tabular reports (`-outfmt` 6, 7 and 10) with `qcovs` or `qcovus`: a database sequence whose ID
  NCBI BLAST+ finds as another sequence (such as `gb|X00001|` after `gb|X00001.1|`), and that
  comes right after that sequence in the hits, now shows `N/A` in these columns on its rows, as in
  NCBI BLAST+; the rows of the first show the coverage of both. Before, BLASTN, TBLASTN and
  TBLASTX showed that coverage on the second sequence's rows too, and BLASTP and BLASTX refused
  the search.
- Query-anchored reports (`-outfmt` 1 to 4): two such database sequences shown in one
  hit (such as `gb|X00001.1|` and `gb|X00001|` with the same letters, right after each other in
  the hits or put next to each other by `-sorthits`) now show the first sequence's rows, then the
  second's, as in NCBI BLAST+. Before, BLASTP, BLASTX, TBLASTN and TBLASTX mixed the rows of the
  two, and BLASTP and BLASTX refused such a search without `-sorthits`.
