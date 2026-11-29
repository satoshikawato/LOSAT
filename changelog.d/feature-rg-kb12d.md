- Pairwise output (outfmt 0, also with `-html`) of blastn, blastp, blastx, tblastn and tblastx,
  and of `blast_formatter`: where the query's id and the subject's id name the same sequence (for
  example a query `gb|KCW91010|` and a database sequence `gb|KCW91010.1|`, with `-parse_deflines`),
  a query mask that lies outside the query's aligned range but inside the subject's now shows in
  lower case at the columns of the subject's range, and a subject mask likewise at the columns of
  the query's range, as NCBI BLAST+ 2.17.0 shows them. Such runs used to print these letters in
  upper case; `blast_formatter` refused such an archive.
- `-parse_deflines` with `-subject`: outfmt 0 (also with `-html`) of blastn, blastp and tblastx
  writes one record given as both a query and a subject that has masks (DUST, SEG, or lower case
  with `-lcase_masking`) as NCBI BLAST+ 2.17.0 writes it, where LOSAT refused it ("... has masks
  (NCBI BLAST+ draws them at the other record's places in outfmt 0)"). LOSAT Web writes that
  outfmt 0 too, where it left it empty with the error under Warnings.
