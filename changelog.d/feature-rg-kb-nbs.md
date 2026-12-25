- `losat blast_formatter` now writes NCBI BLAST+ 2.17.0's Query cover and hit order under
  `-sorthits`, and its HSP order under `-sorthsps`, for a BLASTX HSP whose subject no database or
  Bioseq holds and a row of which is stored out of the usual order (its segments jump back, or a
  minus-strand row's segments ascend), and for a BLASTX HSP whose query row ends in nucleotides
  that are not whole codons facing a gap of the subject, whether or not a database holds that
  subject: these read each row's least and greatest position as the archive stores it. Before,
  LOSAT read the ends of the converted alignment, which can lie inside that range (a Query cover
  of 40% or 64% where NCBI shows 60% or 65%).
  The same holds for a gapped search's HSP stored as several Dense-diags out of order whose subject
  no database or Bioseq holds: NCBI reads the diagonals' combined range, where LOSAT read less of it
  (a BLASTN Query cover of 41% where NCBI shows 80%, and under `-sorthsps 2` another HSP's E-value on
  the description line).
- `losat blast_formatter` now writes NCBI BLAST+ 2.17.0's `qcovs` in the tabular formats for an
  archive's HSP whose query row has no letters (a row of length 0 at position 0, or an HSP of
  Dense-diags of length 0): such a row covers no query letter, as in the pairwise Query cover.
  Before, LOSAT counted it as 2 letters or as the whole 32-bit range (`N/A` or 17 where NCBI shows
  100, 80 or 15). Under `-sorthsps 4` an HSP of Dense-diags of length 0 now comes first, as in
  NCBI's output, not after the other HSPs of its subject.
- `-sorthits` now widens the description table's Max ident column for an identity of more than 9
  characters, as NCBI BLAST+ 2.17.0 does, and stops with an error, where NCBI shows a value its
  conversion to an int does not define (an archive's best HSP with identities over an alignment
  length of 0).
