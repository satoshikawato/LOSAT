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
  (a BLASTN Query cover of 41% where NCBI shows 80%, and under `-sorthsps 2` another HSP's E-value
  on the description line).
- `losat blast_formatter` now writes NCBI BLAST+ 2.17.0's `qcovs` in the tabular formats, and its
  pairwise Query cover under `-sorthits`, for a subject with an archive HSP whose query row has no
  letters (a row of length 0 at position 0, or an HSP of Dense-diags of length 0): such a row
  covers no query letter and splits the merge of ranges on either side of it when sorted by start
  position. Before, in `qcovs` LOSAT counted it as 2 letters or as the whole 32-bit range (`N/A` or
  17 where NCBI BLAST+ shows 100, 80 or 15), and in the pairwise Query cover counted it as 1 letter
  or merged overlapping ranges across it (1% or 60% where NCBI BLAST+ shows 0% or 80%). Under
  `-sorthsps 4`, an HSP of Dense-diags of length 0 now comes first among its subject's HSPs
  wherever its diagonals lie, as in NCBI BLAST+; before, LOSAT placed it by its diagonals'
  positions.
- `-sorthits` now widens the description table's Max ident column for an identity of more than 9
  characters, as NCBI BLAST+ 2.17.0 does, and stops with an error where NCBI BLAST+ shows a value
  its conversion to a 32-bit integer does not define: in an archive, a subject's best HSP with
  identities other than 0 over an alignment length of 0 (an infinite identity), or with an
  identity whose value plus 0.5 lies outside that integer range. A best HSP with 0 identities over
  an alignment length of 0 is not refused and shows 100%, as in NCBI BLAST+.
