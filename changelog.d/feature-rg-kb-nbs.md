- `losat blast_formatter` now writes NCBI BLAST+ 2.17.0's Query cover and hit order under
  `-sorthits`, and its HSP order under `-sorthsps`, for a BLASTX or TBLASTN HSP whose subject no
  database or Bioseq holds, where a row of that HSP is stored out of the usual order (its
  segments jump back, or a minus-strand row's segments ascend) or ends in letters that are not
  whole codons facing a gap of the other row: these read each row's least and greatest position
  as the archive stores it. Before, LOSAT read the ends of the converted alignment, which can lie
  inside that range (a Query cover of 40% where NCBI shows 60%).
