- `losat blast_formatter` now writes NCBI BLAST+ 2.17.0's Query cover and hit order under
  `-sorthits`, and its HSP order under `-sorthsps`, for a BLASTX HSP whose subject no database or
  Bioseq holds and a row of which is stored out of the usual order (its segments jump back, or a
  minus-strand row's segments ascend), and for a BLASTX HSP whose query row ends in nucleotides
  that are not whole codons facing a gap of the subject, whether or not a database holds that
  subject: these read each row's least and greatest position as the archive stores it. Before,
  LOSAT read the ends of the converted alignment, which can lie inside that range (a Query cover
  of 40% or 64% where NCBI shows 60% or 65%).
