- `losat blast_formatter` now reads BLASTX and TBLASTN archives with a translated row of a
  strand other than minus whose segments run from its high end (the order of a minus-strand
  HSP), gapped or not, as NCBI BLAST+ 2.17.0 does: `-outfmt 0` (and `-html`) shows the
  alignment, its sorts (`-sorthits`, `-sorthsps`) and its Query cover column read the row's
  range as NCBI does, and `-outfmt 1` to `4` stop with NCBI's error and exit status 255. Before,
  LOSAT refused these archives. The XML and JSON formats (`-outfmt 5` and `13` to `16`) no
  longer mask such a query row, a minus-strand query row whose segments ascend, or a query row
  that ends past the query's 2^31st letter, which NCBI shows unmasked.
