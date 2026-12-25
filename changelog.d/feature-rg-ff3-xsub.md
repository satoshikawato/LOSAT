- `losat blast_formatter -outfmt 13`, `14`, `15` and `16` of an archive of a `-subject` search
  now name each subject in `search_target` / `subjects` as NCBI BLAST+ 2.17.0 does: by the gi
  when its definition line has one (`gi|123` for `gi|123|gb|AAA00001.1|`), and by the GenBank
  accession over a RefSeq one. Before, it wrote the accession (`AAA00001.1`); the search
  programs already wrote NCBI's name.
