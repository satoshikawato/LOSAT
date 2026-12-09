- `blast_formatter -archive` of an archive whose `-subject` Bioseq has `lcl|Subject_<n>` beside a gi or a `gnl` id
  and no title of its own now writes the tabular subject id (`sseqid`, also in `-outfmt 6`'s
  default columns) as NCBI BLAST+ 2.17.0 does: the first word of the title made of the whole Bioseq (such as `Homo` of
  its BioSource) in the place of `Subject_<n>`, where LOSAT wrote `Subject_<n>`.
- The `-outfmt 0` alignment heading of a `-subject` sequence without BLAST definition lines no longer shows the id it
  would show where that id is `lcl|Subject_<n>` or `gnl|BL_ORD_ID|<n>`, as NCBI BLAST+ 2.17.0 writes it: in
  `blast_formatter -archive` of such a `-subject` Bioseq, and in `blastn`, `blastp`, `blastx`, `tblastn` and `tblastx`
  with `-parse_deflines` for a `-subject` record named like `gi|123456|lcl|Subject_1`. The heading is now
  `> s1 subject one` where LOSAT wrote `>Subject_1 s1 subject one`, `>gi|123456| s1 subject one` with `-show_gis`, and
  the `-html` anchor followed by the title; the space after `>` is always written for such a sequence (`> s1` where
  LOSAT wrote `>s1` for a `gnl|BL_ORD_ID|<n>` id).
