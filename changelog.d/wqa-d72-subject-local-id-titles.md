- `blast_formatter -archive` of an archive whose `-subject` Bioseq has `lcl|Subject_<n>` beside a gi or a `gnl` id
  and no title of its own now writes the tabular subject id (`sseqid`, also in `-outfmt 6`'s
  default columns) as NCBI BLAST+ 2.17.0 does: the first word of the title made of the whole Bioseq (such as `Homo` of
  its BioSource) in the place of `Subject_<n>`, where LOSAT wrote `Subject_<n>`.
