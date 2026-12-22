- `blast_formatter -archive` of an archive whose `-subject` Bioseq has `lcl|Subject_<n>` beside a gi or a `gnl` id
  and no title of its own now writes the tabular subject ids `sseqid`, `sacc` and `saccver` (`saccver` is one of
  `-outfmt 6`'s default columns) as NCBI BLAST+ 2.17.0 does: the first word of the title made of the whole Bioseq (such
  as `Homo` of its BioSource) in the place of `Subject_<n>` (`gi|123456|Homo` in `sseqid`, `Homo` in `saccver`), where
  LOSAT wrote `Subject_<n>` for a nucleotide Bioseq and `unnamed` for a protein one (NCBI writes `unnamed` too
  unless a protein feature names the title, such as `hemoglobin` of a Prot-ref name).
