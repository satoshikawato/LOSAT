- `blast_formatter -archive` of an archive whose `-subject` Bioseq, or a query Bioseq that a subject id finds, carries a
  BioSource or an Org-ref of its own now writes NCBI BLAST+ 2.17.0's organism report (`-outfmt 18`, also with `-html`)
  where LOSAT refused it: NCBI's organism report reads a taxid only from a BLAST definition line, never from the
  Bioseq's own organism. Such a Bioseq's title in the pairwise and structured reports (such as `-outfmt 0` and `5`) and
  the subject id that the tabular formats take from its title are now the ones NCBI BLAST+ makes of the whole Bioseq
  (its BioSource gives the organism name, genome, strain or a `MAG:` prefix), where LOSAT used its title descriptor
  alone; they are made as LOSAT's makeblastdb makes the title of that Bioseq, with its features, an `AutodefOptions`
  title and the gaps of a delta. A query or `-subject` Bioseq whose title makeblastdb would not make either is refused,
  with the case named, only where the report uses that title.
