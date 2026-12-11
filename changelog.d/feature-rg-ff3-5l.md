- `losat blast_formatter` now also writes the XML and JSON formats (`-outfmt 5`, `13` to `16`),
  SAM (`17`) and the organism report (`18`) of archives whose queries a `-parse_deflines` search
  kept as locations, reading each query from the archive's database or its `-subject` sequences,
  byte for byte as NCBI BLAST+ 2.17.0 writes them; before, every such archive was refused. A
  query location of a local or SRA Seq-id that no place holds is written in XML and JSON as
  NCBI BLAST+ writes it (the hits without the query's letters); the organism report, and SAM
  where the query has alignments, refuse it by name, where NCBI BLAST+ follows a null pointer.
