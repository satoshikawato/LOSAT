- `losat blast_formatter`: the query-anchored reports (`-outfmt 1` to `4`) of a tblastx archive
  in which a query is also one of its own subjects (a self or all-against-all comparison with
  `-parse_deflines`, by `-subject` or by `-db`) are now written as NCBI BLAST+ 2.17.0 writes them.
  LOSAT refused such an archive, as if it came from blastp, where NCBI BLAST+ aborts ("a query
  Bioseq among its own subjects in the query-anchored output formats"). The refusal of the blastp
  and blastn archives on which NCBI BLAST+ aborts stays, and now says why ("whose merge leaves out
  the subject's rows"); the query-anchored reports of a blastx or tblastn archive whose one Seq-id
  names both a nucleotide and a protein sequence (no NCBI BLAST+ search writes one) are refused
  by that name.
