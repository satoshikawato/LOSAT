- `losat blast_formatter`: the query-anchored reports (`-outfmt 1` to `4`) of a tblastx archive
  in which a query is also one of its own subjects (a self or all-against-all comparison with
  `-parse_deflines`, by `-subject` or by `-db`) are now written as NCBI BLAST+ 2.17.0 writes them.
  LOSAT refused such an archive, as if it came from blastp, where NCBI BLAST+ aborts ("a query
  Bioseq among its own subjects in the query-anchored output formats"). The query-anchored
  reports of a blastx archive whose database sequences carry the queries' own Seq-ids
  (`makeblastdb -parse_seqids`, `-parse_deflines`) now end as NCBI BLAST+ 2.17.0's do: the same
  first bytes, then NCBI's error ("Start iterator already exists for seq2") and exit status 255;
  LOSAT wrote a full report there, or refused the archive when it had query masks. The refusal
  of the blastp and blastn archives on which NCBI BLAST+ aborts stays, and now says why ("whose
  merge leaves out the subject's rows"). Still refused, each by its own name: the query-anchored
  reports of a blastx or tblastn archive whose one Seq-id names both a nucleotide and a protein
  sequence among the `-subject` sequences (no NCBI BLAST+ search writes one), and of a tblastn
  archive whose database sequences carry the queries' own Seq-ids.
