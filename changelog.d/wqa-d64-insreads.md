- `blast_formatter`: an archive with a sequence whose letters are cut short now gives NCBI BLAST+'s
  report wherever NCBI's alignment display, which reads a sequence's letters in runs of up to
  1,024 from each read's start (within one part of the sequence), does not reach the missing
  letters: an alignment whose runs stop before the cut, an inserted stretch that the
  query-anchored reports (`-outfmt` 1 and 2) read only for the line that shows it (NCBI writes the
  group of alignments up to the line before the first one whose letters it cannot read, and the
  rest of the report), and an alignment that `-num_alignments` does not show (also with
  `-num_alignments 0`), whose letters NCBI does not read. LOSAT refused such an archive before
  (`... cannot read are not supported by LOSAT's BLAST_FORMATTER` or `... (NCBI reads past the
  data) are not supported by LOSAT's BLAST_FORMATTER`, exit 1). An archive whose alignment display
  reaches a letter past the end of a sequence's packed data in such a run (where NCBI BLAST+ reads
  memory past the data) is still refused, also where the alignment's own letters end before the
  cut.
- `blast_formatter`: `-outfmt` 1 to 4 of a BLASTP, PSI-BLAST or BLASTN archive with a query sequence
  of the molecule `other` now give NCBI BLAST+'s report, or NCBI's own error (exit status 255) where
  it cannot merge the alignments. Before, LOSAT refused such an archive beside a protein query (exit
  1) and wrote a different report where the sequence's letters are nucleotides. An archive on which
  NCBI BLAST+ crashes there is still refused.
