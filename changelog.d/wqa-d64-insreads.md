- `blast_formatter`: an archive with a sequence whose letters are cut short now gives NCBI BLAST+'s
  report wherever NCBI's alignment display does not read the missing letters: an alignment whose
  reads stop before the cut, an inserted stretch that the query-anchored reports (`-outfmt` 1 and
  2) read only for the line that shows it (NCBI writes the group of alignments up to the line
  before the first one whose letters it cannot read, and the rest of the report), and an alignment
  that `-num_alignments` does not show (also with `-num_alignments 0`), whose letters NCBI does not
  read. LOSAT refused such an archive before (`... cannot read are not supported by LOSAT's
  BLAST_FORMATTER` or `... (NCBI reads past the data) are not supported by LOSAT's
  BLAST_FORMATTER`, exit 1). An archive whose alignment display does read a letter past the end
  of a sequence's packed data (where NCBI BLAST+ reads memory past the data) is still refused.
