- A failed write of a side file of `-outfmt 13` or `14`, or of the strategy file of
  `-export_search_strategy` (also `-`), now ends the run with an error ("BLAST failed to write
  output", exit status 6): where the file failed, or, when only its last write failed as the file
  was closed, after the reports. Before, the run ended with exit status 0. With `-outfmt 11`, a
  failed strategy file also puts that message in an error archive at the end of the report. A run
  that stops at a failed write of one of NCBI's object manager's messages (a PSSM query, subject
  or ASN.1 input whose earlier message left the message stream failed) ends with exit status 6
  instead of 0.
