- The search programs and blast_formatter now pass their report to standard output and to `-out` in the pieces
  NCBI BLAST+ 2.17.0 passes to its stream: the pairwise reports' description lines, alignment lines, footers and
  statistics, and each field, separator and line end of the tabular reports (outfmt 6, 7, 10 and 20, with the
  comment lines of outfmt 7 and the field-name line of outfmt 20). Their write calls now fall where NCBI's do also in these parts, so a full device, a
  pipe that fills or a reader that closes the pipe meets the run at the same byte as NCBI BLAST+ (line RG, T8s).
