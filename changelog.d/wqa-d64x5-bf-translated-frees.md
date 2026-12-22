- `blast_formatter`: a BLASTX archive of an `-ungapped -window_size 0` search shown with `-outfmt`
  1 to 4, where NCBI BLAST+ 2.17.0 crashes on an alignment of length 0, now ends before the first
  byte with the message of the `blastx` search itself (`... which LOSAT does not support`), where
  it wrote the report's first lines and then the internal name `Error: MergeFreesSegment` before.
