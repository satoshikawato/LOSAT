- `rpstblastn` with a hand-edited profile database in which a profile has a definition line without a
  Seq-id after lines of other ids that fill about 4,096 bytes of its description: the outfmt 0 to 4
  description line of that profile is now written as NCBI BLAST+ 2.17.0 writes it (the profile's id and
  `Unknown` where NCBI reaches the line without a Seq-id, else its display id and title), and refused
  only where NCBI pads it with spaces without end, as for a long id in any other profile. LOSAT had refused some of
  the lines that NCBI writes and written some of those that NCBI never ends.
