- `-outfmt 11` needs less memory for a long nucleotide sequence given to `-subject` or `-query`: the archive's text of the
  sequence is now written piece by piece and no longer held whole before its first byte is written. The archive is the
  same, byte for byte.
