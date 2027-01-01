- `-outfmt 11` needs less memory for a long nucleotide sequence given to `-subject` or `-query`: the archive's text of the
  sequence is now written piece by piece and no longer held whole before its first byte is written. A `blastn` search
  of one 250 Mb sequence with runs of N takes 20 % less memory (547 instead of 680 MiB) and 9 % less time. The archive
  is the same, byte for byte.
