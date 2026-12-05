- The BLAST archive (`-outfmt 11`) packs the letters of nucleotide sequences four at a time instead of one,
  so writing an archive costs less: BLASTN of 10,000 queries x 100 letters against 203 subjects runs 4.2 %
  fewer instructions, the archive's own part 17.4 % fewer (`LOSAT_X_ARCHPACK`, one of the switches above since
  2026-12-05; `=0` turns it off). The archive's bytes do not change.
