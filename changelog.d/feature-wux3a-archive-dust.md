- The BLAST archive (`-outfmt 11`) of BLASTN takes the DUST masks of the queries from the search instead of making
  them again for every query, so writing an archive costs less: BLASTN of 10,000 queries x 100 letters against 203
  subjects runs 6.1 % fewer instructions and finishes about 3 % sooner, with the same memory at the peak
  (`LOSAT_X_ARCHDUST`, one of the switches above; `=0` turns it off). The archive's bytes do not change.
