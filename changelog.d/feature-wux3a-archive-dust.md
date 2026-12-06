- The BLAST archive (`-outfmt 11`) of BLASTN takes the DUST masks of the queries from the search instead of making
  them again for every query, so writing an archive costs less: BLASTN of 10,000 queries x 100 letters against 203
  subjects runs 5.8 % fewer instructions and finishes about 3 % sooner (`LOSAT_X_ARCHDUST`, one of the switches
  above since 2026-12-05; `=0` turns it off). The archive's bytes do not change.
