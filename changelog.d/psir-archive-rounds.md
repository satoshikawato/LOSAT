- PSI-BLAST calls of the library that write the BLAST archive (`-outfmt 11`) beside other formats now search once at
  any number of rounds (`-num_iterations`), where they searched twice at two rounds or more. The archive shares the
  first round always and the later rounds as long as a check at each round boundary shows that the archive's own run
  would read the same subjects and make the same PSSM; where it may differ, the archive alone is searched again, with
  the same bytes as before, so the call costs what it did. With `-subject`, the archive shares round 1 and ends at
  round 2 with its own error, as NCBI BLAST+ does, and the other formats are written whole. The output bytes do not
  change (`LOSAT_X_PSIARCH=0` turns it off). A search that writes a PSSM file, `-phi_pattern` and `-subject` with
  `-in_pssm` or `-in_msa` keep the archive's own search. The command line writes one format per run and is unchanged.
