- PSI-BLAST calls of the library that write the BLAST archive (`-outfmt 11`) beside other formats now search once at
  any number of rounds (`-num_iterations`), where they searched twice at two rounds or more: at two rounds such a
  call now does about half the work it did (53 % of the instructions, measured on a small search with `-db` and with
  `-subject`). The archive shares the first round always and the later rounds as long as a check at each round
  boundary shows that the archive's own run would read the same subjects and make the same PSSM; where it may differ,
  the archive alone is searched again, with the same bytes as before, so the call costs about what it did (0.35 %
  more instructions in the measured case). With `-subject`, the archive shares round 1 and ends at round 2 with its
  own error, as NCBI BLAST+ does, after the formats searched before the archive's own search are written whole, as
  with `LOSAT_X_PSIARCH=0`. Where both settings write a call, the output bytes do not change (`LOSAT_X_PSIARCH=0`
  turns it off); a call that `=0` refuses because LOSAT cannot decide the order of its PSSM's loads may now be
  written, where the archive's own reads do not depend on that order. A search that writes a PSSM file,
  `-phi_pattern` and `-subject` with `-in_pssm` or `-in_msa` keep the archive's own search. The command line writes
  one format per run and is unchanged.
- Fixed: with `PRE_FETCH_SEQS_LIMIT=2147483647`, the BLAST archive that a library call of `psiblast` writes after
  another format of the same search (at one round too, and after `-outfmt 18`) now holds the messages of the
  sequence reads in its first round, as the archive written alone does. A call that asks for the archive twice
  beside a table writes the table whole.
- Fixed: a library call of any search program that asks for the BLAST archive (`-outfmt 11`) more than once now
  writes every archive as the archive written alone. The second one lacked the saved messages (warnings on the
  queries, PSI-BLAST's notes of its rounds), and an error archive was written to the first only.
- Fixed: at two rounds or more, the BLAST archive that a library call of `psiblast` writes after the organism report
  (`-outfmt 18`) is now the archive's own, as written alone: it was written from the report's reads of the
  subjects, so a later round's PSSM, and the archive, could differ (a missing taxonomy database message, other hits).
  The archive still shares the report's search while the check at each round boundary allows it. Where a PSSM file
  is written, with `-phi_pattern`, and with `-subject` and `-in_pssm` or `-in_msa`, the archive is now searched alone
  after the report's search: the report is written whole before the archive's error of a `-subject` search, and the
  call's PSSM file is still the one the report's search writes, written once. `LOSAT_X_PSIARCH=0` keeps the former
  behavior.
