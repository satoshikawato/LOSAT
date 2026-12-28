- Library calls of several formats and LOSAT Web: psiblast with `-num_iterations` of 2 or more and `-out_pssm` or
  `-out_ascii_pssm` writes its BLAST archive (`-outfmt 11`) from the search of the format before it, instead of
  searching again (LOSAT Web); the library's `run` and `run_collect`, which refused such a call because it took two
  searches, now make it. The reports and the PSSM files keep their bytes. Where the archive's own run may read other
  subjects between rounds, it still runs alone from there.
- Library calls of several formats and LOSAT Web: where two sequences of the databases share a sequence id, psiblast's
  archive after another format with `-num_iterations` of 2 or more could hold a message of the other format's PSSM, or
  a wrong or unreadable part, without an error; so could one after `-outfmt 18` at one round with
  `-save_pssm_after_last_round`. It now has the bytes of `-outfmt 11` alone.
