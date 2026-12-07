- PSI-BLAST calls of the library that write the BLAST archive (`-outfmt 11`) beside other formats now search once
  instead of twice where the search has one round (`-num_iterations 1`, the default) and writes no PSSM file: the
  archive joins the search of a format asked before it (such as `-outfmt 0`, 6 or 7) instead of running a second
  search. <to refresh: time and memory>. The output bytes do not change (`LOSAT_X_PSIARCH`, one of the switches above
  since 2026-12-07; `=0` turns it off). The archive keeps a search of its own where it is the first format asked,
  where `-outfmt 18` is asked, at more rounds, with `-phi_pattern`, with `-subject` and a PSSM or alignment query,
  and after `-outfmt` 0 to 4 with `-num_descriptions`, `-line_length`, `-sorthits` or `-sorthsps`; XML and JSON
  (`-outfmt 5`, 13 to 16) keep theirs as before. It does not join a search that writes a PSSM file (`-out_pssm` or
  `-out_ascii_pssm` with `-save_pssm_after_last_round`, `-in_pssm` or `-in_msa`; one round without them writes none):
  such a call of two searches is refused, as before. The Web interface groups its formats by the same rule but
  writes the archive only as the format asked first, so its runs gain once it writes the archive beside every
  search.
- The BLAST archive (`-outfmt 11`) that a BLASTP run in the Web interface or through the library writes beside other
  formats now keeps the warnings about its queries (for example a hyphen or a digit in a protein sequence), as the
  archive written alone does; before, it left them out when another format came first.
