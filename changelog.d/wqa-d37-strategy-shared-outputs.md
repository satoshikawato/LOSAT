- LOSAT Web runs `-export_search_strategy` with the same file name as `-logfile`, `-out_pssm` or `-out_ascii_pssm`,
  and gives the one file that the command line makes, with its bytes: `-logfile L -export_search_strategy L` gives the
  search strategy file `L`, and psiblast `-export_search_strategy S -out_pssm S` gives the PSSM file `S`; before, the
  Web GUI refused the run as the file of the other option. A strategy name that is the file of `-query`, `-subject`,
  `-in_pssm`, `-in_msa` or `-window_masker_db` is still refused, now in words that say why: the command line's strategy
  file empties that file before the search reads it.
