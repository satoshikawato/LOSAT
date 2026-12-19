- `losat blast_formatter` now writes the pairwise report (`-outfmt 0`, also with `-html`) and the
  query-anchored reports (`-outfmt 1` to `4`) of archives of the translated programs (`blastx`,
  `tblastn`, `tblastx`, `rpstblastn`, and PSI-TBLASTN as NCBI BLAST+'s `blast_formatter -rid`
  saves it), with `-db` or `-subject`, byte for byte as NCBI BLAST+ 2.17.0 writes them: frames,
  translated rows with the search's genetic codes, masked letters by frame, and each program's
  statistics footer. Before, these were refused. LOSAT Web's Format Archive keeps the chosen
  format for a translated search's archive; before, it switched `0` to `4` to `8`.
