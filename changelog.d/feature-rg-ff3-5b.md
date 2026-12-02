- `losat blast_formatter`: writes the SAM output format (`-outfmt 17`, with any tag list such as
  `SQ`, `SR` and `BO`) from archives of `blastn` (gapped and ungapped, `-subject` and
  `-db`, single searches and batch archives, in ASN.1 text, binary ASN.1 or XML), one header for
  each search in the archive, and the organism report (`-outfmt 18`, also with `-html`) from
  archives of `blastn`, `blastp` (gapped and ungapped), `psiblast`, `deltablast`, PHI-BLAST of a
  protein query and `rpsblast`, with `-num_descriptions`, `-num_alignments`, `-max_target_seqs`,
  `-parse_deflines` and `-out`, matching NCBI BLAST+ 2.17.0 bytes, messages and exit statuses
  (apart from the LOSAT version line, error prefixes and the SAM `CL:` tag, which holds LOSAT's
  command line), also when the output cannot be written.
  Archives of other programs get NCBI BLAST+'s own message for SAM. Still refused by name: the
  organism report of translated searches and of queries with a title on their set, and archives
  of both formats whose queries are given as locations or whose Seq-aligns take a form that
  NCBI's search programs do not write.
- `blastn` and `tblastx` `-outfmt 17`: a query or subject of 2^31 letters or more gets its length
  (`LN:` of `@SQ`) and its clips as NCBI BLAST+ 2.17.0 writes them; LOSAT wrote negative numbers.
- LOSAT Web: the **Format Archive** tab offers `-outfmt` 6, 7, 10, 11 and 20, which
  `blast_formatter` writes, and 17 and 18.
