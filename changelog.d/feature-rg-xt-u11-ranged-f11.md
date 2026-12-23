- With `-parse_deflines`, a FASTA record whose first word has a range (`>q1:10-40`, `>q1:c40-10`) is now
  written in the BLAST archive (`-outfmt 11`, also with `ARCHIVE_FORMAT=bin` or `xml`) and in a search
  strategy (`-export_search_strategy`) as NCBI BLAST+ 2.17.0 writes it, with the alignment of its
  generated id to the definition line's id; `blastn`, `blastp`, `blastx`, `tblastn` and `tblastx`
  stopped with an error before (also in the library and in LOSAT Web, where the archive of such a
  search failed). `losat blast_formatter` reads these archives as NCBI BLAST+ does.
- `-import_search_strategy` of a strategy that holds its subject sequences: a `>` in a subject's title
  now stays `>` in every report (it was written `_`), and the BLAST archive (`-outfmt 11`) now holds
  each subject's definition line as the strategy does, also with `-parse_deflines` (it held
  `lcl|Subject_1` before the title there, and elsewhere lost the spaces at the end of the line and
  what follows a tab), as NCBI BLAST+ 2.17.0 does.
