- PSI-BLAST runs in the Web interface and through the library that write the BLAST archive (`-outfmt 11`) beside
  other formats now search once instead of twice: the archive joins the search of a format asked before it (such as
  `-outfmt 0`, 6 or 7) instead of running a second search with all its rounds. <to refresh: time and memory>. The
  output bytes do not change (`LOSAT_X_PSIARCH`, one of the switches above since 2026-12-07; `=0` turns it off). The
  archive keeps a search of its own where it is the first format asked or where `-outfmt 18` is asked, and XML and
  JSON (`-outfmt 5`, 13 to 16) keep theirs as before.
- The BLAST archive (`-outfmt 11`) that a BLASTP run in the Web interface or through the library writes beside other
  formats now keeps the warnings about its queries (for example a hyphen or a digit in a protein sequence), as the
  archive written alone does; before, it left them out when another format came first.
