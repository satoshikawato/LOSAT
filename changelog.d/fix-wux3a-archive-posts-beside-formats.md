- The BLAST archive (`-outfmt 11`) that a BLASTP, BLASTN, BLASTX, TBLASTN or TBLASTX run in the Web interface or
  through the library writes after another format now saves the same messages as the archive written alone. Before,
  the archive of BLASTP, BLASTN, TBLASTN and TBLASTX left out the warnings about its queries (for example a hyphen in
  a sequence, or a digit in a protein sequence) when another format came first, the archive of BLASTP and TBLASTN
  written after `-outfmt 8`, `9` or `12` also left out the errors about reported database titles with a byte outside
  printable ASCII, and the archive of BLASTX saved the other format's warnings, such as those about a query's
  results or about reading the taxonomy database.
