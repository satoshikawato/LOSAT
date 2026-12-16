- ASN.1 text and XML object output (`-outfmt 11`, `psiblast -out_pssm`, `-export_search_strategy`,
  `ARCHIVE_FORMAT=xml`): the line N of a `Bad char [0x..] in string at line N` post (a replaced byte: a control
  character, or in ASN.1 text any byte outside printable ASCII such as é) and of an `error at line N` post (a NULL
  element, a write fault inside an OCTET STRING) now counts only the ends of line that NCBI BLAST+ counts. The ends
  of line inside a member copied as it was read (a delay buffer) and those of a UTF8String are written as before but
  no longer counted, so `psiblast -in_pssm` and `tblastn -in_pssm` with `-outfmt 11`, `psiblast -out_pssm`, and
  `blast_formatter -outfmt 11` of an archive with such a member or string post NCBI's line where LOSAT posted one
  more line per such end of line.
