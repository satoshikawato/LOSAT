- ASN.1 text and XML object output (`-outfmt 11`, `-out_pssm`, `-export_search_strategy`, `ARCHIVE_FORMAT=xml`): the
  line of an `error at line N` post (a replaced control character, a NULL element, a write fault inside an OCTET
  STRING) now counts only the ends of line that NCBI BLAST+ counts. The ends of line inside a member copied as it was
  read (a delay buffer) and those of a UTF8String are written as before but no longer counted, so `psiblast` and
  `tblastn -in_pssm` with `-outfmt 11` or `-out_pssm`, and `blast_formatter -outfmt 11` of an XML archive, post
  NCBI's line where LOSAT posted one more line per such end of line.
