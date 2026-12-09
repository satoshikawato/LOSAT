- `blast_formatter -archive`: the tabular formats `6`, `7`, `10` and `20` of an archive with a Seq-align subject
  of a local or SRA Seq-id that neither the archive's request nor its database holds are written as NCBI BLAST+
  2.17.0 writes them (they were refused). Such a row shows NCBI's values of a sequence it cannot find (`Unknown`,
  `slen` 4294967295 where no subject field is asked), and a row that reads the subject's letters (`qseq`,
  `sseq`, `btop`, `positive`; `nident`, `mismatch` and `pident` outside BLASTN, where the program of the file's
  first archive decides, also for the rows of a later TBLASTN archive in the file) ends with NCBI's error on the
  subject's Seq-id (exit status 255) after the rows before it. Refused only where NCBI BLAST+ has no result in
  such a row, after the bytes before that field: `sacc` and `saccver` (the default fields contain `saccver`), the
  minus-strand subject frame of a TBLASTN or TBLASTX row whose other fields read the alignment (whatever the
  program of the file's first archive), and `staxid` in a query's first row.
