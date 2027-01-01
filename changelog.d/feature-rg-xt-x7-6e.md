- Under `-parse_deflines`, in `blastp`, `blastn` and `tblastx`, a query and a `-subject` record
  with the same definition line are treated as one record, as in NCBI BLAST+ 2.17.0, when one
  record is read with a `>?` gap line (for example `>?20` for 20 unknown letters) and the
  other's letters hold that gap's run (`N` in a nucleotide record, `X` in a protein record).
  Either record may hold the gap line (the query read with the `>?` line and the subject
  holding the run, or the other way round): in both directions, `tblastx -outfmt 0` to `4` now
  write the report (`-outfmt 0` as in NCBI BLAST+, and `-outfmt 1` to `4` with all alignments
  where NCBI BLAST+ can leave alignments out or stop), and the Rust library's `read_inputs` (in
  `blastp`, `blastn` and `tblastx`, every format) and a search of the records that
  `read_input_records` returns (`tblastx` `-outfmt 0` to `4`) no longer refuse the pair. Before,
  LOSAT took them as two different records and refused those runs in both directions; on the
  command line, `blastp` and `blastn`, and `tblastx` in the other formats, already wrote NCBI
  BLAST+'s report.
