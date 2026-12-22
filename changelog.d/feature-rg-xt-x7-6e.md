- Under `-parse_deflines`, a query read with a `>?` gap line (for example `>?20` for 20 unknown
  letters) and a `-subject` record with the same definition line whose letters hold that gap's
  run (`N` in a nucleotide record, `X` in a protein record) are treated as one record, as in
  NCBI BLAST+ 2.17.0: `tblastx -outfmt 0` to `4` now write NCBI BLAST+'s report, and the Rust
  library's `read_inputs` (in every program and format) and `read_input_records` (in `tblastx`
  `-outfmt 0` to `4`) no longer refuse the pair. Before, LOSAT took them as two different
  records and refused those runs; on the command line, `blastp`, `blastn` and `tblastx` in the
  other formats already wrote NCBI BLAST+'s report.
