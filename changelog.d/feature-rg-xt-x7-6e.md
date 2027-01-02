- In the Rust library, `read_inputs` for `psiblast` with `-parse_deflines` now treats a query and a
  subject with the same definition line as one record, as NCBI BLAST+ 2.17.0 does, when one holds a
  `>?` gap line (for example `>?20`) and the other holds that gap's run of `X`, in either direction;
  before, it refused the pair.
