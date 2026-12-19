- `losat deltablast` now supports `-outfmt` `1` to `4` (query-anchored), `5` (BLAST XML), `8` and
  `9` (Seq-align ASN.1 text and binary), `10` and `20` (CSV and CSV with header), `11` (BLAST
  archive in ASN.1 text, ASN.1 binary, and XML, round-tripping through `losat blast_formatter`),
  `12` (Seq-align JSON), `18` (organism report), `-html`, and `-export_search_strategy`, reusing
  the shared `psiblast` and `report` writers and matching NCBI BLAST+ 2.17.0 `-num_threads 1`
  byte-for-byte at every thread count (with LOSAT's version and wording mapping). Formats `13` to
  `16` stay refused until `psiblast`'s XML2/JSON2 support lands.
