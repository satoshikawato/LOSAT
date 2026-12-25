- LOSAT Web can now also download the sequences of the hits of a database search (`-db`) as FASTA,
  with the same "Download" and the same two files as a search of FASTA subjects: "FASTA (complete
  sequence)" and "FASTA (aligned sequences)". The letters and titles come from the database, as
  `blastdbcmd` reads them.
- Web engine (npm package `losat`): a run of `-db` says whether its list (`-seqidlist`, `-taxids`,
  ...) restricted the database (`RuntimeInfo.databaseListApplied`), and `ReactorAbi.run` returns
  `{ found, databaseListApplied }` in place of the found subjects alone (ABI version 22,
  `docs/web/abi_v2.md`).
