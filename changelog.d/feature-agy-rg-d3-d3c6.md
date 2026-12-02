- `losat makeblastdb` (`-input_type asn1_txt` and `-input_type asn1_bin`): untitled nucleotide
  `Seq-entry` and `Bioseq-set` inputs carrying an `AutodefOptions` user object now generate titles
  through NCBI `CAutoDef` (`AutodefOptions` flags, modifier combos, organism rules, feature clauses,
  HumanSTR comments, and RW-1578 bypass), lifting the previous `AutoDef` refusal.
