- For users of `psiblast` and `deltablast` with `-db` and `-outfmt 13` to `16` (XML2 and JSON):
  LOSAT heads every query with its own ID, title and length, and writes each alignment with its
  coordinates and its letters, in every round, as in `-outfmt 5` and as every other search program
  does. NCBI BLAST+ 2.17.0 writes these reports of `psiblast` (and of `deltablast` for the last
  query of a query batch) without the query's title, with every coordinate `0` and with the aligned
  letters empty; with `-parse_deflines`, where the database holds a sequence with the query's ID, it
  writes that sequence's title, coordinates and letters for the query, also where it is another
  sequence, or the title and letters of a query of the next batch
  ([exception #NNNN](docs/product_decisions/PD-LOSAT-NCBI-DEFECTS.d/NNNN.md)).
- For users of `psiblast` and `deltablast` with `-db` or `-subject` (including `-in_pssm`,
  `-in_msa`, `-phi_pattern` and `-show_domain_hits`): every hit now has the title, IDs, tax IDs,
  length, letters and percent identity of the sequence (or domain profile) that was hit, in every
  supported output format and every round (now every search program does). NCBI BLAST+ 2.17.0 looks
  each hit up again by ID and can show another sequence with a matching ID (the query, another
  database sequence, or a sequence of another database in `-db`), write `Unknown`, drop hits or
  alignments, or stop. With `-max_target_seqs`, two different sequences with one ID count as two
  targets (NCBI BLAST+ counts them as one and keeps one more), while consecutive copies of one
  record count as one, as in NCBI BLAST+. In `psiblast -phi_pattern`, `-outfmt 0` to `4` place the
  `pattern` line of stars above the query's row alone, where NCBI BLAST+ writes one below a subject
  row with the query's ID too and aborts where the pattern starts right of that row. Under
  `-parse_deflines`, queries that share an accession are each headed with their own ID, title and
  length in `-outfmt 5` and `13` to `16` too, where NCBI BLAST+ joins them in one report in `13` to
  `16` ([exception #NNNN](docs/product_decisions/PD-LOSAT-NCBI-DEFECTS.d/NNNN.md)).
- For multi-round `psiblast` and `deltablast` searches and `-out_pssm`, `-out_ascii_pssm` or
  `-save_pssm_after_last_round` users: in every round, each sequence counts as itself (two sequences
  whose IDs differ only in letter case, or share an accession under `gb`, `emb` and `dbj`, each get
  their own row in the PSSM and their own place in the two-part table, and a new one keeps the
  rounds going; only copies of one record count as one, whereas NCBI BLAST+ counts them as one). The
  PSSM that a round's hits make takes the letters of the sequences that were hit: where NCBI BLAST+
  reads another sequence's letters, or takes two sequences for one, the later rounds can have other
  hits, scores and E-values and end at another round, and the PSSM files differ (including after
  round 1 with `-save_pssm_after_last_round`). In `deltablast`, round 1 already searches a PSSM made
  from `-rpsdb` domains, and each domain found counts as itself: where two domain profiles have
  matching IDs (such as `gb|X.1|` and `gb|X|`), NCBI BLAST+ takes them for one domain so every round
  can differ; a domain whose ID cannot be looked up (`gnl|PIG|abc`) or that an alias file leaves out
  by `FIRST_OID`, `LAST_OID` or `OIDLIST` is used as itself (NCBI BLAST+ 2.17.0 stops with exit
  status 255 or crashes, and LOSAT refused left-out domains before); and no order of domain IDs is
  refused any more (domains whose IDs NCBI BLAST+ orders by memory address or by its C++ library's
  sort are ordered by their place in `-rpsdb`)
  ([exception #NNNN](docs/product_decisions/PD-LOSAT-NCBI-DEFECTS.d/NNNN.md)).
- For command-line, Rust and Python library users of `psiblast` and `deltablast`: neither program
  refuses a run any more because a hit, a `-subject` sequence or a `-rpsdb` domain shares an ID with
  a query or another sequence, nor stops with exit status 2 on a hit in a `-db` list with a version
  5 database without its accession table (where NCBI BLAST+ 2.17.0 stops with exit status 2; two
  sequences of one `-subject` file with the same ID under `-parse_deflines` stay refused in every
  program). Neither program refuses `-logfile` naming a database's GI, string or trace-ID index file
  unless an option or alias list asks for that index, so no search program does. In the Rust and
  Python libraries, no program refuses a `-parse_deflines` query whose ID a subject has;
  `run_batches` and `batches` give the hits of `psiblast` and `deltablast` as one search of all
  queries does, also where a database sequence has an ID LOSAT makes for a query (`lcl|Query_3`),
  and `qcovs` and `qcovus` are no longer refused across batches for that reason
  ([exception #NNNN](docs/product_decisions/PD-LOSAT-NCBI-DEFECTS.d/NNNN.md)).
