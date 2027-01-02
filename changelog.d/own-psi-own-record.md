- `psiblast` and `deltablast` show the sequence that was hit (now every search program does): with
  `-db` and `-subject`, in every supported output format and in every round, each hit has the title,
  IDs, tax IDs, length, letters and percent identity of the sequence that was hit. NCBI BLAST+
  2.17.0 looks each hit up again by ID and can show another sequence with the same ID (the query,
  another database sequence, or a sequence of another database in `-db`), write `Unknown`, drop hits
  or alignments, or stop. Scores, E-values and the hits found do not change in round 1; from round 2
  on, the PSSM is made from the letters of the sequence that was hit, so later rounds' scores and
  E-values and the file of `-out_pssm`, `-out_ascii_pssm` or `-save_pssm_after_last_round` differ
  where NCBI BLAST+ reads another sequence's letters. Neither program refuses a run any more because
  a hit, a `-subject` sequence or a domain of `-rpsdb` has the ID of a query or another sequence
  (including `-outfmt 13` to `16` with `-db` at a query batch's end, display IDs, and
  `-show_domain_hits` with domains whose IDs NCBI orders by memory address or with a domain ID that
  leads to another profile or none); two sequences of one `-subject` file with the same ID under
  `-parse_deflines` are still refused in every program, and two-query refusals (`blastn`) do not
  change. Under `-parse_deflines`, queries that share an accession are each headed with their own
  ID, title and length in `-outfmt 5` and `13` to `16` too, where NCBI BLAST+ joins them in one
  report. In PHI-BLAST (`psiblast -phi_pattern`), `-outfmt 0` to `4` place the `pattern` line of
  stars above the query's row alone, where NCBI BLAST+ writes one below a subject row with the
  query's ID too and aborts where the pattern starts right of that row. With `-max_target_seqs`, two
  different sequences with one ID are two targets, while consecutive copies of one record are one,
  as in NCBI BLAST+. Neither `psiblast` nor `deltablast` (for `-rpsdb` too) refuses `-logfile`
  naming a database's GI, string or trace-ID index file unless an option or alias list asks for that
  index, so no search program does. In the Rust and Python libraries, no program refuses a
  `-parse_deflines` query whose ID a subject has; `run_batches` and `batches` give the hits of
  `psiblast` and `deltablast` as one search of all queries does, also where a database sequence has
  an ID LOSAT makes for a query (`lcl|Query_3`), and `qcovs` and `qcovus` are no longer refused
  across batches for that reason
  ([exception #NNNN](https://github.com/satoshikawato/LOSAT/blob/dev/docs/product_decisions/PD-LOSAT-NCBI-DEFECTS.d/NNNN.md)).
