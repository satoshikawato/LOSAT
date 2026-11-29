- Database search: where a database sequence has the id NCBI BLAST+ gives a query of the same
  batch (`lcl|Query_1` for the first query read without `-parse_deflines`), more of NCBI's output now
  comes before LOSAT's refusal. `psiblast` with one round and `-save_pssm_after_last_round` writes
  the found query's report, and saves the PSSMs of the queries before it with NCBI's bytes, before
  it refuses; before, it refused before that batch's reports. `blastp`, `psiblast`, `deltablast` and
  `tblastn` now write the messages that NCBI writes while it loads the refused batch's sequences
  (a damaged taxonomy database's, for example) before the refusal, as the other programs did.
  Every program now leaves out the load of such a sequence there, as NCBI does: `blastx`,
  `tblastx` and `blastn` wrote the taxonomy database's message for it, which NCBI does not write.
